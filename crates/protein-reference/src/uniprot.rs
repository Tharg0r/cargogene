use crate::{
    Client, CrossReference, Database, Error, Feature, FeatureGeometry, ProteinRecord, SearchHit,
    UNIPROT, identifier, one_based_range, sequence_bytes,
};
use serde::Deserialize;
use std::sync::atomic::AtomicBool;
use url::Url;

impl Client {
    pub fn search_uniprot(
        &self,
        query: &str,
        cancel: &AtomicBool,
    ) -> Result<Vec<SearchHit>, Error> {
        let query = query.trim();
        if !(1..=200).contains(&query.chars().count()) || query.chars().any(char::is_control) {
            return Err(Error::Query);
        }
        let mut url =
            Url::parse(&format!("{UNIPROT}/uniprotkb/search")).map_err(|_| Error::Address)?;
        url.query_pairs_mut()
            .append_pair("query", query)
            .append_pair("format", "json")
            .append_pair("size", "25")
            .append_pair(
                "fields",
                "accession,id,protein_name,organism_name,length,reviewed",
            );
        let response = self.json(url.as_str(), cancel)?;
        let search: RawSearch = serde_json::from_slice(&response.body)?;
        Ok(search
            .results
            .into_iter()
            .map(RawEntry::search_hit)
            .collect())
    }

    pub(crate) fn lookup_uniprot(
        &self,
        accession: &str,
        cancel: &AtomicBool,
    ) -> Result<ProteinRecord, Error> {
        let accession = identifier(accession, "UniProt")?;
        let response = self.json(&format!("{UNIPROT}/uniprotkb/{accession}.json"), cancel)?;
        let raw: RawEntry = serde_json::from_slice(&response.body)?;
        if raw.primary_accession != accession
            && raw.uni_protkb_id.as_deref() != Some(&accession)
            && !raw.secondary_accessions.contains(&accession)
        {
            return Err(Error::Data(
                "The returned accession does not match the request.",
            ));
        }
        raw.protein_record(response.provenance)
    }
}

#[derive(Deserialize)]
struct RawSearch {
    results: Vec<RawEntry>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawEntry {
    primary_accession: String,
    uni_protkb_id: Option<String>,
    entry_type: Option<String>,
    entry_audit: Option<RawAudit>,
    organism: Option<RawOrganism>,
    protein_description: Option<RawProteinDescription>,
    sequence: Option<RawSequence>,
    #[serde(default)]
    secondary_accessions: Vec<String>,
    #[serde(default)]
    features: Vec<RawFeature>,
    #[serde(default, rename = "uniProtKBCrossReferences")]
    uni_protkb_cross_references: Vec<RawCrossReference>,
    #[serde(default)]
    comments: Vec<RawComment>,
}

impl RawEntry {
    fn name(&self) -> String {
        self.protein_description
            .as_ref()
            .and_then(RawProteinDescription::name)
            .or(self.uni_protkb_id.as_deref())
            .unwrap_or(&self.primary_accession)
            .to_owned()
    }

    fn search_hit(self) -> SearchHit {
        let name = self.name();
        SearchHit {
            accession: self.primary_accession,
            name,
            organism: self.organism.and_then(|organism| organism.scientific_name),
            length: self.sequence.and_then(|sequence| sequence.length),
            reviewed: self
                .entry_type
                .is_some_and(|kind| kind == "UniProtKB reviewed (Swiss-Prot)"),
        }
    }

    fn protein_record(self, provenance: crate::Provenance) -> Result<ProteinRecord, Error> {
        let name = self.name();
        let RawSequence { value, length } = self
            .sequence
            .ok_or(Error::Data("The entry contains no sequence."))?;
        let sequence =
            sequence_bytes(value.ok_or(Error::Data("The entry contains no sequence."))?)?;
        if length.is_some_and(|length| sequence.len() != length) {
            return Err(Error::Data("The sequence length does not match the entry."));
        }
        let feature_count = self.features.len();
        let features = self
            .features
            .into_iter()
            .filter_map(|feature| feature.into_feature(&self.primary_accession, sequence.len()))
            .collect::<Vec<_>>();
        let omitted = feature_count - features.len();
        let mut warnings = Vec::new();
        if omitted != 0 {
            warnings.push(format!(
                "UniProt returned {omitted} features without exact coordinates on this sequence."
            ));
        }
        let mut references = self
            .uni_protkb_cross_references
            .into_iter()
            .map(|reference| CrossReference {
                database: reference.database,
                id: reference.id,
                properties: reference
                    .properties
                    .into_iter()
                    .map(|property| (property.key, property.value))
                    .collect(),
            })
            .collect::<Vec<_>>();
        for isoform in self
            .comments
            .into_iter()
            .flat_map(|comment| comment.isoforms)
        {
            for id in isoform.isoform_ids {
                references.push(CrossReference {
                    database: "UniProt isoform".to_owned(),
                    id,
                    properties: isoform
                        .name
                        .as_ref()
                        .map(|name| ("Name".to_owned(), name.value.clone()))
                        .into_iter()
                        .collect(),
                });
            }
        }
        let transcript_id = references
            .iter()
            .filter(|reference| reference.database == "Ensembl")
            .map(|reference| reference.id.as_str())
            .reduce(|first, second| if first == second { first } else { "" })
            .filter(|id| !id.is_empty())
            .map(str::to_owned);
        Ok(ProteinRecord {
            database: Database::UniProt,
            accession: self.primary_accession,
            version: self
                .entry_audit
                .and_then(|audit| audit.sequence_version)
                .map(|version| version.to_string()),
            name,
            organism: self.organism.and_then(|organism| organism.scientific_name),
            sequence,
            features,
            references,
            transcript_id,
            provenance,
            additional_provenance: Vec::new(),
            warnings,
        })
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawComment {
    #[serde(default)]
    isoforms: Vec<RawIsoform>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawIsoform {
    name: Option<RawValue>,
    #[serde(default)]
    isoform_ids: Vec<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawAudit {
    sequence_version: Option<u32>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawOrganism {
    scientific_name: Option<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawProteinDescription {
    recommended_name: Option<RawName>,
    #[serde(default)]
    submission_names: Vec<RawName>,
    #[serde(default)]
    alternative_names: Vec<RawName>,
}

impl RawProteinDescription {
    fn name(&self) -> Option<&str> {
        self.recommended_name
            .as_ref()
            .into_iter()
            .chain(&self.submission_names)
            .chain(&self.alternative_names)
            .find_map(|name| name.full_name.as_ref())
            .map(|name| name.value.as_str())
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawName {
    full_name: Option<RawValue>,
}

#[derive(Deserialize)]
struct RawValue {
    value: String,
}

#[derive(Deserialize)]
struct RawSequence {
    value: Option<String>,
    length: Option<usize>,
}

#[derive(Deserialize)]
struct RawCrossReference {
    database: String,
    id: String,
    #[serde(default)]
    properties: Vec<RawProperty>,
}

#[derive(Deserialize)]
struct RawProperty {
    key: String,
    value: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawFeature {
    #[serde(rename = "type")]
    kind: String,
    feature_id: Option<String>,
    location: RawLocation,
    #[serde(default)]
    description: String,
    #[serde(default)]
    evidences: Vec<RawEvidence>,
    alternative_sequence: Option<RawAlternative>,
    ligand: Option<RawLigand>,
}

impl RawFeature {
    fn into_feature(self, accession: &str, sequence_length: usize) -> Option<Feature> {
        if self
            .location
            .sequence
            .as_deref()
            .is_some_and(|id| id != accession)
        {
            return None;
        }
        let range = one_based_range(self.location.start.exact()?, self.location.end.exact()?)?;
        if range.end > sequence_length {
            return None;
        }
        let geometry = match (range.len(), self.kind.as_str()) {
            (1, _) => FeatureGeometry::Site,
            (_, "Disulfide bond" | "Cross-link") => FeatureGeometry::Bond,
            _ => FeatureGeometry::Span,
        };
        let mut details = Vec::new();
        if let Some(alternative) = self.alternative_sequence {
            if let Some(original) = alternative.original_sequence {
                details.push(("Reference".to_owned(), original));
            }
            for sequence in alternative.alternative_sequences {
                details.push(("Alternative".to_owned(), sequence));
            }
        }
        if let Some(ligand) = self.ligand
            && let Some(name) = ligand.name
        {
            details.push(("Ligand".to_owned(), name));
        }
        Some(Feature {
            range,
            kind: self.kind,
            description: self.description,
            id: self.feature_id,
            source: Some("UniProt".to_owned()),
            evidence: self
                .evidences
                .into_iter()
                .map(RawEvidence::description)
                .collect(),
            geometry,
            details,
            provenance: None,
        })
    }
}

#[derive(Deserialize)]
struct RawLocation {
    start: RawPosition,
    end: RawPosition,
    sequence: Option<String>,
}

#[derive(Deserialize)]
struct RawPosition {
    value: Option<usize>,
    modifier: Option<String>,
}

impl RawPosition {
    fn exact(&self) -> Option<usize> {
        match self.modifier.as_deref() {
            None | Some("EXACT") => self.value,
            _ => None,
        }
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawEvidence {
    evidence_code: String,
    source: Option<String>,
    id: Option<String>,
}

impl RawEvidence {
    fn description(self) -> String {
        match (self.source, self.id) {
            (Some(source), Some(id)) => format!("{} ({source} {id})", self.evidence_code),
            (Some(source), None) => format!("{} ({source})", self.evidence_code),
            (None, _) => self.evidence_code,
        }
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawAlternative {
    original_sequence: Option<String>,
    #[serde(default)]
    alternative_sequences: Vec<String>,
}

#[derive(Deserialize)]
struct RawLigand {
    name: Option<String>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserves_feature_evidence_and_skips_unmappable_locations() {
        let raw: RawEntry = serde_json::from_str(r#"{
            "primaryAccession":"P00001",
            "entryAudit":{"sequenceVersion":2},
            "sequence":{"length":6,"value":"MCX*AC"},
            "features":[
                {"type":"Disulfide bond","location":{
                    "start":{"value":2,"modifier":"EXACT"},"end":{"value":6,"modifier":"EXACT"}},
                    "evidences":[{"evidenceCode":"ECO:0000269","source":"PubMed","id":"1234"}]},
                {"type":"Domain","location":{
                    "start":{"value":2,"modifier":"UNSURE"},"end":{"value":5,"modifier":"EXACT"}}},
                {"type":"Site","location":{"sequence":"P00001-2",
                    "start":{"value":3},"end":{"value":3}}}
            ],
            "uniProtKBCrossReferences":[{"database":"PDB","id":"1AAA","properties":[{"key":"Chains","value":"A=1-6"}]}]
        }"#).unwrap();
        let record = raw.protein_record(crate::tests::provenance()).unwrap();
        assert_eq!(record.version.as_deref(), Some("2"));
        assert!(record.matches_sequence(b"mcx*ac"));
        assert!(!record.matches_sequence(b"MCXAC"));
        assert_eq!(record.features.len(), 1);
        assert_eq!(record.features[0].range, 1..6);
        assert_eq!(record.features[0].geometry, FeatureGeometry::Bond);
        assert_eq!(record.features[0].evidence, ["ECO:0000269 (PubMed 1234)"]);
        assert_eq!(record.references[0].id, "1AAA");
        assert!(record.warnings[0].contains("2 features"));
    }
}
