use crate::{Client, Error, Feature, FeatureGeometry, FeatureOverlay, identifier, one_based_range};
use serde::Deserialize;
use std::{
    collections::HashSet,
    sync::{Arc, atomic::AtomicBool},
};
use url::Url;

const INTERPRO: &str = "https://www.ebi.ac.uk/interpro/api";
const MAX_PAGES: usize = 10;

impl Client {
    pub fn interpro_features(
        &self,
        accession: &str,
        sequence: &[u8],
        cancel: &AtomicBool,
    ) -> Result<FeatureOverlay, Error> {
        let accession = identifier(accession, "UniProt")?;
        let response = self.json(
            &format!("{INTERPRO}/protein/uniprot/{accession}/?extra_fields=sequence"),
            cancel,
        )?;
        let protein: RawProtein = serde_json::from_slice(&response.body)?;
        if !protein.metadata.accession.eq_ignore_ascii_case(&accession)
            || !protein
                .extra_fields
                .sequence
                .as_bytes()
                .eq_ignore_ascii_case(sequence)
        {
            return Err(Error::Data(
                "The InterPro sequence does not match the selected protein.",
            ));
        }
        let release = response.provenance.release.clone();
        let mut overlay = FeatureOverlay {
            features: Vec::new(),
            provenance: vec![response.provenance],
            warnings: Vec::new(),
            sequence: sequence.to_vec(),
        };
        let path = format!("/interpro/api/entry/all/protein/uniprot/{accession}/");
        let mut next = Some(format!("https://www.ebi.ac.uk{path}?page_size=100"));
        let mut visited = HashSet::new();
        let mut skipped = 0;
        for _ in 0..MAX_PAGES {
            let Some(address) = next.take() else { break };
            let address = super::transport::public_url(&address)?;
            if address.host_str() != Some("www.ebi.ac.uk")
                || !address.path().eq_ignore_ascii_case(&path)
                || !visited.insert(address.clone())
            {
                return Err(Error::Address);
            }
            let response = self.json(address.as_str(), cancel)?;
            if release.is_some() && response.provenance.release != release {
                return Err(Error::Data(
                    "InterPro returned data from different releases.",
                ));
            }
            let page: RawPage = serde_json::from_slice(&response.body)?;
            let provenance = Arc::new(response.provenance.clone());
            overlay.provenance.push(response.provenance);
            next = resolve_next(&address, page.next)?;
            let feature_start = overlay.features.len();
            for entry in page.results {
                append_entry(
                    entry,
                    &accession,
                    sequence.len(),
                    &mut overlay.features,
                    &mut skipped,
                );
            }
            for feature in &mut overlay.features[feature_start..] {
                feature.provenance = Some(provenance.clone());
            }
        }
        if next.is_some() {
            overlay
                .warnings
                .push("Additional InterPro pages exceed the retrieval limit.".to_owned());
        }
        if skipped > 0 {
            overlay.warnings.push(format!(
                "InterPro returned {skipped} matches without valid residue coordinates."
            ));
        }
        Ok(overlay)
    }
}

fn resolve_next(page: &Url, next: Option<String>) -> Result<Option<String>, Error> {
    next.map(|next| page.join(&next).map(Into::into).map_err(|_| Error::Address))
        .transpose()
}

fn append_entry(
    entry: RawEntry,
    accession: &str,
    length: usize,
    features: &mut Vec<Feature>,
    skipped: &mut usize,
) {
    for protein in entry.proteins {
        if !protein.accession.eq_ignore_ascii_case(accession) || protein.protein_length != length {
            *skipped += protein.entry_protein_locations.len();
            continue;
        }
        for location in protein.entry_protein_locations {
            match into_feature(&entry.metadata, location, length) {
                Some(feature) => features.push(feature),
                None => *skipped += 1,
            }
        }
    }
}

fn into_feature(
    metadata: &RawEntryMetadata,
    location: RawLocation,
    length: usize,
) -> Option<Feature> {
    let mut segments: Vec<_> = location
        .fragments
        .into_iter()
        .map(|fragment| {
            one_based_range(fragment.start, fragment.end).filter(|range| range.end <= length)
        })
        .collect::<Option<_>>()?;
    segments.sort_unstable_by_key(|range| range.start);
    if segments.windows(2).any(|pair| pair[0].end > pair[1].start) {
        return None;
    }
    let range = segments.first()?.start..segments.last()?.end;
    let geometry = match (segments.len(), range.len()) {
        (1, 1) => FeatureGeometry::Site,
        (1, _) => FeatureGeometry::Span,
        _ => FeatureGeometry::Segments(segments),
    };
    let kind = match metadata.kind.as_str() {
        "domain" => "Domain",
        "family" | "homologous_superfamily" => "Family",
        "repeat" => "Repeat",
        "active_site" => "Active site",
        "binding_site" => "Binding site",
        "conserved_site" | "site" => "Motif",
        "ptm" => "Modified residue",
        kind => kind,
    };
    let mut details = Vec::new();
    if let Some(accession) = &metadata.integrated {
        details.push(("InterPro".to_owned(), accession.clone()));
    }
    if let Some(score) = location.score {
        details.push(("Score".to_owned(), score.to_string()));
    }
    Some(Feature {
        range,
        kind: kind.to_owned(),
        description: metadata
            .name
            .clone()
            .unwrap_or_else(|| metadata.accession.clone()),
        id: Some(metadata.accession.clone()),
        source: Some(metadata.source_database.clone()),
        evidence: Vec::new(),
        geometry,
        details,
        provenance: None,
    })
}

#[derive(Deserialize)]
struct RawProtein {
    metadata: RawProteinMetadata,
    extra_fields: RawExtraFields,
}

#[derive(Deserialize)]
struct RawProteinMetadata {
    accession: String,
}

#[derive(Deserialize)]
struct RawExtraFields {
    sequence: String,
}

#[derive(Deserialize)]
struct RawPage {
    next: Option<String>,
    results: Vec<RawEntry>,
}

#[derive(Deserialize)]
struct RawEntry {
    metadata: RawEntryMetadata,
    proteins: Vec<RawProteinMatch>,
}

#[derive(Deserialize)]
struct RawEntryMetadata {
    accession: String,
    name: Option<String>,
    source_database: String,
    #[serde(rename = "type")]
    kind: String,
    integrated: Option<String>,
}

#[derive(Deserialize)]
struct RawProteinMatch {
    accession: String,
    protein_length: usize,
    entry_protein_locations: Vec<RawLocation>,
}

#[derive(Deserialize)]
struct RawLocation {
    fragments: Vec<RawFragment>,
    score: Option<serde_json::Value>,
}

#[derive(Deserialize)]
struct RawFragment {
    start: usize,
    end: usize,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserves_the_gaps_between_interpro_fragments() {
        let entry: RawEntry = serde_json::from_str(r#"{
            "metadata":{"accession":"IPR000001","type":"domain","name":"Example","source_database":"interpro"},
            "proteins":[{"accession":"p00001","protein_length":20,"entry_protein_locations":[
                {"fragments":[{"start":9,"end":11},{"start":1,"end":3}]},
                {"fragments":[{"start":20,"end":23}]}
            ]}]
        }"#).unwrap();
        let mut features = Vec::new();
        let mut skipped = 0;
        append_entry(entry, "P00001", 20, &mut features, &mut skipped);
        assert_eq!(skipped, 1);
        assert_eq!(features[0].range, 0..11);
        assert_eq!(
            features[0].geometry,
            FeatureGeometry::Segments(vec![0..3, 8..11])
        );
    }
}
