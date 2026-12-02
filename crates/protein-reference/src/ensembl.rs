use crate::ensembl_cohort::EnsemblCohort;
use crate::{
    Client, CrossReference, Database, Error, Feature, FeatureGeometry, GenomicSegment,
    ProteinHaplotype, ProteinHomolog, ProteinRecord, Provenance, TranscriptCodon,
    TranscriptContext, TranscriptExon, Translation, identifier, one_based_range, sequence_bytes,
};
use serde::Deserialize;
use serde_json::Value;
use std::{
    collections::BTreeMap,
    ops::Range,
    sync::{Arc, atomic::AtomicBool},
};

impl Client {
    pub(crate) fn lookup_ensembl(
        &self,
        accession: &str,
        cancel: &AtomicBool,
    ) -> Result<ProteinRecord, Error> {
        let key = identifier(accession, "Ensembl")?;
        self.with_ensembl_cohort(&format!("protein:{key}"), None, cancel, |cohort| {
            cohort.lookup_ensembl(accession)
        })
    }

    pub fn ensembl_transcript(
        &self,
        transcript_id: &str,
        cancel: &AtomicBool,
    ) -> Result<TranscriptContext, Error> {
        self.ensembl_transcript_in_release(transcript_id, None, None, cancel)
    }

    pub fn ensembl_transcript_for_record(
        &self,
        record: &ProteinRecord,
        cancel: &AtomicBool,
    ) -> Result<TranscriptContext, Error> {
        let id = record
            .transcript_id
            .as_deref()
            .ok_or(Error::Data("This protein has no linked transcript."))?;
        let release = (record.database == Database::Ensembl)
            .then_some(record.provenance.release.as_deref())
            .flatten();
        let linked_record = (record.database == Database::UniProt).then_some(record);
        self.ensembl_transcript_in_release(id, release, linked_record, cancel)
    }

    fn ensembl_transcript_in_release(
        &self,
        transcript_id: &str,
        release: Option<&str>,
        linked_record: Option<&ProteinRecord>,
        cancel: &AtomicBool,
    ) -> Result<TranscriptContext, Error> {
        let key = identifier(transcript_id, "Ensembl")?;
        self.with_ensembl_cohort(&format!("transcript:{key}"), release, cancel, |cohort| {
            let mut context = cohort.ensembl_transcript(transcript_id)?;
            if let Some(record) = linked_record {
                cohort.verify_linked_peptide(&mut context, record)?;
            }
            Ok(context)
        })
    }

    pub fn ensembl_haplotypes(
        &self,
        context: &TranscriptContext,
        cancel: &AtomicBool,
    ) -> Result<(Vec<ProteinHaplotype>, Provenance), Error> {
        self.with_ensembl_cohort(
            &format!("haplotypes:{}", context.id),
            context.release(),
            cancel,
            |cohort| cohort.ensembl_haplotypes(context),
        )
    }

    pub fn ensembl_homologs(
        &self,
        context: &TranscriptContext,
        cancel: &AtomicBool,
    ) -> Result<(Vec<ProteinHomolog>, Provenance), Error> {
        self.with_ensembl_cohort(
            &format!("homologs:{}", context.id),
            context.release(),
            cancel,
            |cohort| cohort.ensembl_homologs(context),
        )
    }

    pub fn ensembl_genomic_mapping(
        &self,
        record: &ProteinRecord,
        residues: Range<usize>,
        cancel: &AtomicBool,
    ) -> Result<(Vec<GenomicSegment>, Provenance), Error> {
        let key = format!(
            "genomic:{}:{}..{}",
            record.accession, residues.start, residues.end
        );
        self.with_ensembl_cohort(
            &key,
            record.provenance.release.as_deref(),
            cancel,
            |cohort| cohort.ensembl_genomic_mapping(record, residues.clone()),
        )
    }
}

impl EnsemblCohort<'_> {
    fn lookup_ensembl(&self, accession: &str) -> Result<ProteinRecord, Error> {
        let requested = ensembl_id(accession)?;
        let path = format!("/lookup/id/{}", requested.stable);
        let (lookup, info): (RawLookup, _) = self.json(&path)?;
        let mut additional_provenance = vec![info];
        if !requested.applies_to(&lookup.id, lookup.version) {
            return Err(Error::Data(
                "The requested Ensembl ID or version is unavailable.",
            ));
        }
        let (translation, transcript_id) = match lookup.object_type.as_deref() {
            Some("Translation") => {
                let transcript_id = lookup.parent.clone();
                (lookup, transcript_id)
            }
            Some("Transcript") => {
                let (expanded, provenance): (RawLookup, _) =
                    self.json(&format!("{path}?expand=1"))?;
                if expanded.id != lookup.id || expanded.version != lookup.version {
                    return Err(Error::Data("The requested transcript changed."));
                }
                additional_provenance.push(provenance);
                (
                    *expanded
                        .translation
                        .ok_or(Error::Data("This transcript has no protein translation."))?,
                    Some(versioned(&lookup.id, lookup.version)),
                )
            }
            _ => return Err(Error::Identifier("Ensembl protein or transcript")),
        };
        let stable = ensembl_id(&translation.id)?;
        let (peptide, provenance): (RawSequence, _) =
            self.json(&format!("/sequence/id/{}?type=protein", stable.stable))?;
        if !stable.applies_to(&peptide.id, peptide.version)
            || peptide
                .version
                .zip(translation.version)
                .is_some_and(|(sequence, lookup)| sequence != lookup)
        {
            return Err(Error::Data("The peptide and translation versions differ."));
        }
        let sequence = sequence_bytes(peptide.seq)?;
        if translation
            .length
            .is_some_and(|length| length != sequence.len())
        {
            return Err(Error::Data(
                "The peptide length does not match the translation.",
            ));
        }
        let mut record = ProteinRecord {
            database: Database::Ensembl,
            accession: stable.stable,
            version: translation.version.map(|version| version.to_string()),
            name: translation
                .display_name
                .or(peptide.desc)
                .unwrap_or(translation.id),
            organism: translation.species,
            sequence,
            features: Vec::new(),
            references: Vec::new(),
            transcript_id,
            provenance,
            additional_provenance,
            warnings: Vec::new(),
        };
        self.add_ensembl_features(&mut record)?;
        self.add_ensembl_links(&mut record)?;
        Ok(record)
    }

    fn ensembl_transcript(&self, transcript_id: &str) -> Result<TranscriptContext, Error> {
        let id = ensembl_id(transcript_id)?;
        let (transcript, provenance): (RawLookup, _) =
            self.json(&format!("/lookup/id/{}?expand=1", id.stable))?;
        if !id.applies_to(&transcript.id, transcript.version)
            || transcript.object_type.as_deref() != Some("Transcript")
        {
            return Err(Error::Data(
                "The requested transcript or version is unavailable.",
            ));
        }
        let mut context = TranscriptContext {
            id: transcript.id.clone(),
            version: transcript.version,
            gene_id: transcript.parent.clone(),
            species: transcript.species.clone(),
            assembly: transcript.assembly_name.clone(),
            cdna: None,
            cds: None,
            cds_in_cdna: None,
            exons: Vec::new(),
            translations: transcript.as_translation().into_iter().collect(),
            provenance: vec![provenance],
            warnings: Vec::new(),
            verified_linked_peptide: None,
        };
        self.add_transcript_sequences(&mut context)?;
        if let Some(cdna) = context.cdna.as_ref() {
            context.exons = transcript.project_exons(cdna.len()).unwrap_or_default();
            if !transcript.exons.is_empty() && context.exons.is_empty() {
                context
                    .warnings
                    .push("The exon lengths do not match the cDNA.".to_owned());
            }
            if let Some(cds) = context.cds.as_ref() {
                context.cds_in_cdna = unique_subsequence(cdna, cds);
                if context.cds_in_cdna.is_none() {
                    context
                        .warnings
                        .push("The CDS does not have one exact location in the cDNA.".to_owned());
                }
            }
        }
        if let Some(gene_id) = &context.gene_id {
            let gene = ensembl_id(gene_id)?;
            let result = self.json::<RawLookup>(&format!("/lookup/id/{}?expand=1", gene.stable));
            if let Some((result, provenance)) = optional(result, "Isoforms", &mut context.warnings)?
            {
                if !gene.applies_to(&result.id, result.version) {
                    return Err(Error::Data("The gene does not match the requested ID."));
                }
                context.translations.extend(
                    result
                        .transcripts
                        .iter()
                        .filter(|entry| entry.id != transcript.id)
                        .filter_map(RawLookup::as_translation),
                );
                context.provenance.push(provenance);
            }
        }
        Ok(context)
    }

    fn verify_linked_peptide(
        &self,
        context: &mut TranscriptContext,
        record: &ProteinRecord,
    ) -> Result<(), Error> {
        let Some(translation) = context.translation_for_cdna() else {
            return Ok(());
        };
        let protein = ensembl_id(&translation.protein_id)?;
        let result =
            self.json::<RawSequence>(&format!("/sequence/id/{}?type=protein", protein.stable));
        let Some((peptide, provenance)) =
            optional(result, "Linked protein sequence", &mut context.warnings)?
        else {
            return Ok(());
        };
        if !protein.applies_to(&peptide.id, peptide.version)
            || !record.matches_sequence(peptide.seq.as_bytes())
        {
            context.warnings.push(
                "The UniProt sequence differs from the linked Ensembl translation.".to_owned(),
            );
            return Ok(());
        }
        context.verified_linked_peptide = Some(sequence_bytes(peptide.seq)?);
        context.provenance.push(provenance);
        Ok(())
    }

    fn ensembl_haplotypes(
        &self,
        context: &TranscriptContext,
    ) -> Result<(Vec<ProteinHaplotype>, Provenance), Error> {
        let species = ensembl_species(context)?;
        let transcript = ensembl_id(&context.id)?;
        let path = format!(
            "/transcript_haplotypes/{species}/{}?sequence=1",
            transcript.stable
        );
        let (response, provenance): (RawHaplotypes, _) = self.json(&path)?;
        let haplotypes = response
            .protein_haplotypes
            .into_iter()
            .map(RawHaplotype::into_public)
            .collect::<Result<_, _>>()?;
        Ok((haplotypes, provenance))
    }

    fn ensembl_homologs(
        &self,
        context: &TranscriptContext,
    ) -> Result<(Vec<ProteinHomolog>, Provenance), Error> {
        let species = ensembl_species(context)?;
        let gene = ensembl_id(
            context
                .gene_id
                .as_deref()
                .ok_or(Error::Data("This transcript has no gene identifier."))?,
        )?;
        let path = format!("/homology/id/{species}/{}?sequence=none", gene.stable);
        let (response, provenance): (RawHomologyResponse, _) = self.json(&path)?;
        let homologs = response
            .data
            .into_iter()
            .filter(|entry| entry.id == gene.stable)
            .flat_map(|entry| entry.homologies)
            .map(|entry| ProteinHomolog {
                gene_id: entry.target.id,
                protein_id: entry.target.protein_id,
                species: entry.target.species,
                relationship: entry.relationship,
                percent_identity: entry.target.perc_id,
            })
            .collect();
        Ok((homologs, provenance))
    }

    fn ensembl_genomic_mapping(
        &self,
        record: &ProteinRecord,
        residues: Range<usize>,
    ) -> Result<(Vec<GenomicSegment>, Provenance), Error> {
        if record.database != Database::Ensembl
            || residues.is_empty()
            || residues.end > record.sequence.len()
        {
            return Err(Error::Data("Select residues in an Ensembl translation."));
        }
        let id = ensembl_id(&record.accession)?;
        let (sequence, _): (RawSequence, _) =
            self.json(&format!("/sequence/id/{}?type=protein", id.stable))?;
        if !id.applies_to(&sequence.id, sequence.version)
            || !record.matches_sequence(sequence.seq.as_bytes())
            || sequence
                .version
                .is_some_and(|version| record.version.as_deref() != Some(&version.to_string()))
        {
            return Err(Error::Data(
                "The Ensembl sequence changed. Retrieve the entry again.",
            ));
        }
        let url = format!(
            "/map/translation/{}/{}..{}",
            id.stable,
            residues.start + 1,
            residues.end
        );
        let (mapping, provenance): (RawMappings, _) = self.json(&url)?;
        let segments = mapping
            .mappings
            .into_iter()
            .map(RawMapping::into_segment)
            .collect::<Result<_, _>>()?;
        Ok((segments, provenance))
    }

    fn add_ensembl_features(&self, record: &mut ProteinRecord) -> Result<(), Error> {
        for (endpoint, label, track) in [
            (
                "protein_feature",
                "Protein signatures",
                FeatureTrack::Signature,
            ),
            ("translation_exon", "Coding exons", FeatureTrack::Exon),
            ("residue_overlap", "Split codons", FeatureTrack::SplitCodon),
            ("transcript_variation", "Variants", FeatureTrack::Variant),
        ] {
            let path = format!(
                "/overlap/translation/{}?feature={endpoint}",
                record.accession
            );
            let result = self.json::<Vec<RawOverlap>>(&path);
            if let Some((features, provenance)) = optional(result, label, &mut record.warnings)? {
                let feature_provenance = Arc::new(provenance.clone());
                let mut skipped = 0;
                for feature in features {
                    if matches!(track, FeatureTrack::Signature) && feature.is_structure_mapping() {
                        if let Some(reference) = feature
                            .into_structure_reference(&record.accession, record.sequence.len())
                        {
                            record.references.push(reference);
                        } else {
                            skipped += 1;
                        }
                    } else if let Some(mut feature) =
                        feature.into_feature(track, &record.accession, &record.sequence)
                    {
                        feature.provenance = Some(feature_provenance.clone());
                        record.features.push(feature);
                    } else {
                        skipped += 1;
                    }
                }
                if skipped != 0 {
                    record.warnings.push(format!(
                        "{label}: {skipped} entries could not be mapped to this sequence."
                    ));
                }
                record.additional_provenance.push(provenance);
            }
        }
        Ok(())
    }

    fn add_ensembl_links(&self, record: &mut ProteinRecord) -> Result<(), Error> {
        let result = self.json::<Vec<RawLink>>(&format!("/xrefs/id/{}", record.accession));
        if let Some((links, provenance)) =
            optional(result, "Cross-references", &mut record.warnings)?
        {
            record
                .references
                .extend(links.into_iter().filter_map(RawLink::into_reference));
            record.additional_provenance.push(provenance);
        }
        Ok(())
    }

    fn add_transcript_sequences(&self, context: &mut TranscriptContext) -> Result<(), Error> {
        for (kind, output) in [("cdna", &mut context.cdna), ("cds", &mut context.cds)] {
            let result =
                self.json::<RawSequence>(&format!("/sequence/id/{}?type={kind}", context.id));
            if let Some((sequence, provenance)) = optional(result, kind, &mut context.warnings)? {
                if sequence.id != context.id || sequence.version != context.version {
                    return Err(Error::Data(
                        "The returned sequence does not match the transcript.",
                    ));
                }
                *output = Some(sequence_bytes(sequence.seq)?);
                context.provenance.push(provenance);
            }
        }
        Ok(())
    }
}

impl TranscriptContext {
    pub(crate) fn release(&self) -> Option<&str> {
        self.provenance.first()?.release.as_deref()
    }

    fn translation_for_cdna(&self) -> Option<&Translation> {
        self.translations.iter().find(|translation| {
            ensembl_id(&translation.transcript_id)
                .is_ok_and(|transcript| transcript.applies_to(&self.id, self.version))
        })
    }

    /// Project a residue of this transcript's verified translation to the CDS and cDNA.
    pub fn codon_at(&self, record: &ProteinRecord, residue: usize) -> Option<TranscriptCodon> {
        if residue >= record.sequence.len() || !record.sequence.iter().all(u8::is_ascii_alphabetic)
        {
            return None;
        }
        let cds = self.cds.as_deref()?;
        let coding_length = record.sequence.len().checked_mul(3)?;
        if cds.len() != coding_length && cds.len() != coding_length.checked_add(3)? {
            return None;
        }
        let applies = match record.database {
            Database::Ensembl => {
                let translation = self.translation_for_cdna()?;
                let protein = ensembl_id(&translation.protein_id).ok()?;
                let version = record
                    .version
                    .as_deref()
                    .and_then(|value| value.parse().ok());
                protein.applies_to(&record.accession, version)
            }
            Database::UniProt => self
                .verified_linked_peptide
                .as_deref()
                .is_some_and(|peptide| record.matches_sequence(peptide)),
        };
        if !applies {
            return None;
        }
        let start = residue.checked_mul(3)?;
        let range = start..start + 3;
        let symbols = cds.get(range.clone())?.try_into().ok()?;
        let cdna = self
            .cds_in_cdna
            .as_ref()
            .map(|coding| (coding.start + range.start)..(coding.start + range.end));
        Some(TranscriptCodon {
            symbols,
            cds: range,
            cdna,
        })
    }
}

pub(crate) fn ensembl_species(context: &TranscriptContext) -> Result<String, Error> {
    let species = context
        .species
        .as_deref()
        .ok_or(Error::Data("This transcript has no species identifier."))?;
    let species = identifier(species, "Ensembl species")?;
    Ok(species.to_ascii_lowercase())
}

fn unique_subsequence(sequence: &[u8], fragment: &[u8]) -> Option<Range<usize>> {
    if fragment.is_empty() {
        return None;
    }
    let start = memchr::memmem::find(sequence, fragment)?;
    if memchr::memmem::find(&sequence[start + 1..], fragment).is_some() {
        return None;
    }
    Some(start..start + fragment.len())
}

fn optional<T>(
    result: Result<T, Error>,
    label: &str,
    warnings: &mut Vec<String>,
) -> Result<Option<T>, Error> {
    match result {
        Ok(value) => Ok(Some(value)),
        Err(Error::Canceled) => Err(Error::Canceled),
        Err(error) => {
            warnings.push(format!("{label} unavailable. {error}"));
            Ok(None)
        }
    }
}

pub(crate) struct StableId {
    pub(crate) stable: String,
    version: Option<u32>,
}

impl StableId {
    fn applies_to(&self, id: &str, version: Option<u32>) -> bool {
        self.stable == id
            && self
                .version
                .is_none_or(|requested| version == Some(requested))
    }
}

pub(crate) fn ensembl_id(value: &str) -> Result<StableId, Error> {
    let input = identifier(value, "Ensembl")?;
    let (stable, version) = match input.split_once('.') {
        Some((stable, version)) => (
            stable.to_owned(),
            Some(version.parse().map_err(|_| Error::Identifier("Ensembl"))?),
        ),
        None => (input, None),
    };
    if !stable
        .bytes()
        .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_')
    {
        return Err(Error::Identifier("Ensembl"));
    }
    Ok(StableId { stable, version })
}

#[derive(Deserialize)]
struct RawLookup {
    id: String,
    version: Option<u32>,
    object_type: Option<String>,
    display_name: Option<String>,
    species: Option<String>,
    assembly_name: Option<String>,
    length: Option<usize>,
    is_canonical: Option<u8>,
    #[serde(rename = "Parent")]
    parent: Option<String>,
    #[serde(rename = "Translation")]
    translation: Option<Box<RawLookup>>,
    #[serde(default, rename = "Transcript")]
    transcripts: Vec<RawLookup>,
    #[serde(default, rename = "Exon")]
    exons: Vec<RawExon>,
}

impl RawLookup {
    fn as_translation(&self) -> Option<Translation> {
        let translation = self.translation.as_ref()?;
        Some(Translation {
            transcript_id: versioned(&self.id, self.version),
            protein_id: versioned(&translation.id, translation.version),
            name: self.display_name.clone(),
            length: translation.length,
            canonical: self.is_canonical == Some(1),
        })
    }

    fn project_exons(&self, cdna_length: usize) -> Option<Vec<TranscriptExon>> {
        let mut start = 0usize;
        let mut exons = Vec::new();
        for exon in &self.exons {
            let genomic = exon.mapping.clone().into_segment().ok()?;
            let length = usize::try_from(genomic.range.end - genomic.range.start).ok()?;
            let end = start.checked_add(length)?;
            exons.push(TranscriptExon {
                id: exon.id.clone(),
                cdna: start..end,
                genomic,
            });
            start = end;
        }
        (start == cdna_length).then_some(exons)
    }
}

#[derive(Deserialize)]
struct RawExon {
    id: String,
    #[serde(flatten)]
    mapping: RawMapping,
}

fn versioned(id: &str, version: Option<u32>) -> String {
    version.map_or_else(|| id.to_owned(), |version| format!("{id}.{version}"))
}

#[derive(Deserialize)]
struct RawSequence {
    id: String,
    version: Option<u32>,
    desc: Option<String>,
    seq: String,
}

#[derive(Clone, Copy)]
enum FeatureTrack {
    Signature,
    Exon,
    SplitCodon,
    Variant,
}

#[derive(Deserialize)]
struct RawOverlap {
    id: Option<String>,
    #[serde(rename = "type")]
    kind: Option<String>,
    seq_region_name: Option<String>,
    start: Option<usize>,
    end: Option<usize>,
    description: Option<String>,
    interpro: Option<String>,
    rank: Option<usize>,
    allele: Option<String>,
    codons: Option<String>,
    residues: Option<String>,
    sift: Option<Value>,
    polyphen: Option<Value>,
    minor_allele_frequency: Option<Value>,
    clinical_significance: Option<Vec<String>>,
}

impl RawOverlap {
    fn is_structure_mapping(&self) -> bool {
        matches!(self.kind.as_deref(), Some("sifts" | "alphafold"))
    }

    fn into_structure_reference(
        self,
        accession: &str,
        sequence_length: usize,
    ) -> Option<CrossReference> {
        if self.seq_region_name.as_deref() != Some(accession) {
            return None;
        }
        let start = self.start?;
        let end = self.end?;
        let coverage = one_based_range(start, end)?;
        if coverage.end > sequence_length {
            return None;
        }
        let mut properties = vec![("Coverage (aa)".to_owned(), format!("{start}–{end}"))];
        add_detail(&mut properties, "Mapping", self.description);
        let id = self.id?;
        let (database, id) = match self.kind.as_deref()? {
            "sifts" => {
                let (entry, chain) = id.split_once('.')?;
                properties.push(("Chain".to_owned(), chain.to_owned()));
                ("PDB", entry.to_ascii_uppercase())
            }
            "alphafold" => ("AlphaFoldDB", id),
            _ => return None,
        };
        Some(CrossReference {
            database: database.to_owned(),
            id,
            properties,
        })
    }

    fn into_feature(
        self,
        track: FeatureTrack,
        accession: &str,
        sequence: &[u8],
    ) -> Option<Feature> {
        if self.seq_region_name.as_deref() != Some(accession) {
            return None;
        }
        let end = self.end?;
        // The last coding exon can also cover the terminal stop codon.
        let display_end = if matches!(track, FeatureTrack::Exon) && end == sequence.len() + 1 {
            sequence.len()
        } else {
            end
        };
        let range = one_based_range(self.start?, display_end)?;
        let observed = sequence.get(range.clone())?;
        let mut details = Vec::new();
        let (kind, description, source) = match track {
            FeatureTrack::Signature => {
                let source = self.kind;
                let kind = match source.as_deref() {
                    Some("MobiDBLite") => "Disorder",
                    Some("Seg" | "seg") => "Low complexity",
                    Some("Prosite_patterns" | "PRINTS") => "Motif",
                    _ => "Domain",
                };
                if let Some(interpro) = self.interpro.filter(|value| !value.is_empty()) {
                    details.push(("InterPro".to_owned(), interpro));
                }
                (kind, self.description, source)
            }
            FeatureTrack::Exon => {
                if display_end != end {
                    details.push((
                        "Terminal stop".to_owned(),
                        "Included in the source exon".to_owned(),
                    ));
                }
                let name = self.rank.map(|rank| format!("Coding exon {rank}"));
                ("Exon", name, None)
            }
            FeatureTrack::SplitCodon => (
                "Split codon",
                Some("Codon spans two exons".to_owned()),
                None,
            ),
            FeatureTrack::Variant => {
                if let Some(residues) = &self.residues
                    && let Some((reference, _)) = residues.split_once('/')
                    && reference != "-"
                    && !observed.eq_ignore_ascii_case(reference.as_bytes())
                {
                    return None;
                }
                add_detail(&mut details, "Consequence", self.kind);
                add_detail(&mut details, "Residues", self.residues.clone());
                add_detail(&mut details, "Alleles", self.allele);
                add_detail(&mut details, "Codons", self.codons);
                add_detail(&mut details, "SIFT", self.sift.and_then(value_text));
                add_detail(&mut details, "PolyPhen", self.polyphen.and_then(value_text));
                add_detail(
                    &mut details,
                    "Minor allele frequency",
                    self.minor_allele_frequency.and_then(value_text),
                );
                let significance = self
                    .clinical_significance
                    .filter(|list| !list.is_empty())
                    .map(|list| list.join(", "));
                add_detail(&mut details, "Clinical significance", significance);
                ("Variant", self.residues, None)
            }
        };
        let description = description
            .filter(|text| !text.is_empty())
            .or_else(|| self.id.clone())
            .unwrap_or_else(|| kind.to_owned());
        let geometry = if range.len() == 1 {
            FeatureGeometry::Site
        } else {
            FeatureGeometry::Span
        };
        Some(Feature {
            range,
            kind: kind.to_owned(),
            description,
            id: self.id,
            source: source.or_else(|| Some("Ensembl".to_owned())),
            evidence: Vec::new(),
            geometry,
            details,
            provenance: None,
        })
    }
}

fn add_detail(details: &mut Vec<(String, String)>, label: &str, detail: Option<String>) {
    if let Some(detail) = detail.filter(|text| !text.is_empty()) {
        details.push((label.to_owned(), detail));
    }
}

fn value_text(value: Value) -> Option<String> {
    match value {
        Value::String(value) => Some(value),
        Value::Number(value) => Some(value.to_string()),
        _ => None,
    }
}

#[derive(Deserialize)]
struct RawLink {
    dbname: Option<String>,
    primary_id: Option<String>,
    display_id: Option<String>,
    description: Option<String>,
}

impl RawLink {
    fn into_reference(self) -> Option<CrossReference> {
        let mut properties = Vec::new();
        add_detail(&mut properties, "Name", self.display_id);
        add_detail(&mut properties, "Description", self.description);
        Some(CrossReference {
            database: self.dbname?,
            id: self.primary_id?,
            properties,
        })
    }
}

#[derive(Deserialize)]
struct RawMappings {
    mappings: Vec<RawMapping>,
}

#[derive(Deserialize)]
struct RawHaplotypes {
    protein_haplotypes: Vec<RawHaplotype>,
}

#[derive(Deserialize)]
struct RawHaplotype {
    name: String,
    seq: String,
    count: Option<u64>,
    frequency: Option<f64>,
    #[serde(default)]
    population_frequencies: BTreeMap<String, f64>,
    #[serde(default)]
    contributing_variants: Vec<String>,
}

impl RawHaplotype {
    fn into_public(self) -> Result<ProteinHaplotype, Error> {
        let frequency = self
            .frequency
            .filter(|frequency| (0.0..=1.0).contains(frequency));
        if self.frequency.is_some() && frequency.is_none() {
            return Err(Error::Data("A haplotype has an invalid frequency."));
        }
        if self
            .population_frequencies
            .values()
            .any(|frequency| !(0.0..=1.0).contains(frequency))
        {
            return Err(Error::Data(
                "A haplotype has an invalid population frequency.",
            ));
        }
        Ok(ProteinHaplotype {
            name: self.name,
            sequence: sequence_bytes(self.seq)?,
            count: self.count,
            frequency,
            population_frequencies: self.population_frequencies.into_iter().collect(),
            variants: self.contributing_variants,
        })
    }
}

#[derive(Deserialize)]
struct RawHomologyResponse {
    data: Vec<RawHomologyEntry>,
}

#[derive(Deserialize)]
struct RawHomologyEntry {
    id: String,
    homologies: Vec<RawHomolog>,
}

#[derive(Deserialize)]
struct RawHomolog {
    #[serde(rename = "type")]
    relationship: String,
    target: RawHomologTarget,
}

#[derive(Deserialize)]
struct RawHomologTarget {
    id: String,
    protein_id: Option<String>,
    species: String,
    perc_id: Option<f64>,
}

#[derive(Clone, Deserialize)]
struct RawMapping {
    seq_region_name: String,
    assembly_name: Option<String>,
    start: u64,
    end: u64,
    strand: i8,
}

impl RawMapping {
    fn into_segment(self) -> Result<GenomicSegment, Error> {
        if self.start == 0 || self.start > self.end || !matches!(self.strand, -1 | 1) {
            return Err(Error::Data("The genomic mapping has invalid coordinates."));
        }
        Ok(GenomicSegment {
            sequence_name: self.seq_region_name,
            range: (self.start - 1)..self.end,
            strand: self.strand,
            assembly: self.assembly_name,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maps_only_variants_with_matching_reference_residues() {
        let raw = r#"{"seq_region_name":"ENSP01","start":2,"end":2,"id":"rs1",
            "type":"missense_variant","residues":"C/R","sift":0.01,"polyphen":"0.99"}"#;
        let parse = || serde_json::from_str::<RawOverlap>(raw).unwrap();
        let feature = parse()
            .into_feature(FeatureTrack::Variant, "ENSP01", b"ACDE")
            .unwrap();
        assert_eq!(feature.range, 1..2);
        assert_eq!(feature.kind, "Variant");
        assert!(
            feature
                .details
                .contains(&("SIFT".to_owned(), "0.01".to_owned()))
        );
        assert!(
            parse()
                .into_feature(FeatureTrack::Variant, "ENSP01", b"AKDE")
                .is_none()
        );
        assert!(
            parse()
                .into_feature(FeatureTrack::Variant, "ENSP02", b"ACDE")
                .is_none()
        );
    }

    #[test]
    fn keeps_reverse_strand_mapping_and_requested_version() {
        let id = ensembl_id("ensp01.3").unwrap();
        assert!(id.applies_to("ENSP01", Some(3)));
        assert!(!id.applies_to("ENSP01", Some(4)));
        assert!(!id.applies_to("ENSP01", None));
        let mapped: RawMapping = serde_json::from_str(
            r#"{
            "seq_region_name":"11","start":500,"end":501,"strand":-1,"assembly_name":"GRCh38"
        }"#,
        )
        .unwrap();
        let mapped = mapped.into_segment().unwrap();
        assert_eq!(mapped.range, 499..501);
        assert_eq!(mapped.strand, -1);
        assert_eq!(mapped.assembly.as_deref(), Some("GRCh38"));
    }

    #[test]
    fn projects_codon_only_for_the_versioned_translation() {
        let mut context = TranscriptContext {
            id: "ENST01".to_owned(),
            version: Some(4),
            gene_id: None,
            species: None,
            assembly: None,
            cdna: Some(b"GGATGGCTTAAGG".to_vec()),
            cds: Some(b"ATGGCTTAA".to_vec()),
            cds_in_cdna: Some(2..11),
            exons: Vec::new(),
            translations: vec![Translation {
                transcript_id: "ENST01.4".to_owned(),
                protein_id: "ENSP01.2".to_owned(),
                name: None,
                length: Some(2),
                canonical: true,
            }],
            provenance: Vec::new(),
            warnings: Vec::new(),
            verified_linked_peptide: None,
        };
        let mut record = ProteinRecord {
            database: Database::Ensembl,
            accession: "ENSP01".to_owned(),
            version: Some("2".to_owned()),
            name: "Protein".to_owned(),
            organism: None,
            sequence: b"MA".to_vec(),
            features: Vec::new(),
            references: Vec::new(),
            transcript_id: Some("ENST01".to_owned()),
            provenance: crate::tests::provenance(),
            additional_provenance: Vec::new(),
            warnings: Vec::new(),
        };
        let codon = context.codon_at(&record, 1).unwrap();
        assert_eq!(codon.symbols, *b"GCT");
        assert_eq!(codon.cds, 3..6);
        assert_eq!(codon.cdna, Some(5..8));
        assert_eq!(unique_subsequence(b"AAAA", b"AAA"), None);
        record.version = Some("1".to_owned());
        assert!(context.codon_at(&record, 1).is_none());
        record.database = Database::UniProt;
        record.accession = "P00001".to_owned();
        assert!(context.codon_at(&record, 1).is_none());
        context.verified_linked_peptide = Some(b"MA".to_vec());
        assert!(context.codon_at(&record, 1).is_some());
        record.sequence[1] = b'V';
        assert!(context.codon_at(&record, 1).is_none());
    }

    #[test]
    fn preserves_provider_haplotype_frequencies_and_protein_sequences() {
        let response: RawHaplotypes = serde_json::from_str(
            r#"{"protein_haplotypes":[{
            "name":"ENSP01:REF","seq":"MC*","count":8,"frequency":0.4,
            "population_frequencies":{"1000GENOMES:example":0.5},"contributing_variants":["rs1"]
        }]}"#,
        )
        .unwrap();
        let haplotype = response
            .protein_haplotypes
            .into_iter()
            .next()
            .unwrap()
            .into_public()
            .unwrap();
        assert_eq!(haplotype.sequence, b"MC*");
        assert_eq!(haplotype.frequency, Some(0.4));
        assert_eq!(
            haplotype.population_frequencies,
            [("1000GENOMES:example".to_owned(), 0.5)]
        );
        assert_eq!(haplotype.variants, ["rs1"]);
    }
}
