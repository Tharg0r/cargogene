//! Public protein reference data and structure files.

mod domain;
mod ensembl;
mod ensembl_cohort;
mod ensembl_tree;
mod interpro;
mod transport;
mod uniprot;

pub use domain::{annotation_features, as_protein, interpro_overlay_features};
pub use ensembl_tree::{EnsemblGeneTree, GeneTreeNode};
use serde::{Deserialize, Serialize};
use std::{
    io,
    ops::Range,
    path::PathBuf,
    sync::{Arc, atomic::AtomicBool},
};
use transport::{Accept, Response, Transport};
use url::Url;

const METADATA_LIMIT: usize = 8 * 1024 * 1024;
const ASSET_LIMIT: usize = 64 * 1024 * 1024;
const ENSEMBL: &str = "https://rest.ensembl.org";
const UNIPROT: &str = "https://rest.uniprot.org";
const ALPHAFOLD: &str = "https://alphafold.ebi.ac.uk";
const RCSB_FILES: &str = "https://files.rcsb.org";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Database {
    UniProt,
    Ensembl,
}

impl Database {
    pub fn name(self) -> &'static str {
        match self {
            Self::UniProt => "UniProt",
            Self::Ensembl => "Ensembl",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct Provenance {
    pub url: String,
    pub release: Option<String>,
    pub retrieved_at_unix: u64,
    pub sha256: String,
}

#[derive(Debug, Clone)]
pub struct ProteinRecord {
    pub database: Database,
    pub accession: String,
    pub version: Option<String>,
    pub name: String,
    pub organism: Option<String>,
    pub sequence: Vec<u8>,
    pub features: Vec<Feature>,
    pub references: Vec<CrossReference>,
    pub transcript_id: Option<String>,
    pub provenance: Provenance,
    pub additional_provenance: Vec<Provenance>,
    pub warnings: Vec<String>,
}

impl ProteinRecord {
    /// Check if the reference coordinates apply to this sequence.
    pub fn matches_sequence(&self, sequence: &[u8]) -> bool {
        self.sequence.eq_ignore_ascii_case(sequence)
    }
}

#[derive(Debug, Clone)]
pub struct SearchHit {
    pub accession: String,
    pub name: String,
    pub organism: Option<String>,
    pub length: Option<usize>,
    pub reviewed: bool,
}

#[derive(Debug, Clone)]
pub struct CrossReference {
    pub database: String,
    pub id: String,
    pub properties: Vec<(String, String)>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Feature {
    /// A zero-based range that excludes its end.
    pub range: Range<usize>,
    pub kind: String,
    pub description: String,
    pub id: Option<String>,
    pub source: Option<String>,
    pub evidence: Vec<String>,
    pub geometry: FeatureGeometry,
    pub details: Vec<(String, String)>,
    pub provenance: Option<Arc<Provenance>>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FeatureGeometry {
    Span,
    Site,
    Bond,
    Segments(Vec<Range<usize>>),
}

#[derive(Debug, Clone)]
pub struct FeatureOverlay {
    pub features: Vec<Feature>,
    pub provenance: Vec<Provenance>,
    pub warnings: Vec<String>,
    sequence: Vec<u8>,
}

impl FeatureOverlay {
    pub fn matches_sequence(&self, sequence: &[u8]) -> bool {
        self.sequence.eq_ignore_ascii_case(sequence)
    }
}

#[derive(Debug, Clone)]
pub struct TranscriptContext {
    pub id: String,
    pub version: Option<u32>,
    pub gene_id: Option<String>,
    pub species: Option<String>,
    pub assembly: Option<String>,
    pub cdna: Option<Vec<u8>>,
    pub cds: Option<Vec<u8>>,
    pub cds_in_cdna: Option<Range<usize>>,
    pub exons: Vec<TranscriptExon>,
    pub translations: Vec<Translation>,
    pub provenance: Vec<Provenance>,
    pub warnings: Vec<String>,
    verified_linked_peptide: Option<Vec<u8>>,
}

#[derive(Debug, Clone)]
pub struct TranscriptExon {
    pub id: String,
    pub cdna: Range<usize>,
    pub genomic: GenomicSegment,
}

#[derive(Debug, Clone)]
pub struct TranscriptCodon {
    pub symbols: [u8; 3],
    pub cds: Range<usize>,
    pub cdna: Option<Range<usize>>,
}

#[derive(Debug, Clone)]
pub struct ProteinHaplotype {
    pub name: String,
    pub sequence: Vec<u8>,
    pub count: Option<u64>,
    pub frequency: Option<f64>,
    pub population_frequencies: Vec<(String, f64)>,
    pub variants: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct ProteinHomolog {
    pub gene_id: String,
    pub protein_id: Option<String>,
    pub species: String,
    pub relationship: String,
    pub percent_identity: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct Translation {
    pub transcript_id: String,
    pub protein_id: String,
    pub name: Option<String>,
    pub length: Option<usize>,
    pub canonical: bool,
}

#[derive(Debug, Clone)]
pub struct GenomicSegment {
    pub sequence_name: String,
    pub range: Range<u64>,
    pub strand: i8,
    pub assembly: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StructureKind {
    Experimental,
    Predicted,
}

#[derive(Debug)]
pub struct StructureAsset {
    pub id: String,
    pub kind: StructureKind,
    pub coordinates: Vec<u8>,
    pub pae: Option<Vec<u8>>,
    pub sequence: Option<Vec<u8>>,
    pub range: Option<Range<usize>>,
    pub provenance: Provenance,
    pub pae_provenance: Option<Provenance>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct AlphaFoldModel {
    pub id: String,
    pub version: Option<String>,
    pub sequence: Option<Vec<u8>>,
    pub range: Option<Range<usize>>,
    pub coordinates_url: String,
    pub pae_url: Option<String>,
}

impl AlphaFoldModel {
    /// Check a model's reported sequence at its reported reference location.
    pub fn matches_sequence(&self, sequence: &[u8]) -> bool {
        self.range
            .as_ref()
            .zip(self.sequence.as_deref())
            .is_some_and(|(range, model)| {
                sequence
                    .get(range.clone())
                    .is_some_and(|expected| model.eq_ignore_ascii_case(expected))
            })
    }
}

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("Enter a valid {0} identifier.")]
    Identifier(&'static str),
    #[error("Enter a UniProt search of 1 to 200 characters.")]
    Query,
    #[error("The request was canceled.")]
    Canceled,
    #[error("The request timed out.")]
    Timeout,
    #[error("The database returned HTTP {0}.")]
    Status(u16),
    #[error("The download exceeds its size limit.")]
    Limit,
    #[error("The database supplied an unsupported address.")]
    Address,
    #[error("The database returned invalid data. {0}")]
    Data(&'static str),
    #[error("The Ensembl release changed. Retrieve the entry again.")]
    ReleaseChanged,
    #[error("This Ensembl result is unavailable in the offline cache.")]
    OfflineMiss,
    #[error("The database returned invalid JSON. {0}")]
    Json(#[from] serde_json::Error),
    #[error("The download failed. {0}")]
    Network(String),
    #[error("The reference service could not start. {0}")]
    Io(#[from] io::Error),
}

/// A blocking client for background jobs. Each method uses a public identifier or search text.
pub struct Client {
    transport: Transport,
}

impl Client {
    pub fn new(cache_directory: impl Into<PathBuf>) -> Result<Self, Error> {
        Ok(Self {
            transport: Transport::new(cache_directory.into())?,
        })
    }

    pub fn lookup(
        &self,
        database: Database,
        accession: &str,
        cancel: &AtomicBool,
    ) -> Result<ProteinRecord, Error> {
        match database {
            Database::UniProt => self.lookup_uniprot(accession, cancel),
            Database::Ensembl => self.lookup_ensembl(accession, cancel),
        }
    }

    pub fn pdb(&self, id: &str, cancel: &AtomicBool) -> Result<StructureAsset, Error> {
        let id = id.trim().to_ascii_uppercase();
        let legacy = id.len() == 4
            && id.as_bytes().first().is_some_and(u8::is_ascii_digit)
            && id.bytes().all(|symbol| symbol.is_ascii_alphanumeric());
        let extended = id.strip_prefix("PDB_").is_some_and(|entry| {
            entry.len() == 8 && entry.bytes().all(|symbol| symbol.is_ascii_alphanumeric())
        });
        if !(legacy || extended) {
            return Err(Error::Identifier("PDB"));
        }
        let response = self.transport.get(
            &format!("{RCSB_FILES}/download/{id}.cif"),
            Accept::Binary,
            ASSET_LIMIT,
            cancel,
        )?;
        let asset = StructureAsset {
            id,
            kind: StructureKind::Experimental,
            coordinates: response.body,
            pae: None,
            sequence: None,
            range: None,
            provenance: response.provenance,
            pae_provenance: None,
            warnings: Vec::new(),
        };
        Ok(asset)
    }

    pub fn alphafold_models(
        &self,
        accession: &str,
        cancel: &AtomicBool,
    ) -> Result<Vec<AlphaFoldModel>, Error> {
        let accession = identifier(accession, "UniProt")?;
        let response = self.json(&format!("{ALPHAFOLD}/api/prediction/{accession}"), cancel)?;
        parse_alphafold(&response.body)
    }

    pub fn load_alphafold(
        &self,
        model: &AlphaFoldModel,
        cancel: &AtomicBool,
    ) -> Result<StructureAsset, Error> {
        let coordinates_url = alphafold_asset_url(&model.coordinates_url, ".cif")?;
        let identity = alphafold_file_identity(&coordinates_url, "-model_v", ".cif")
            .filter(|identity| {
                identity.0 == model.id
                    && model
                        .version
                        .as_deref()
                        .is_none_or(|version| version.parse::<u32>().ok() == Some(identity.1))
            })
            .ok_or(Error::Data(
                "The AlphaFold coordinate file does not match the selected model and release.",
            ))?;
        let response = self.transport.get(
            coordinates_url.as_str(),
            Accept::Binary,
            ASSET_LIMIT,
            cancel,
        )?;
        if !matches_alphafold_file(&response.provenance.url, "-model_v", ".cif", identity) {
            return Err(Error::Data(
                "The retrieved AlphaFold coordinate file does not match the selected model and release.",
            ));
        }
        let release = identity.1.to_string();
        let mut asset = StructureAsset {
            id: model.id.clone(),
            kind: StructureKind::Predicted,
            coordinates: response.body,
            pae: None,
            sequence: model.sequence.clone(),
            range: model.range.clone(),
            provenance: response.provenance,
            pae_provenance: None,
            warnings: Vec::new(),
        };
        asset.provenance.release = Some(release.clone());
        if let Some(address) = &model.pae_url {
            let url = alphafold_asset_url(address, ".json").ok().filter(|url| {
                alphafold_file_identity(url, "-predicted_aligned_error_v", ".json")
                    == Some(identity)
            });
            if let Some(url) = url {
                match self
                    .transport
                    .get(url.as_str(), Accept::Json, ASSET_LIMIT, cancel)
                {
                    Ok(mut response)
                        if matches_alphafold_file(
                            &response.provenance.url,
                            "-predicted_aligned_error_v",
                            ".json",
                            identity,
                        ) =>
                    {
                        response.provenance.release = Some(release);
                        asset.pae = Some(response.body);
                        asset.pae_provenance = Some(response.provenance);
                    }
                    Ok(_) => asset.warnings.push(
                        "The retrieved PAE file does not match the model and release.".into(),
                    ),
                    Err(Error::Canceled) => return Err(Error::Canceled),
                    Err(error) => asset.warnings.push(format!("PAE is unavailable. {error}")),
                }
            } else {
                asset
                    .warnings
                    .push("The PAE file does not match the AlphaFold model and release.".into());
            }
        }
        Ok(asset)
    }

    fn json(&self, url: &str, cancel: &AtomicBool) -> Result<Response, Error> {
        self.transport
            .get(url, Accept::Json, METADATA_LIMIT, cancel)
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RawModel {
    entry_id: Option<String>,
    model_entity_id: Option<String>,
    latest_version: Option<u32>,
    sequence: Option<String>,
    sequence_start: Option<usize>,
    sequence_end: Option<usize>,
    uniprot_sequence: Option<String>,
    uniprot_start: Option<usize>,
    uniprot_end: Option<usize>,
    is_complex: Option<bool>,
    cif_url: Option<String>,
    pae_doc_url: Option<String>,
}

fn parse_alphafold(body: &[u8]) -> Result<Vec<AlphaFoldModel>, Error> {
    let records: Vec<RawModel> = serde_json::from_slice(body)?;
    records
        .into_iter()
        .filter_map(|record| {
            let id = record.model_entity_id.or(record.entry_id)?;
            let coordinates_url = record.cif_url?;
            let sequence = record.sequence;
            let uniprot_sequence = record.uniprot_sequence.as_deref();
            let reported_range = record
                .uniprot_start
                .zip(record.uniprot_end)
                .or(record.sequence_start.zip(record.sequence_end));
            let mapping =
                sequence
                    .as_deref()
                    .zip(reported_range)
                    .and_then(|(sequence, (start, end))| {
                        let range = one_based_range(start, end)?;
                        if record.is_complex == Some(true) {
                            return None;
                        }
                        if sequence.len() == range.len() {
                            return Some((sequence.as_bytes().to_vec(), range));
                        }
                        if uniprot_sequence != Some(sequence) {
                            return None;
                        }
                        Some((sequence.as_bytes().get(range.clone())?.to_vec(), range))
                    });
            let (sequence, range) =
                mapping.map_or((None, None), |(seq, range)| (Some(seq), Some(range)));
            let model = AlphaFoldModel {
                id,
                version: record.latest_version.map(|version| version.to_string()),
                sequence,
                range,
                coordinates_url,
                pae_url: record.pae_doc_url,
            };
            Some(Ok(model))
        })
        .collect()
}

fn alphafold_asset_url(address: &str, extension: &str) -> Result<Url, Error> {
    let url = transport::public_url(address)?;
    if url.host_str() != Some("alphafold.ebi.ac.uk")
        || !url.path().starts_with("/files/")
        || !url.path().ends_with(extension)
    {
        return Err(Error::Address);
    }
    Ok(url)
}

fn alphafold_file_identity<'a>(
    url: &'a Url,
    kind: &str,
    extension: &str,
) -> Option<(&'a str, u32)> {
    let name = url.path_segments()?.next_back()?.strip_suffix(extension)?;
    let (entry, version) = name.rsplit_once(kind)?;
    let version = version.parse().ok().filter(|&value| value > 0)?;
    (!entry.strip_prefix("AF-")?.is_empty()).then_some((entry, version))
}

fn matches_alphafold_file(
    address: &str,
    kind: &str,
    extension: &str,
    expected: (&str, u32),
) -> bool {
    transport::public_url(address)
        .is_ok_and(|url| alphafold_file_identity(&url, kind, extension) == Some(expected))
}

fn identifier(input: &str, source: &'static str) -> Result<String, Error> {
    let input = input.trim();
    let mut bytes = input.bytes();
    if !(1..=64).contains(&input.len())
        || !bytes
            .next()
            .is_some_and(|byte| byte.is_ascii_alphanumeric())
        || !bytes.all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.'))
    {
        return Err(Error::Identifier(source));
    }
    Ok(input.to_ascii_uppercase())
}

fn one_based_range(start: usize, end: usize) -> Option<Range<usize>> {
    (start != 0 && start <= end).then(|| (start - 1)..end)
}

fn sequence_bytes(value: String) -> Result<Vec<u8>, Error> {
    let bytes = value.into_bytes();
    if bytes.is_empty()
        || !bytes
            .iter()
            .all(|byte| byte.is_ascii_alphabetic() || matches!(byte, b'*' | b'-'))
    {
        return Err(Error::Data(
            "The sequence is empty or has an invalid symbol.",
        ));
    }
    Ok(bytes)
}

#[cfg(test)]
mod tests {
    use super::*;

    pub(super) fn provenance() -> Provenance {
        Provenance {
            url: format!("{UNIPROT}/uniprotkb/P00001.json"),
            release: Some("2026_01".to_owned()),
            retrieved_at_unix: 1,
            sha256: "abc".to_owned(),
        }
    }

    #[test]
    fn alphafold_fragment_requires_the_reported_reference_range() {
        let models = parse_alphafold(
            br#"[{
            "entryId":"AF-P00001-F2","latestVersion":6,
            "sequence":"ADCE", "uniprotStart":5, "uniprotEnd":8,
            "cifUrl":"https://alphafold.ebi.ac.uk/files/AF-P00001-F2-model_v6.cif"
        }, {
            "entryId":"AF-COMPLEX","isComplex":true,
            "sequence":"ADCE", "uniprotStart":5, "uniprotEnd":8,
            "cifUrl":"https://alphafold.ebi.ac.uk/files/AF-COMPLEX-model_v6.cif"
        }]"#,
        )
        .unwrap();
        assert_eq!(models[0].range, Some(4..8));
        assert!(models[0].matches_sequence(b"AMMNADCE"));
        assert!(!models[0].matches_sequence(b"ADCEAMMN"));
        assert_eq!(models[1].range, None);
        assert!(!models[1].matches_sequence(b"AMMNADCE"));
    }

    #[test]
    fn alphafold_pae_pair_keeps_fragment_and_release_identity() {
        let coordinates = alphafold_asset_url(
            "https://alphafold.ebi.ac.uk/files/AF-P00001-F2-model_v6.cif",
            ".cif",
        )
        .unwrap();
        let model = alphafold_file_identity(&coordinates, "-model_v", ".cif").unwrap();
        assert_eq!(model, ("AF-P00001-F2", 6));
        assert!(matches_alphafold_file(
            "https://alphafold.ebi.ac.uk/files/AF-P00001-F2-predicted_aligned_error_v6.json",
            "-predicted_aligned_error_v",
            ".json",
            model,
        ));
        for name in [
            "AF-P00001-F1-predicted_aligned_error_v6.json",
            "AF-P00001-F2-predicted_aligned_error_v5.json",
            "AF-P00001-F2-confidence_v6.json",
        ] {
            let url = format!("https://alphafold.ebi.ac.uk/files/{name}");
            assert!(!matches_alphafold_file(
                &url,
                "-predicted_aligned_error_v",
                ".json",
                model
            ));
        }
    }

    #[test]
    fn alphafold_assets_require_the_selected_file_type_and_provider() {
        assert!(alphafold_asset_url("https://alphafold.ebi.ac.uk/files/model.cif", ".cif").is_ok());
        assert!(
            alphafold_asset_url("https://alphafold.ebi.ac.uk/files/model.cif", ".json").is_err()
        );
        assert!(alphafold_asset_url("https://rest.uniprot.org/files/model.cif", ".cif").is_err());
        assert!(identifier("../P68871", "UniProt").is_err());
    }
}
