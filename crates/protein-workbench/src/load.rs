use cargogene_import::{Annotation, Document, Entry, FlatRecord, Format, Molecule};
use cargogene_protein::{
    FeatureKind, FeatureLocation, ProteinFeature, ProteinRecord, ProteinSequence, ResidueRange,
    SourceReference,
};
use gb_io::seq::{After, Before, Location};
use std::{io, path::Path, sync::atomic::AtomicBool};

const MAX_SYMBOLS: usize = 32 * 1024 * 1024;
const MAX_RECORDS: usize = 32_768;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum LoadMode {
    Declared,
    ExplicitFasta,
}

pub fn read_proteins(
    document: &Document,
    mode: LoadMode,
    cancel: &AtomicBool,
) -> io::Result<Vec<ProteinRecord>> {
    let fasta = document.format == Format::Fasta
        && (mode == LoadMode::ExplicitFasta || protein_fasta(&document.path));
    if !fasta && !document.has_annotated_protein {
        return Ok(Vec::new());
    }

    let mut records = Vec::new();
    let mut current = None;
    let mut total_symbols = 0usize;
    document.visit(cancel, |entry| {
        match entry {
            Entry::FastaHeader(header) if fasta => {
                finish(&mut current, None, &mut records)?;
                let header = header.trim();
                let (name, description) = header
                    .split_once(char::is_whitespace)
                    .map_or((header, None), |(name, rest)| {
                        (name, Some(rest.trim().to_owned()))
                    });
                current = Some(Pending::new(name.to_owned(), description));
            }
            Entry::AnnotatedHeader(header) if header.molecule == Some(Molecule::Protein) => {
                current = Some(Pending::new(header.identifier, None));
            }
            Entry::FastaSymbols(symbols) | Entry::AnnotatedSymbols(symbols) => {
                if let Some(record) = &mut current {
                    total_symbols = total_symbols
                        .checked_add(symbols.len())
                        .filter(|&count| count <= MAX_SYMBOLS)
                        .ok_or_else(|| limit_error("The protein data exceeds 32 MiB."))?;
                    record.symbols.extend(symbols);
                }
            }
            Entry::AnnotatedSequence(record) => finish(&mut current, Some(record), &mut records)?,
            _ => {}
        }
        Ok(())
    })?;
    finish(&mut current, None, &mut records)?;
    if fasta {
        let revision = document
            .revision
            .iter()
            .fold(String::with_capacity(71), |mut hex, byte| {
                use std::fmt::Write as _;
                let _ = write!(&mut hex, "{byte:02x}");
                hex
            });
        for (index, record) in records.iter_mut().enumerate() {
            record.source = Some(SourceReference {
                database: "Local FASTA".into(),
                accession: format!("{} · record {}", record.name, index + 1),
                release: Some(format!("sha256:{revision}")),
                url: None,
            });
        }
    }
    Ok(records)
}

fn protein_fasta(path: &Path) -> bool {
    let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
        return false;
    };
    let name = name.to_ascii_lowercase();
    let name = [".gz", ".bgz", ".bgzf"]
        .into_iter()
        .find_map(|suffix| name.strip_suffix(suffix))
        .unwrap_or(&name);
    name.ends_with(".faa")
}

struct Pending {
    name: String,
    description: Option<String>,
    symbols: Vec<u8>,
}

impl Pending {
    fn new(name: String, description: Option<String>) -> Self {
        Self {
            name,
            description,
            symbols: Vec::new(),
        }
    }
}

fn finish(
    current: &mut Option<Pending>,
    annotation: Option<FlatRecord>,
    records: &mut Vec<ProteinRecord>,
) -> io::Result<()> {
    let Some(current) = current.take() else {
        return Ok(());
    };
    if records.len() >= MAX_RECORDS {
        return Err(limit_error("The file contains too many protein records."));
    }
    let sequence = ProteinSequence::new(current.symbols)
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error.to_string()))?;
    let mut record = ProteinRecord::new(current.name, sequence);
    record.description = current.description;
    if let Some(annotation) = annotation {
        let field = |key| {
            annotation
                .sections
                .iter()
                .find(|field| field.key == key)
                .map(|field| {
                    field
                        .lines
                        .iter()
                        .map(|line| line.trim())
                        .collect::<Vec<_>>()
                        .join(" ")
                })
        };
        record.description = field("DEFINITION").or_else(|| field("DE"));
        record.accession = ["VERSION", "ACCESSION", "AC"].into_iter().find_map(|key| {
            field(key).and_then(|value| {
                value
                    .split([' ', ';'])
                    .find(|part| !part.is_empty())
                    .map(str::to_owned)
            })
        });
        record.source = Some(SourceReference {
            database: "INSDC".into(),
            accession: record
                .accession
                .clone()
                .unwrap_or_else(|| record.name.clone()),
            release: None,
            url: None,
        });
        record.features = annotation
            .features
            .into_iter()
            .map(|feature| annotate(feature, &record))
            .collect();
    }
    records.push(record);
    Ok(())
}

fn annotate(annotation: Annotation, record: &ProteinRecord) -> ProteinFeature {
    let kind = match annotation.kind.as_str() {
        "domain" => FeatureKind::Domain,
        "Region"
            if annotation.qualifiers.iter().any(|field| {
                field.key == "db_xref"
                    && field
                        .value
                        .as_deref()
                        .is_some_and(|value| value.trim_start_matches('"').starts_with("CDD:"))
            }) =>
        {
            FeatureKind::Domain
        }
        "repeat_region" => FeatureKind::Repeat,
        "mat_peptide" => FeatureKind::Chain,
        "sig_peptide" | "propeptide" => FeatureKind::Cleavage,
        "Bond" | "cross_link" => FeatureKind::CrossLink,
        "disulfide" => FeatureKind::DisulfideBond,
        "modified_residue" => FeatureKind::Modification,
        "variation" => FeatureKind::Variant,
        "Protein" | "source" => FeatureKind::Other(annotation.kind.clone()),
        "Site" | "site" => match qualifier(&annotation, "site_type").as_deref() {
            Some("active") => FeatureKind::ActiveSite,
            Some("binding") => FeatureKind::BindingSite,
            Some("metal-binding") => FeatureKind::MetalBinding,
            Some(value) => FeatureKind::Other(value.to_owned()),
            None => FeatureKind::Other(annotation.kind.clone()),
        },
        _ => FeatureKind::Other(annotation.kind.clone()),
    };
    let location = annotation
        .parsed_location
        .as_ref()
        .and_then(|location| precise_location(location, record.sequence.len()))
        .unwrap_or_else(|| FeatureLocation::Unmapped(annotation.location.clone()));
    let label = ["region_name", "site_type", "bond_type", "product", "label"]
        .into_iter()
        .find_map(|key| qualifier(&annotation, key))
        .unwrap_or(annotation.kind.clone());
    let mut feature = ProteinFeature::new(kind, label, location);
    feature.source = record.source.clone();
    feature.evidence = annotation
        .qualifiers
        .iter()
        .filter_map(|field| {
            matches!(field.key.as_str(), "experiment" | "inference")
                .then(|| field.value.as_deref().map(unquote))
                .flatten()
        })
        .collect();
    let details = std::iter::once(format!("INSDC location · {}", annotation.location))
        .chain(annotation.qualifiers.into_iter().map(|field| {
            field.value.map_or_else(
                || field.key.clone(),
                |value| format!("{} · {}", field.key, unquote(&value)),
            )
        }))
        .collect::<Vec<_>>()
        .join("\n");
    feature.description = Some(details);
    feature
}

fn precise_location(location: &Location, length: usize) -> Option<FeatureLocation> {
    fn span(location: &Location, length: usize) -> Option<ResidueRange> {
        let Location::Range((start, Before(false)), (end, After(false))) = location else {
            return None;
        };
        let start = usize::try_from(*start).ok()?;
        let end = usize::try_from(*end).ok()?;
        if end > length {
            return None;
        }
        ResidueRange::new(start, end)
    }
    match location {
        Location::Range(..) => {
            let range = span(location, length)?;
            if range.len() == 1 {
                Some(FeatureLocation::Site(range.start()))
            } else {
                Some(FeatureLocation::Span(range))
            }
        }
        Location::Join(parts) | Location::Order(parts) => {
            let segments = parts
                .iter()
                .map(|location| span(location, length))
                .collect::<Option<Vec<_>>>()?;
            Some(FeatureLocation::Segments(segments))
        }
        Location::Bond(parts) => {
            let [first, second] = parts.as_slice() else {
                return None;
            };
            let first = span(first, length).filter(|range| range.len() == 1)?;
            let second = span(second, length).filter(|range| range.len() == 1)?;
            Some(FeatureLocation::Bond(first.start(), second.start()))
        }
        _ => None,
    }
}

fn qualifier(annotation: &Annotation, key: &str) -> Option<String> {
    annotation
        .qualifiers
        .iter()
        .find(|field| field.key == key)
        .and_then(|field| field.value.as_deref())
        .map(unquote)
}

fn unquote(value: &str) -> String {
    value
        .strip_prefix('"')
        .and_then(|value| value.strip_suffix('"'))
        .unwrap_or(value)
        .replace("\"\"", "\"")
}

fn limit_error(reason: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

#[cfg(test)]
mod tests {
    use super::*;
    use cargogene_import::{Limits, import};

    #[test]
    fn opens_only_declared_fasta_until_the_user_selects_protein() {
        let directory = tempfile::tempdir().unwrap();
        let sequence = b">ambiguous a description\nACGT\n>gapped\nM?-AC*\n";
        let plain = directory.path().join("records.fasta");
        let declared = directory.path().join("records.faa");
        std::fs::write(&plain, sequence).unwrap();
        std::fs::write(&declared, sequence).unwrap();
        let cancel = AtomicBool::new(false);
        let plain = import(&plain, Limits::default(), &cancel).unwrap();
        let declared = import(&declared, Limits::default(), &cancel).unwrap();
        assert!(
            read_proteins(&plain, LoadMode::Declared, &cancel)
                .unwrap()
                .is_empty()
        );
        let explicit = read_proteins(&plain, LoadMode::ExplicitFasta, &cancel).unwrap();
        assert_eq!(
            explicit,
            read_proteins(&declared, LoadMode::Declared, &cancel).unwrap()
        );
        assert_eq!(explicit[0].description.as_deref(), Some("a description"));
        assert_eq!(explicit[1].sequence.symbols(), b"M?-AC*");
        let mut output = Vec::new();
        crate::write_fasta(&explicit[0], &mut output).unwrap();
        assert_eq!(&output, b">ambiguous a description\nACGT\n");
    }

    #[test]
    fn retains_genpept_bonds_and_unmapped_feature_locations() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("annotated.gpff");
        std::fs::write(
            &path,
            concat!(
                "LOCUS       SYNTHETIC                  6 aa            linear\n",
                "DEFINITION  Synthetic example.\n",
                "ACCESSION   TEST\n",
                "VERSION     TEST.1\n",
                "FEATURES             Location/Qualifiers\n",
                "     Bond            bond(2,5)\n",
                "                     /bond_type=\"disulfide\"\n",
                "     Region          <2..5\n",
                "                     /region_name=\"uncertain\"\n",
                "ORIGIN\n",
                "        1 scvgcr\n",
                "//\n",
            ),
        )
        .unwrap();
        let cancel = AtomicBool::new(false);
        let imported = import(&path, Limits::default(), &cancel).unwrap();
        let records = read_proteins(&imported, LoadMode::Declared, &cancel).unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].accession.as_deref(), Some("TEST.1"));
        assert!(
            matches!(records[0].features[0].location, FeatureLocation::Bond(a, b)
            if (a.one_based(), b.one_based()) == (2, 5))
        );
        assert_eq!(
            records[0].features[1].location,
            FeatureLocation::Unmapped("<2..5".into())
        );
    }
}
