use std::{
    borrow::Cow,
    fs::File,
    io::{self, BufReader, Read, Write},
    path::Path,
    sync::atomic::{AtomicBool, Ordering},
};

use cargogene_protein::{
    FeatureKind, FeatureLocation, FragmentProvenance, OmittedFeatures, ProteinFeature,
    ProteinRecord, ProteinSequence, ResidueIndex, ResidueRange, SourceReference,
};
use serde::{Deserialize, Serialize};

const FORMAT: &str = "cargogene.protein";
const VERSION: u32 = 1;
const FILE_LIMIT: usize = 96 * 1024 * 1024;
const SEQUENCE_LIMIT: usize = 32 * 1024 * 1024;
const FEATURE_LIMIT: usize = 100_000;

pub fn write_working_protein(record: &ProteinRecord, output: &mut impl Write) -> io::Result<()> {
    let file = WorkingProtein::from_record(record)?;
    let mut output = BoundedOutput {
        output,
        remaining: FILE_LIMIT,
    };
    serde_json::to_writer(&mut output, &file).map_err(json_error)?;
    output.write_all(b"\n")
}

pub fn read_working_protein(path: &Path, cancel: &AtomicBool) -> io::Result<ProteinRecord> {
    check_cancel(cancel)?;
    let file = File::open(path)?;
    if file.metadata()?.len() > FILE_LIMIT as u64 {
        return Err(file_limit());
    }
    let input = BoundedInput {
        file,
        remaining: FILE_LIMIT,
        cancel,
    };
    let saved = serde_json::from_reader::<_, WorkingProtein<'static>>(BufReader::new(input));
    check_cancel(cancel)?;
    saved.map_err(json_error)?.into_record(cancel)
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct WorkingProtein<'a> {
    format: Cow<'a, str>,
    version: u32,
    name: Cow<'a, str>,
    description: Option<Cow<'a, str>>,
    sequence: Cow<'a, str>,
    accession: Option<Cow<'a, str>>,
    source: Option<Source<'a>>,
    features: Vec<Feature<'a>>,
    fragment: Option<Fragment<'a>>,
}

impl<'a> WorkingProtein<'a> {
    fn from_record(record: &'a ProteinRecord) -> io::Result<Self> {
        check_counts(record.sequence.symbols().len(), record.features.len())?;
        let sequence = std::str::from_utf8(record.sequence.symbols()).map_err(io::Error::other)?;
        let features = record
            .features
            .iter()
            .map(|feature| Feature::from_feature(feature, record.sequence.len()))
            .collect::<io::Result<Vec<_>>>()?;
        let fragment = record
            .fragment
            .as_ref()
            .map(Fragment::from_fragment)
            .transpose()?;
        Ok(Self {
            format: FORMAT.into(),
            version: VERSION,
            name: record.name.as_str().into(),
            description: borrow_text(&record.description),
            sequence: sequence.into(),
            accession: borrow_text(&record.accession),
            source: record.source.as_ref().map(Source::from),
            features,
            fragment,
        })
    }

    fn into_record(self, cancel: &AtomicBool) -> io::Result<ProteinRecord> {
        if self.format != FORMAT {
            return Err(invalid("The file is not a Cargogene protein record."));
        }
        if self.version != VERSION {
            return Err(invalid(format!(
                "Protein file version {} is unsupported.",
                self.version
            )));
        }
        check_counts(self.sequence.len(), self.features.len())?;
        let sequence = ProteinSequence::new(self.sequence.into_owned().into_bytes())
            .map_err(|error| invalid(error.to_string()))?;
        let mut record = ProteinRecord::new(self.name.into_owned(), sequence);
        record.description = own_text(self.description);
        record.accession = own_text(self.accession);
        record.source = self.source.map(Source::into_source);
        record.fragment = self.fragment.map(Fragment::into_fragment).transpose()?;
        record.features = self
            .features
            .into_iter()
            .map(|feature| {
                check_cancel(cancel)?;
                feature.into_feature(record.sequence.len())
            })
            .collect::<io::Result<Vec<_>>>()?;
        Ok(record)
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Source<'a> {
    database: Cow<'a, str>,
    accession: Cow<'a, str>,
    release: Option<Cow<'a, str>>,
    url: Option<Cow<'a, str>>,
}

impl<'a> From<&'a SourceReference> for Source<'a> {
    fn from(value: &'a SourceReference) -> Self {
        Self {
            database: value.database.as_str().into(),
            accession: value.accession.as_str().into(),
            release: borrow_text(&value.release),
            url: borrow_text(&value.url),
        }
    }
}

impl Source<'_> {
    fn into_source(self) -> SourceReference {
        SourceReference {
            database: self.database.into_owned(),
            accession: self.accession.into_owned(),
            release: own_text(self.release),
            url: own_text(self.url),
        }
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Feature<'a> {
    kind: Kind<'a>,
    label: Cow<'a, str>,
    location: Location<'a>,
    description: Option<Cow<'a, str>>,
    evidence: Vec<Cow<'a, str>>,
    source: Option<Source<'a>>,
    stale: bool,
}

impl<'a> Feature<'a> {
    fn from_feature(value: &'a ProteinFeature, length: usize) -> io::Result<Self> {
        if !matches!(value.location, FeatureLocation::Unmapped(_))
            && value
                .location
                .bounds()
                .is_none_or(|range| range.end() > length)
        {
            return Err(invalid("A feature has a position outside the protein."));
        }
        Ok(Self {
            kind: Kind::from(&value.kind),
            label: value.label.as_str().into(),
            location: Location::from(&value.location),
            description: borrow_text(&value.description),
            evidence: value
                .evidence
                .iter()
                .map(|item| item.as_str().into())
                .collect(),
            source: value.source.as_ref().map(Source::from),
            stale: value.stale,
        })
    }

    fn into_feature(self, length: usize) -> io::Result<ProteinFeature> {
        let mut feature = ProteinFeature::new(
            self.kind.into(),
            self.label.into_owned(),
            self.location.into_location(length)?,
        );
        feature.description = own_text(self.description);
        feature.evidence = self.evidence.into_iter().map(Cow::into_owned).collect();
        feature.source = self.source.map(Source::into_source);
        feature.stale = self.stale;
        Ok(feature)
    }
}

#[derive(Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum Kind<'a> {
    Domain,
    Family,
    Repeat,
    Motif,
    ActiveSite,
    BindingSite,
    MetalBinding,
    Modification,
    DisulfideBond,
    CrossLink,
    Cleavage,
    Chain,
    Transmembrane,
    Disorder,
    LowComplexity,
    SecondaryStructure,
    Variant,
    Exon,
    Other { name: Cow<'a, str> },
}

impl<'a> From<&'a FeatureKind> for Kind<'a> {
    fn from(value: &'a FeatureKind) -> Self {
        match value {
            FeatureKind::Domain => Self::Domain,
            FeatureKind::Family => Self::Family,
            FeatureKind::Repeat => Self::Repeat,
            FeatureKind::Motif => Self::Motif,
            FeatureKind::ActiveSite => Self::ActiveSite,
            FeatureKind::BindingSite => Self::BindingSite,
            FeatureKind::MetalBinding => Self::MetalBinding,
            FeatureKind::Modification => Self::Modification,
            FeatureKind::DisulfideBond => Self::DisulfideBond,
            FeatureKind::CrossLink => Self::CrossLink,
            FeatureKind::Cleavage => Self::Cleavage,
            FeatureKind::Chain => Self::Chain,
            FeatureKind::Transmembrane => Self::Transmembrane,
            FeatureKind::Disorder => Self::Disorder,
            FeatureKind::LowComplexity => Self::LowComplexity,
            FeatureKind::SecondaryStructure => Self::SecondaryStructure,
            FeatureKind::Variant => Self::Variant,
            FeatureKind::Exon => Self::Exon,
            FeatureKind::Other(name) => Self::Other {
                name: name.as_str().into(),
            },
        }
    }
}

impl From<Kind<'_>> for FeatureKind {
    fn from(value: Kind<'_>) -> Self {
        match value {
            Kind::Domain => Self::Domain,
            Kind::Family => Self::Family,
            Kind::Repeat => Self::Repeat,
            Kind::Motif => Self::Motif,
            Kind::ActiveSite => Self::ActiveSite,
            Kind::BindingSite => Self::BindingSite,
            Kind::MetalBinding => Self::MetalBinding,
            Kind::Modification => Self::Modification,
            Kind::DisulfideBond => Self::DisulfideBond,
            Kind::CrossLink => Self::CrossLink,
            Kind::Cleavage => Self::Cleavage,
            Kind::Chain => Self::Chain,
            Kind::Transmembrane => Self::Transmembrane,
            Kind::Disorder => Self::Disorder,
            Kind::LowComplexity => Self::LowComplexity,
            Kind::SecondaryStructure => Self::SecondaryStructure,
            Kind::Variant => Self::Variant,
            Kind::Exon => Self::Exon,
            Kind::Other { name } => Self::Other(name.into_owned()),
        }
    }
}

/// Positions in the file start at one. Both endpoints are included.
#[derive(Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum Location<'a> {
    Span { range: Range },
    Site { position: usize },
    Bond { first: usize, second: usize },
    Segments { ranges: Vec<Range> },
    Unmapped { notation: Cow<'a, str> },
}

impl<'a> From<&'a FeatureLocation> for Location<'a> {
    fn from(value: &'a FeatureLocation) -> Self {
        match value {
            FeatureLocation::Span(range) => Self::Span {
                range: Range::from(*range),
            },
            FeatureLocation::Site(index) => Self::Site {
                position: index.one_based(),
            },
            FeatureLocation::Bond(first, second) => Self::Bond {
                first: first.one_based(),
                second: second.one_based(),
            },
            FeatureLocation::Segments(ranges) => Self::Segments {
                ranges: ranges.iter().copied().map(Range::from).collect(),
            },
            FeatureLocation::Unmapped(notation) => Self::Unmapped {
                notation: notation.as_str().into(),
            },
        }
    }
}

impl Location<'_> {
    fn into_location(self, length: usize) -> io::Result<FeatureLocation> {
        let position = |position| {
            ResidueIndex::from_one_based(position)
                .filter(|index| index.offset() < length)
                .ok_or_else(coordinate_error)
        };
        Ok(match self {
            Self::Span { range } => FeatureLocation::Span(range.into_range(length)?),
            Self::Site { position: site } => FeatureLocation::Site(position(site)?),
            Self::Bond { first, second } => {
                FeatureLocation::Bond(position(first)?, position(second)?)
            }
            Self::Segments { ranges } if ranges.is_empty() => return Err(coordinate_error()),
            Self::Segments { ranges } => FeatureLocation::Segments(
                ranges
                    .into_iter()
                    .map(|range| range.into_range(length))
                    .collect::<io::Result<_>>()?,
            ),
            Self::Unmapped { notation } => FeatureLocation::Unmapped(notation.into_owned()),
        })
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Range {
    start: usize,
    end: usize,
}

impl From<ResidueRange> for Range {
    fn from(value: ResidueRange) -> Self {
        Self {
            start: value.start().one_based(),
            end: value.end(),
        }
    }
}

impl Range {
    fn into_range(self, length: usize) -> io::Result<ResidueRange> {
        ResidueRange::from_one_based(self.start, self.end)
            .filter(|range| range.end() <= length)
            .ok_or_else(coordinate_error)
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Fragment<'a> {
    parent_name: Cow<'a, str>,
    parent_range: Range,
    original_accession: Option<Cow<'a, str>>,
    original_source: Option<Source<'a>>,
    omitted: Omitted,
}

impl<'a> Fragment<'a> {
    fn from_fragment(value: &'a FragmentProvenance) -> io::Result<Self> {
        let omitted = Omitted::from(value.omitted);
        omitted.validate()?;
        Ok(Self {
            parent_name: value.parent_name.as_str().into(),
            parent_range: Range::from(value.parent_range),
            original_accession: borrow_text(&value.original_accession),
            original_source: value.original_source.as_ref().map(Source::from),
            omitted,
        })
    }

    fn into_fragment(self) -> io::Result<FragmentProvenance> {
        self.omitted.validate()?;
        Ok(FragmentProvenance {
            parent_name: self.parent_name.into_owned(),
            parent_range: ResidueRange::from_one_based(
                self.parent_range.start,
                self.parent_range.end,
            )
            .ok_or_else(|| invalid("The fragment has invalid parent coordinates."))?,
            original_accession: own_text(self.original_accession),
            original_source: self.original_source.map(Source::into_source),
            omitted: self.omitted.into_omitted(),
        })
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Omitted {
    outside: usize,
    partial: usize,
    unmapped: usize,
    stale: usize,
}

impl From<OmittedFeatures> for Omitted {
    fn from(value: OmittedFeatures) -> Self {
        Self {
            outside: value.outside,
            partial: value.partial,
            unmapped: value.unmapped,
            stale: value.stale,
        }
    }
}

impl Omitted {
    fn validate(&self) -> io::Result<()> {
        self.outside
            .checked_add(self.partial)
            .and_then(|sum| sum.checked_add(self.unmapped))
            .and_then(|sum| sum.checked_add(self.stale))
            .map(|_| ())
            .ok_or_else(|| invalid("The fragment has an invalid omitted feature count."))
    }

    fn into_omitted(self) -> OmittedFeatures {
        OmittedFeatures {
            outside: self.outside,
            partial: self.partial,
            unmapped: self.unmapped,
            stale: self.stale,
        }
    }
}

struct BoundedInput<'a> {
    file: File,
    remaining: usize,
    cancel: &'a AtomicBool,
}

impl Read for BoundedInput<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if self.cancel.load(Ordering::Relaxed) {
            // Read adapters can retry Interrupted errors.
            return Err(io::Error::other("Protein import stopped."));
        }
        if buffer.is_empty() {
            return Ok(0);
        }
        if self.remaining == 0 {
            return if self.file.read(&mut buffer[..1])? == 0 {
                Ok(0)
            } else {
                Err(file_limit())
            };
        }
        let length = buffer.len().min(self.remaining);
        let count = self.file.read(&mut buffer[..length])?;
        self.remaining -= count;
        Ok(count)
    }
}

struct BoundedOutput<'a, W> {
    output: &'a mut W,
    remaining: usize,
}

impl<W: Write> Write for BoundedOutput<'_, W> {
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        if buffer.len() > self.remaining {
            return Err(file_limit());
        }
        let count = self.output.write(buffer)?;
        self.remaining -= count;
        Ok(count)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.output.flush()
    }
}

fn borrow_text(value: &Option<String>) -> Option<Cow<'_, str>> {
    value.as_deref().map(Cow::Borrowed)
}

fn own_text(value: Option<Cow<'_, str>>) -> Option<String> {
    value.map(Cow::into_owned)
}

fn check_counts(symbols: usize, features: usize) -> io::Result<()> {
    if symbols > SEQUENCE_LIMIT {
        return Err(invalid(
            "A working protein can contain up to 32 MiB of sequence symbols.",
        ));
    }
    if features > FEATURE_LIMIT {
        return Err(invalid(
            "A working protein can contain up to 100,000 features.",
        ));
    }
    Ok(())
}

fn file_limit() -> io::Error {
    invalid("A protein working file can be up to 96 MiB.")
}

fn coordinate_error() -> io::Error {
    invalid("A feature has an invalid position for the protein.")
}

fn check_cancel(cancel: &AtomicBool) -> io::Result<()> {
    if cancel.load(Ordering::Relaxed) {
        Err(io::Error::new(
            io::ErrorKind::Interrupted,
            "Protein import stopped.",
        ))
    } else {
        Ok(())
    }
}

fn json_error(error: serde_json::Error) -> io::Error {
    io::Error::new(
        error.io_error_kind().unwrap_or(io::ErrorKind::InvalidData),
        error,
    )
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[cfg(test)]
mod tests {
    use serde_json::Value;

    use super::*;

    fn record() -> ProteinRecord {
        let span = |start, end| ResidueRange::from_one_based(start, end).unwrap();
        let mut record = ProteinRecord::new(
            "Protein α ‘working’",
            ProteinSequence::new(*b"-Ac*D.??").unwrap(),
        );
        record.accession = Some("P00001".into());
        record.description = Some("Original record\nUpdated locally".into());
        let source = SourceReference {
            database: "Example".into(),
            accession: "E00001".into(),
            release: Some("12".into()),
            url: Some("https://example.com/record/E00001".into()),
        };
        record.source = Some(source.clone());
        record.fragment = Some(FragmentProvenance {
            parent_name: "Parent".into(),
            parent_range: span(13, 17),
            original_accession: Some("E00001".into()),
            original_source: Some(source.clone()),
            omitted: OmittedFeatures {
                outside: 2,
                partial: 3,
                unmapped: 1,
                stale: 4,
            },
        });
        record.features = [
            (FeatureKind::Domain, FeatureLocation::Span(span(1, 2))),
            (
                FeatureKind::Other("Domain".into()),
                FeatureLocation::Site(ResidueIndex::new(4)),
            ),
            (
                FeatureKind::DisulfideBond,
                FeatureLocation::Bond(ResidueIndex::new(3), ResidueIndex::new(1)),
            ),
            (
                FeatureKind::Disorder,
                FeatureLocation::Segments(vec![span(4, 5), span(1, 2)]),
            ),
            (
                FeatureKind::Other("Unknown".into()),
                FeatureLocation::Unmapped("join(<2,>6)".into()),
            ),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (kind, location))| {
            let mut feature = ProteinFeature::new(kind, format!("Feature {index}\tα"), location);
            feature.description = Some("Evidence details".into());
            feature.evidence = vec!["Public evidence".into(), "Working note".into()];
            feature.source = Some(source.clone());
            feature.stale = index % 2 == 0;
            feature
        })
        .collect();
        record
    }

    fn round_trip(record: &ProteinRecord) -> ProteinRecord {
        let mut file = tempfile::Builder::new()
            .suffix(".cgprotein")
            .tempfile()
            .unwrap();
        write_working_protein(record, file.as_file_mut()).unwrap();
        read_working_protein(file.path(), &AtomicBool::new(false)).unwrap()
    }

    fn invalid_file(mutate: impl FnOnce(&mut Value)) -> io::Error {
        let mut bytes = Vec::new();
        write_working_protein(&record(), &mut bytes).unwrap();
        let mut value: Value = serde_json::from_slice(&bytes).unwrap();
        mutate(&mut value);
        let mut file = tempfile::NamedTempFile::new().unwrap();
        serde_json::to_writer(file.as_file_mut(), &value).unwrap();
        read_working_protein(file.path(), &AtomicBool::new(false)).unwrap_err()
    }

    #[test]
    fn round_trips_full_records_and_fragments() {
        let mut input = record();
        assert_eq!(round_trip(&input), input);
        let mut fragment = input
            .extract(ResidueRange::from_one_based(1, 4).unwrap())
            .unwrap();
        fragment.description = None;
        assert_eq!(round_trip(&fragment), fragment);
        input.fragment = None;
        assert_eq!(round_trip(&input), input);
    }

    #[test]
    fn rejects_bad_geometry_in_typed_locations() {
        let features = ["range", "position", "first", "ranges"];
        for (index, key) in features.into_iter().enumerate() {
            let error = invalid_file(|file| {
                file["features"][index]["location"][key] = match key {
                    "range" => serde_json::json!({ "start": 2, "end": 1 }),
                    "ranges" => serde_json::json!([]),
                    "first" => serde_json::json!(6),
                    _ => serde_json::json!(0),
                };
            });
            assert!(error.to_string().contains("invalid position"));
        }
    }

    #[test]
    fn rejects_unknown_version_and_omission_overflow() {
        let version = invalid_file(|file| file["version"] = serde_json::json!(2));
        assert!(version.to_string().contains("version 2 is unsupported"));
        let omitted = invalid_file(|file| {
            file["fragment"]["omitted"]["outside"] = serde_json::json!(usize::MAX)
        });
        assert!(
            omitted
                .to_string()
                .contains("invalid omitted feature count")
        );
    }

    #[test]
    fn rejects_over_limit_and_cancelled_reads() {
        let file = tempfile::NamedTempFile::new().unwrap();
        file.as_file().set_len(FILE_LIMIT as u64 + 1).unwrap();
        let error = read_working_protein(file.path(), &AtomicBool::new(false)).unwrap_err();
        assert!(error.to_string().contains("96 MiB"));
        let error = read_working_protein(file.path(), &AtomicBool::new(true)).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Interrupted);
    }
}
