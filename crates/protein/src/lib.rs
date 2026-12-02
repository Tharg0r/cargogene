//! Protein sequences, residue coordinates, and annotations.

mod edits;
pub mod properties;
mod search;

pub use edits::ProteinEditError;
pub use search::{ProteinSearch, SearchMode};

use std::{fmt, ops::Range, sync::Arc};

/// An offset in the ungapped amino acid sequence.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Hash)]
pub struct ResidueIndex(usize);

impl ResidueIndex {
    pub fn new(offset: usize) -> Self {
        Self(offset)
    }

    pub fn offset(self) -> usize {
        self.0
    }

    pub fn from_one_based(position: usize) -> Option<Self> {
        position.checked_sub(1).map(Self)
    }

    pub fn one_based(self) -> usize {
        self.0.saturating_add(1)
    }
}

/// A nonempty range of offsets. The end is exclusive.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Hash)]
pub struct ResidueRange {
    start: ResidueIndex,
    end: usize,
}

impl ResidueRange {
    pub fn new(start: usize, end: usize) -> Option<Self> {
        (start < end).then_some(Self {
            start: ResidueIndex(start),
            end,
        })
    }

    pub fn from_one_based(start: usize, end_inclusive: usize) -> Option<Self> {
        Self::new(start.checked_sub(1)?, end_inclusive)
    }

    pub fn single(position: ResidueIndex) -> Option<Self> {
        Self::new(position.0, position.0.checked_add(1)?)
    }

    pub fn start(self) -> ResidueIndex {
        self.start
    }

    pub fn end(self) -> usize {
        self.end
    }

    pub fn offsets(self) -> Range<usize> {
        self.start.0..self.end
    }

    pub fn len(self) -> usize {
        self.end - self.start.0
    }

    pub fn is_empty(self) -> bool {
        false
    }

    pub fn contains(self, residue: ResidueIndex) -> bool {
        self.offsets().contains(&residue.0)
    }

    pub fn intersection(self, other: Self) -> Option<Self> {
        Self::new(self.start.0.max(other.start.0), self.end.min(other.end))
    }
}

impl fmt::Display for ResidueRange {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        let start = self.start.one_based();
        if self.len() == 1 {
            write!(out, "{start}")
        } else {
            write!(out, "{start}–{}", self.end)
        }
    }
}

/// The source symbols and an index for conversion from residue to symbol offsets.
///
/// A gap or a stop has a symbol offset but does not have a residue offset.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ProteinSequence {
    symbols: Arc<[u8]>,
    skipped: Arc<[usize]>,
}

impl ProteinSequence {
    pub fn new(symbols: impl Into<Vec<u8>>) -> Result<Self, SequenceError> {
        let symbols = symbols.into();
        let mut skipped = Vec::new();
        for (offset, &symbol) in symbols.iter().enumerate() {
            if matches!(symbol, b'-' | b'.' | b'*') {
                skipped.push(offset);
            } else if !symbol.is_ascii_alphabetic() && symbol != b'?' {
                return Err(SequenceError { offset, symbol });
            }
        }
        Ok(Self {
            symbols: symbols.into(),
            skipped: skipped.into(),
        })
    }

    pub fn symbols(&self) -> &[u8] {
        &self.symbols
    }

    /// The number of residues, with ambiguity symbols counted as residues.
    pub fn len(&self) -> usize {
        self.symbols.len() - self.skipped.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn residue_at_symbol(&self, offset: usize) -> Option<ResidueIndex> {
        if offset >= self.symbols.len() {
            return None;
        }
        self.skipped
            .binary_search(&offset)
            .err()
            .map(|before| ResidueIndex(offset - before))
    }

    pub fn symbol_offset(&self, residue: ResidueIndex) -> Option<usize> {
        if residue.0 >= self.len() {
            return None;
        }
        let mut lower = 0;
        let mut upper = self.skipped.len();
        while lower < upper {
            let middle = lower + (upper - lower) / 2;
            if self.skipped[middle] - middle <= residue.0 {
                lower = middle + 1;
            } else {
                upper = middle;
            }
        }
        Some(residue.0 + lower)
    }

    pub fn symbol_range(&self, range: ResidueRange) -> Option<Range<usize>> {
        let first = self.symbol_offset(range.start)?;
        let last = self.symbol_offset(ResidueIndex(range.end - 1))?;
        Some(first..last + 1)
    }

    pub fn slice(&self, range: ResidueRange) -> Option<&[u8]> {
        self.symbols.get(self.symbol_range(range)?)
    }

    /// Return the residues in a symbol range, which can include gaps or stops.
    pub fn residues_in_symbols(&self, range: Range<usize>) -> Option<ResidueRange> {
        if range.end > self.symbols.len() {
            return None;
        }
        let start = range.start - self.skipped.partition_point(|&offset| offset < range.start);
        let end = range.end - self.skipped.partition_point(|&offset| offset < range.end);
        ResidueRange::new(start, end)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct SequenceError {
    pub offset: usize,
    pub symbol: u8,
}

impl fmt::Display for SequenceError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            out,
            "Invalid protein symbol at position {}.",
            self.offset + 1
        )
    }
}

impl std::error::Error for SequenceError {}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SourceReference {
    pub database: String,
    pub accession: String,
    pub release: Option<String>,
    pub url: Option<String>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ProteinRecord {
    pub name: String,
    pub description: Option<String>,
    pub sequence: ProteinSequence,
    pub features: Vec<ProteinFeature>,
    pub accession: Option<String>,
    pub source: Option<SourceReference>,
}

impl ProteinRecord {
    pub fn new(name: impl Into<String>, sequence: ProteinSequence) -> Self {
        Self {
            name: name.into(),
            description: None,
            sequence,
            features: Vec::new(),
            accession: None,
            source: None,
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ProteinFeature {
    pub kind: FeatureKind,
    pub label: String,
    pub location: FeatureLocation,
    pub description: Option<String>,
    pub evidence: Vec<String>,
    pub source: Option<SourceReference>,
    pub stale: bool,
}

impl ProteinFeature {
    pub fn new(kind: FeatureKind, label: impl Into<String>, location: FeatureLocation) -> Self {
        Self {
            kind,
            label: label.into(),
            location,
            description: None,
            evidence: Vec::new(),
            source: None,
            stale: false,
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum FeatureLocation {
    Span(ResidueRange),
    Site(ResidueIndex),
    Bond(ResidueIndex, ResidueIndex),
    Segments(Vec<ResidueRange>),
    Unmapped(String),
}

impl FeatureLocation {
    pub fn bounds(&self) -> Option<ResidueRange> {
        match self {
            Self::Unmapped(_) => None,
            Self::Span(span) => Some(*span),
            Self::Site(site) => ResidueRange::single(*site),
            Self::Bond(a, b) => ResidueRange::new(a.0.min(b.0), a.0.max(b.0).checked_add(1)?),
            Self::Segments(spans) => {
                let start = spans.iter().map(|span| span.start.0).min()?;
                let end = spans.iter().map(|span| span.end).max()?;
                ResidueRange::new(start, end)
            }
        }
    }

    pub fn contains(&self, residue: ResidueIndex) -> bool {
        match self {
            Self::Unmapped(_) => false,
            Self::Span(span) => span.contains(residue),
            Self::Site(site) => *site == residue,
            Self::Bond(a, b) => *a == residue || *b == residue,
            Self::Segments(spans) => spans.iter().any(|span| span.contains(residue)),
        }
    }
}

impl fmt::Display for FeatureLocation {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unmapped(raw) => out.write_str(raw),
            Self::Span(span) => write!(out, "{span}"),
            Self::Site(residue) => write!(out, "{}", residue.one_based()),
            Self::Bond(a, b) => write!(out, "{} ↔ {}", a.one_based(), b.one_based()),
            Self::Segments(spans) => {
                for (index, span) in spans.iter().enumerate() {
                    if index > 0 {
                        out.write_str(", ")?;
                    }
                    write!(out, "{span}")?;
                }
                Ok(())
            }
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum FeatureKind {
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
    Other(String),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FeatureGroup {
    Domains,
    Sites,
    Processing,
    Regions,
    Variants,
    Exons,
}

impl FeatureGroup {
    pub const ALL: [Self; 6] = [
        Self::Domains,
        Self::Sites,
        Self::Processing,
        Self::Regions,
        Self::Variants,
        Self::Exons,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Domains => "Domains",
            Self::Sites => "Sites",
            Self::Processing => "Processing",
            Self::Regions => "Regions",
            Self::Variants => "Variants",
            Self::Exons => "Exons",
        }
    }
}

impl FeatureKind {
    pub fn group(&self) -> FeatureGroup {
        match self {
            Self::Domain | Self::Family | Self::Repeat => FeatureGroup::Domains,
            Self::Chain | Self::Cleavage => FeatureGroup::Processing,
            Self::Transmembrane
            | Self::Disorder
            | Self::LowComplexity
            | Self::SecondaryStructure => FeatureGroup::Regions,
            Self::Variant => FeatureGroup::Variants,
            Self::Exon => FeatureGroup::Exons,
            _ => FeatureGroup::Sites,
        }
    }

    pub fn name(&self) -> &str {
        match self {
            Self::Domain => "Domain",
            Self::Family => "Family",
            Self::Repeat => "Repeat",
            Self::Motif => "Motif",
            Self::ActiveSite => "Active site",
            Self::BindingSite => "Binding site",
            Self::MetalBinding => "Metal binding",
            Self::Modification => "Modification",
            Self::DisulfideBond => "Disulfide bond",
            Self::CrossLink => "Cross-link",
            Self::Cleavage => "Cleavage",
            Self::Chain => "Chain",
            Self::Transmembrane => "Transmembrane",
            Self::Disorder => "Disorder",
            Self::LowComplexity => "Low complexity",
            Self::SecondaryStructure => "Secondary structure",
            Self::Variant => "Variant",
            Self::Exon => "Exon",
            Self::Other(name) => name,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_source_symbols_and_maps_ungapped_residues() {
        let sequence = ProteinSequence::new(*b"-A.*cBX-*Z").unwrap();
        assert_eq!(sequence.symbols(), b"-A.*cBX-*Z");
        assert_eq!(sequence.len(), 5);
        let offsets: Vec<_> = (0..sequence.len())
            .map(|index| sequence.symbol_offset(ResidueIndex::new(index)).unwrap())
            .collect();
        assert_eq!(offsets, [1, 4, 5, 6, 9]);
        for (residue, offset) in offsets.into_iter().enumerate() {
            assert_eq!(
                sequence.residue_at_symbol(offset),
                Some(ResidueIndex::new(residue))
            );
        }
        assert_eq!(sequence.residue_at_symbol(3), None);
        let range = ResidueRange::from_one_based(1, 3).unwrap();
        assert_eq!(sequence.slice(range), Some(&b"A.*cB"[..]));
        assert_eq!(sequence.residues_in_symbols(0..6), Some(range));
        assert_eq!(sequence.residues_in_symbols(2..4), None);
    }
}
