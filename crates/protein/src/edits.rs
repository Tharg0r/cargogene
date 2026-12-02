use std::fmt;

use crate::{
    FeatureLocation, ProteinRecord, ProteinSequence, ResidueIndex, ResidueRange, SequenceError,
};

#[derive(Debug)]
pub enum ProteinEditError {
    OutOfRange,
    InvalidSymbol(SequenceError),
}

impl fmt::Display for ProteinEditError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutOfRange => out.write_str("The selection is outside the protein."),
            Self::InvalidSymbol(error) => error.fmt(out),
        }
    }
}

impl std::error::Error for ProteinEditError {}

impl ProteinRecord {
    pub fn replace_residues(
        &mut self,
        range: ResidueRange,
        replacement: &[u8],
    ) -> Result<(), ProteinEditError> {
        let span = self
            .sequence
            .symbol_range(range)
            .ok_or(ProteinEditError::OutOfRange)?;
        let replacement =
            ProteinSequence::new(replacement).map_err(ProteinEditError::InvalidSymbol)?;
        let mut symbols = self.sequence.symbols().to_vec();
        symbols.splice(span, replacement.symbols().iter().copied());
        let sequence = ProteinSequence::new(symbols).map_err(ProteinEditError::InvalidSymbol)?;
        if sequence == self.sequence {
            return Ok(());
        }
        let edit = Edit {
            range,
            replacement_len: replacement.len(),
        };
        for feature in &mut self.features {
            let remapped = edit.remap(&feature.location);
            feature.stale |= feature.source.is_some() || remapped.is_none();
            if let Some(location) = remapped {
                feature.location = location;
            } else {
                feature.location = FeatureLocation::Unmapped(feature.location.to_string());
            }
        }
        self.sequence = sequence;
        Ok(())
    }
}

struct Edit {
    range: ResidueRange,
    replacement_len: usize,
}

impl Edit {
    fn shift(&self, offset: usize) -> usize {
        offset - self.range.len() + self.replacement_len
    }

    fn residue(&self, position: ResidueIndex) -> Option<ResidueIndex> {
        if position < self.range.start() {
            Some(position)
        } else if position.offset() >= self.range.end() {
            Some(ResidueIndex::new(self.shift(position.offset())))
        } else {
            None
        }
    }

    fn span(&self, span: ResidueRange) -> Option<ResidueRange> {
        if span.end() <= self.range.start().offset() {
            Some(span)
        } else if span.start().offset() >= self.range.end() {
            ResidueRange::new(self.shift(span.start().offset()), self.shift(span.end()))
        } else {
            None
        }
    }

    fn remap(&self, location: &FeatureLocation) -> Option<FeatureLocation> {
        Some(match location {
            FeatureLocation::Span(span) => FeatureLocation::Span(self.span(*span)?),
            FeatureLocation::Site(site) => FeatureLocation::Site(self.residue(*site)?),
            FeatureLocation::Bond(a, b) => {
                FeatureLocation::Bond(self.residue(*a)?, self.residue(*b)?)
            }
            FeatureLocation::Segments(spans) => FeatureLocation::Segments(
                spans
                    .iter()
                    .map(|span| self.span(*span))
                    .collect::<Option<_>>()?,
            ),
            FeatureLocation::Unmapped(raw) => FeatureLocation::Unmapped(raw.clone()),
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::{FeatureKind, ProteinFeature};

    use super::*;

    #[test]
    fn keeps_untouched_features_and_marks_affected_locations() {
        let mut protein = ProteinRecord::new("Fixture", ProteinSequence::new(*b"A-CDEFG").unwrap());
        for pos in [1, 3, 5] {
            protein.features.push(ProteinFeature::new(
                FeatureKind::Motif,
                format!("Site {pos}"),
                FeatureLocation::Site(ResidueIndex::from_one_based(pos).unwrap()),
            ));
        }
        protein
            .replace_residues(ResidueRange::from_one_based(2, 3).unwrap(), b"H")
            .unwrap();
        assert_eq!(protein.sequence.symbols(), b"A-HEFG");
        assert_eq!(protein.features[0].location.to_string(), "1");
        assert!(protein.features[1].stale);
        assert!(protein.features[1].location.bounds().is_none());
        assert_eq!(protein.features[2].location.to_string(), "4");
    }
}
