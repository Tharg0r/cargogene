use crate::{
    FeatureLocation, ProteinRecord, ProteinSequence, ResidueIndex, ResidueRange, SourceReference,
};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FragmentProvenance {
    pub parent_name: String,
    /// Coordinates in the immediate parent sequence.
    pub parent_range: ResidueRange,
    pub original_accession: Option<String>,
    pub original_source: Option<SourceReference>,
    pub omitted: OmittedFeatures,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct OmittedFeatures {
    pub outside: usize,
    pub partial: usize,
    pub unmapped: usize,
    pub stale: usize,
}

impl OmittedFeatures {
    pub fn total(self) -> usize {
        self.outside + self.partial + self.unmapped + self.stale
    }
}

impl ProteinRecord {
    /// Extract a residue range and copy the features fully contained within it.
    ///
    /// Keep all source symbols between the first and last residues.
    pub fn extract(&self, range: ResidueRange) -> Option<Self> {
        let sequence = ProteinSequence::new(self.sequence.slice(range)?).ok()?;
        let mut fragment = Self::new(format!("{} {range}", self.name), sequence);
        fragment.description = Some(format!("Residues {range} of {}.", self.name));

        let mut omitted = OmittedFeatures::default();
        for feature in &self.features {
            if feature.stale {
                omitted.stale += 1;
                continue;
            }
            match project_location(&feature.location, range) {
                Ok(location) => {
                    let mut feature = feature.clone();
                    feature.location = location;
                    fragment.features.push(feature);
                }
                Err(Omission::Outside) => omitted.outside += 1,
                Err(Omission::Partial) => omitted.partial += 1,
                Err(Omission::Unmapped) => omitted.unmapped += 1,
            }
        }

        let original = self.fragment.as_ref();
        fragment.fragment = Some(FragmentProvenance {
            parent_name: self.name.clone(),
            parent_range: range,
            original_accession: self
                .accession
                .clone()
                .or_else(|| original?.original_accession.clone()),
            original_source: self
                .source
                .clone()
                .or_else(|| original?.original_source.clone()),
            omitted,
        });
        Some(fragment)
    }
}

enum Omission {
    Outside,
    Partial,
    Unmapped,
}

fn project_location(
    location: &FeatureLocation,
    range: ResidueRange,
) -> Result<FeatureLocation, Omission> {
    let bounds = location.bounds().ok_or(Omission::Unmapped)?;
    if bounds.intersection(range) != Some(bounds) {
        return Err(if occupied_residues_intersect(location, range) {
            Omission::Partial
        } else {
            Omission::Outside
        });
    }

    let offset = range.start().offset();
    let shift_index = |index: ResidueIndex| ResidueIndex::new(index.offset() - offset);
    let shift_range = |range: ResidueRange| ResidueRange {
        start: shift_index(range.start()),
        end: range.end() - offset,
    };
    Ok(match location {
        FeatureLocation::Span(span) => FeatureLocation::Span(shift_range(*span)),
        FeatureLocation::Site(index) => FeatureLocation::Site(shift_index(*index)),
        FeatureLocation::Bond(a, b) => FeatureLocation::Bond(shift_index(*a), shift_index(*b)),
        FeatureLocation::Segments(spans) => {
            FeatureLocation::Segments(spans.iter().copied().map(shift_range).collect())
        }
        FeatureLocation::Unmapped(_) => return Err(Omission::Unmapped),
    })
}

fn occupied_residues_intersect(location: &FeatureLocation, range: ResidueRange) -> bool {
    match location {
        FeatureLocation::Span(span) => span.intersection(range).is_some(),
        FeatureLocation::Site(index) => range.contains(*index),
        FeatureLocation::Bond(a, b) => range.contains(*a) || range.contains(*b),
        FeatureLocation::Segments(spans) => {
            spans.iter().any(|span| span.intersection(range).is_some())
        }
        FeatureLocation::Unmapped(_) => false,
    }
}

#[cfg(test)]
mod tests {
    use crate::{FeatureKind, ProteinFeature};

    use super::*;

    fn span(start: usize, end: usize) -> ResidueRange {
        ResidueRange::from_one_based(start, end).unwrap()
    }

    fn site(position: usize) -> ResidueIndex {
        ResidueIndex::from_one_based(position).unwrap()
    }

    #[test]
    fn keeps_source_symbols_and_fully_contained_features() {
        let mut record = ProteinRecord::new(
            "Parent",
            ProteinSequence::new(*b"A-BC.*D-EF?GHIJK").unwrap(),
        );
        record.accession = Some("P00001".into());
        record.source = Some(SourceReference {
            database: "Example".into(),
            accession: "P00001".into(),
            release: Some("12".into()),
            url: None,
        });
        let mut add = |name, location| {
            let mut feature = ProteinFeature::new(FeatureKind::Motif, name, location);
            feature.source = record.source.clone();
            feature.evidence.push("Local fixture".into());
            record.features.push(feature);
        };

        add("site", FeatureLocation::Site(site(4)));
        add("span", FeatureLocation::Span(span(5, 6)));
        add("bond", FeatureLocation::Bond(site(3), site(8)));
        add(
            "compound",
            FeatureLocation::Segments(vec![span(3, 4), span(7, 8)]),
        );
        add("outside bond", FeatureLocation::Bond(site(1), site(10)));
        add(
            "outside segments",
            FeatureLocation::Segments(vec![span(1, 2), span(9, 10)]),
        );
        add("partial bond", FeatureLocation::Bond(site(1), site(4)));
        add("partial span", FeatureLocation::Span(span(2, 5)));
        add(
            "partial compound",
            FeatureLocation::Segments(vec![span(3, 4), span(8, 10)]),
        );
        add("unmapped", FeatureLocation::Unmapped("<2".into()));
        add("stale", FeatureLocation::Site(site(5)));
        record.features.last_mut().unwrap().stale = true;

        let selected = span(3, 8);
        let fragment = record.extract(selected).unwrap();
        assert_eq!(fragment.sequence.symbols(), b"C.*D-EF?G");
        assert_eq!(fragment.sequence.len(), 6);
        assert!(fragment.accession.is_none());
        assert!(fragment.source.is_none());

        let retained = fragment
            .features
            .iter()
            .map(|feature| feature.location.clone())
            .collect::<Vec<_>>();
        assert_eq!(
            retained,
            [
                FeatureLocation::Site(site(2)),
                FeatureLocation::Span(span(3, 4)),
                FeatureLocation::Bond(site(1), site(6)),
                FeatureLocation::Segments(vec![span(1, 2), span(5, 6)]),
            ]
        );
        assert_eq!(fragment.features[0].source, record.source);
        assert_eq!(fragment.features[0].evidence, ["Local fixture"]);
        let provenance = fragment.fragment.as_ref().unwrap();
        assert_eq!(provenance.parent_name, record.name);
        assert_eq!(provenance.parent_range, selected);
        assert_eq!(provenance.original_accession, record.accession);
        assert_eq!(provenance.original_source, record.source);
        assert_eq!(
            provenance.omitted,
            OmittedFeatures {
                outside: 2,
                partial: 3,
                unmapped: 1,
                stale: 1,
            }
        );

        let nested = fragment.extract(span(2, 4)).unwrap().fragment.unwrap();
        assert_eq!(nested.original_accession, record.accession);
        assert_eq!(nested.original_source, record.source);
        assert_eq!(nested.parent_name, fragment.name);
        assert_eq!(nested.parent_range, span(2, 4));
    }

    #[test]
    fn rejects_a_range_outside_the_parent() {
        let record = ProteinRecord::new("Parent", ProteinSequence::new(*b"A-CDE").unwrap());
        assert!(record.extract(span(3, 5)).is_none());
    }
}
