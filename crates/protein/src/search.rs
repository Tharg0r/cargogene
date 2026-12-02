use regex::bytes::{Regex, RegexBuilder};

use crate::{ProteinSequence, ResidueRange};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SearchMode {
    #[default]
    Exact,
    Pattern,
}

pub struct ProteinSearch(Regex);

impl ProteinSearch {
    pub fn new(query: &str, mode: SearchMode) -> Result<Self, regex::Error> {
        let expression = match mode {
            SearchMode::Exact => regex::escape(query),
            SearchMode::Pattern => query.to_owned(),
        };
        RegexBuilder::new(&expression)
            .unicode(false)
            .case_insensitive(true)
            .size_limit(1024 * 1024)
            .build()
            .map(Self)
    }

    /// Find nonoverlapping matches against the source symbols.
    pub fn find<'a>(
        &'a self,
        sequence: &'a ProteinSequence,
    ) -> impl Iterator<Item = ResidueRange> + 'a {
        self.0
            .find_iter(sequence.symbols())
            .filter_map(|hit| sequence.residues_in_symbols(hit.range()))
    }
}

#[cfg(test)]
mod tests {
    use crate::{ProteinSearch, ProteinSequence, ResidueRange, SearchMode};

    #[test]
    fn exact_search_preserves_gap_width() {
        let sequence = ProteinSequence::new(*b"A-Xxc.A").unwrap();
        let search = ProteinSearch::new("C.A", SearchMode::Exact).unwrap();
        let hits: Vec<_> = search.find(&sequence).collect();
        assert_eq!(hits, [ResidueRange::new(3, 5).unwrap()]);
    }

    #[test]
    fn pattern_search_supports_alternatives() {
        let sequence = ProteinSequence::new(*b"A-Xxc.A").unwrap();
        let search = ProteinSearch::new("[BC]\\.A", SearchMode::Pattern).unwrap();
        assert_eq!(search.find(&sequence).count(), 1);
    }
}
