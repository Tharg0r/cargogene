//! Map residues only when their positions are clear in both sequences.

use crate::{Chain, Scene};
use memchr::memmem::Finder;
use std::ops::Range;

pub struct ResidueMap {
    chains: Vec<Vec<Option<usize>>>,
    coverage_by_chain: Vec<usize>,
    coverage: usize,
}

impl ResidueMap {
    pub fn new(scene: &Scene, reference: &[u8], verified_range: Option<Range<usize>>) -> Self {
        let reference: Vec<_> = reference.iter().map(u8::to_ascii_uppercase).collect();
        let range = verified_range.unwrap_or(0..reference.len());
        let chains: Vec<_> = scene
            .chains
            .iter()
            .map(|chain| {
                reference.get(range.clone()).map_or_else(
                    || vec![None; chain.residues.len()],
                    |segment| map_chain(chain, segment, range.start),
                )
            })
            .collect();
        let coverage_by_chain = chains
            .iter()
            .map(|chain| unique_count(chain.iter().copied().flatten()))
            .collect();
        let coverage = unique_count(chains.iter().flatten().copied().flatten());
        Self {
            chains,
            coverage_by_chain,
            coverage,
        }
    }

    pub fn sequence_offset(&self, chain: usize, residue: usize) -> Option<usize> {
        self.chains.get(chain)?.get(residue).copied().flatten()
    }

    pub fn coverage(&self, chain: Option<usize>) -> usize {
        chain.map_or(self.coverage, |index| {
            self.coverage_by_chain
                .get(index)
                .copied()
                .unwrap_or_default()
        })
    }
}

fn unique_count(offsets: impl Iterator<Item = usize>) -> usize {
    let mut offsets: Vec<_> = offsets.collect();
    offsets.sort_unstable();
    offsets.dedup();
    offsets.len()
}

fn map_chain(chain: &Chain, reference: &[u8], reference_offset: usize) -> Vec<Option<usize>> {
    let mut mapped = vec![None; chain.residues.len()];
    let observed: Vec<_> = chain
        .residues
        .iter()
        .enumerate()
        .filter_map(|(index, residue)| Some((index, residue.amino_acid?)))
        .collect();
    if chain.sequence.is_empty() || observed.is_empty() {
        return mapped;
    }
    let sequence: Vec<_> = chain.sequence.iter().map(u8::to_ascii_uppercase).collect();
    if chain.declared_sequence {
        let Some(start) = unique_occurrence(reference, &sequence) else {
            return mapped;
        };
        let shift = reference_offset + start;
        if chain
            .residues
            .iter()
            .any(|residue| residue.sequence_offset.is_some())
        {
            for &(index, amino) in &observed {
                mapped[index] = chain.residues[index]
                    .sequence_offset
                    .filter(|&offset| sequence.get(offset) == Some(&amino))
                    .filter(|_| known(amino))
                    .map(|offset| shift + offset);
            }
        } else {
            map_observed(&mut mapped, &observed, &sequence, shift);
        }
    } else {
        map_observed(&mut mapped, &observed, reference, reference_offset);
    }
    mapped
}

fn known(value: u8) -> bool {
    b"ACDEFGHIKLMNOPQRSTUVWY".contains(&value)
}

fn unique_occurrence(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    let finder = Finder::new(needle);
    let first = finder.find(haystack)?;
    let next = haystack.get(first + 1..)?;
    finder.find(next).is_none().then_some(first)
}

fn map_observed(
    mapped: &mut [Option<usize>],
    observed: &[(usize, u8)],
    reference: &[u8],
    shift: usize,
) {
    // The earliest and latest possible matches give the bounds of each position.
    let mut reference_positions = reference.iter().enumerate();
    let first = observed
        .iter()
        .map(|&(_, amino)| {
            reference_positions
                .find(|&(_, &candidate)| candidate == amino)
                .map(|(index, _)| index)
        })
        .collect::<Option<Vec<_>>>();
    let Some(first) = first else {
        return;
    };
    let mut reference_positions = reference.iter().enumerate().rev();
    for (&(index, amino), first) in observed.iter().rev().zip(first.into_iter().rev()) {
        let latest = reference_positions
            .find(|&(_, &candidate)| candidate == amino)
            .map(|(index, _)| index);
        mapped[index] = (latest == Some(first) && known(amino)).then_some(shift + first);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ignores_ambiguous_occurrence_and_accepts_unique_fragment() {
        assert_eq!(unique_occurrence(b"AAAA", b"AAA"), None);
        assert_eq!(unique_occurrence(b"VAMPNV", b"AMPN"), Some(1));
    }

    #[test]
    fn maps_only_unambiguous_atoms_around_missing_residues() {
        let mut mapped = [None; 3];
        map_observed(
            &mut mapped,
            &[(0, b'A'), (1, b'G'), (2, b'S')],
            b"AVGGCS",
            10,
        );
        assert_eq!(mapped, [Some(10), None, Some(15)]);
        let mut mapped = [None; 3];
        map_observed(
            &mut mapped,
            &[(0, b'A'), (1, b'G'), (2, b'S')],
            b"AVGGCQ",
            10,
        );
        assert_eq!(mapped, [None; 3]);
    }
}
