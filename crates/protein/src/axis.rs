use std::{num::NonZeroUsize, ops::Range};

use crate::{ResidueIndex, ResidueRange};

/// Maps residue cells to fractional positions along the entire sequence.
#[derive(Clone, Copy, Debug)]
pub struct ResidueAxis(NonZeroUsize);

impl ResidueAxis {
    pub fn new(residues: usize) -> Option<Self> {
        NonZeroUsize::new(residues).map(Self)
    }

    pub fn residue_count(self) -> usize {
        self.0.get()
    }

    pub fn edge(self, offset: usize) -> f64 {
        offset as f64 / self.residue_count() as f64
    }

    pub fn center(self, residue: ResidueIndex) -> f64 {
        (residue.offset() as f64 + 0.5) / self.residue_count() as f64
    }

    pub fn span(self, range: ResidueRange) -> Range<f64> {
        self.edge(range.start().offset())..self.edge(range.end())
    }

    pub(crate) fn bin_index(self, offset: usize, bins: usize) -> usize {
        (offset as u128 * bins as u128 / self.residue_count() as u128) as usize
    }

    /// Return the cells whose start offsets map to this density bin.
    pub fn bin_cells(self, index: usize, bins: usize) -> Option<ResidueRange> {
        if index >= bins {
            return None;
        }
        let edge = |index: usize| {
            (index as u128 * self.residue_count() as u128).div_ceil(bins as u128) as usize
        };
        ResidueRange::new(edge(index), edge(index + 1))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn center_span_and_density_use_the_same_residue_cells() {
        assert!(ResidueAxis::new(0).is_none());
        let single = ResidueAxis::new(1).unwrap();
        let only = single.bin_cells(0, 96).unwrap();
        assert_eq!(single.span(only), 0.0..1.0);
        assert_eq!(single.center(only.start()), 0.5);
        assert!(single.bin_cells(1, 96).is_none());

        for length in [2, 3, 73, 96, 97, 200] {
            let axis = ResidueAxis::new(length).unwrap();
            for offset in 0..length {
                let bin = axis.bin_index(offset, 96);
                let covered = axis.bin_cells(bin, 96).unwrap();
                let residue = ResidueIndex::new(offset);
                assert!(covered.contains(residue));
                assert!(axis.span(covered).contains(&axis.center(residue)));
            }
        }
    }
}
