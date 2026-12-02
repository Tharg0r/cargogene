use cargogene_protein::{
    peptide_segments,
    properties::{hydropathy, residue_pi, side_chain_charge},
};
use std::{
    io::{self, Write},
    sync::{
        OnceLock,
        atomic::{AtomicBool, Ordering},
    },
};

const BINS: usize = 800;
const MAX_WINDOW: usize = 101;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Property {
    Hydropathy,
    Charge,
    ResiduePi,
}

impl Property {
    pub fn label(self) -> &'static str {
        match self {
            Self::Hydropathy => "Hydropathy",
            Self::Charge => "Side-chain charge",
            Self::ResiduePi => "Residue pI",
        }
    }

    fn value(self, symbol: u8, ph: f64) -> Option<f64> {
        match self {
            Self::Hydropathy => hydropathy(symbol),
            Self::Charge => side_chain_charge(symbol, ph),
            Self::ResiduePi => {
                static VALUES: OnceLock<[Option<f64>; 26]> = OnceLock::new();
                symbol
                    .to_ascii_uppercase()
                    .checked_sub(b'A')
                    .and_then(|index| {
                        VALUES
                            .get_or_init(|| {
                                std::array::from_fn(|index| residue_pi(b'A' + index as u8))
                            })
                            .get(usize::from(index))
                            .copied()
                            .flatten()
                    })
            }
        }
    }
}

#[derive(Clone, Copy)]
pub struct ProfileParameters {
    pub property: Property,
    pub ph: f64,
    pub window: usize,
}

#[derive(Clone, Debug)]
pub struct Profile {
    pub first_position: usize,
    pub residue_count: usize,
    pub samples: Vec<ProfileSample>,
    pub lower: f64,
    pub upper: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct ProfileSample {
    pub first: usize,
    pub last: usize,
    pub low: f64,
    pub high: f64,
    pub average: f64,
    pub peptide_segment: Option<usize>,
    count: usize,
}

pub fn profile(
    symbols: &[u8],
    offset: usize,
    parameters: ProfileParameters,
    cancel: &AtomicBool,
) -> io::Result<Profile> {
    let residue_count = symbols
        .iter()
        .copied()
        .filter(|&symbol| is_residue(symbol))
        .count();
    let bin_width = residue_count.div_ceil(BINS).max(1);
    let mut samples = Vec::<ProfileSample>::new();
    let mut lower = f64::INFINITY;
    let mut upper = f64::NEG_INFINITY;
    let mut bin = None;
    values(symbols, parameters, cancel, |residue, segment, value| {
        let Some(value) = value else {
            return Ok(());
        };
        lower = lower.min(value);
        upper = upper.max(value);
        let position = offset + residue + 1;
        if bin == Some(residue / bin_width) {
            if let Some(sample) = samples.last_mut() {
                sample.last = position;
                sample.low = sample.low.min(value);
                sample.high = sample.high.max(value);
                if sample.peptide_segment != Some(segment) {
                    sample.peptide_segment = None;
                }
                sample.count += 1;
                sample.average += (value - sample.average) / sample.count as f64;
            }
        } else {
            bin = Some(residue / bin_width);
            samples.push(ProfileSample {
                first: position,
                last: position,
                low: value,
                high: value,
                average: value,
                peptide_segment: Some(segment),
                count: 1,
            });
        }
        Ok(())
    })?;
    if lower == upper {
        lower -= 0.1;
        upper += 0.1;
    }
    Ok(Profile {
        first_position: offset + 1,
        residue_count,
        samples,
        lower,
        upper,
    })
}

pub fn write_profile_csv(
    symbols: &[u8],
    offset: usize,
    parameters: ProfileParameters,
    cancel: &AtomicBool,
    output: &mut impl Write,
) -> io::Result<()> {
    writeln!(output, "residue,peptide_segment,property,window,pH,value")?;
    values(symbols, parameters, cancel, |residue, segment, value| {
        let position = offset + residue + 1;
        let name = parameters.property.label();
        let window = parameters.window;
        let ph = parameters.ph;
        if let Some(value) = value {
            writeln!(
                output,
                "{position},{segment},{name},{window},{ph},{value:.8}"
            )
        } else {
            writeln!(output, "{position},{segment},{name},{window},{ph},")
        }
    })
}

fn values(
    symbols: &[u8],
    parameters: ProfileParameters,
    cancel: &AtomicBool,
    mut emit: impl FnMut(usize, usize, Option<f64>) -> io::Result<()>,
) -> io::Result<()> {
    if !(1..=MAX_WINDOW).contains(&parameters.window)
        || parameters.window.is_multiple_of(2)
        || !(0.0..=14.0).contains(&parameters.ph)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Select an odd window and a valid pH.",
        ));
    }
    let mut offset = 0;
    let mut pending = std::collections::VecDeque::with_capacity(parameters.window);
    for (segment, part) in peptide_segments(symbols).enumerate() {
        let count =
            values_in_segment(part, parameters, cancel, &mut pending, |position, value| {
                emit(offset + position, segment + 1, value)
            })?;
        offset += count;
    }
    Ok(())
}

fn values_in_segment(
    symbols: &[u8],
    parameters: ProfileParameters,
    cancel: &AtomicBool,
    pending: &mut std::collections::VecDeque<Option<f64>>,
    mut emit: impl FnMut(usize, Option<f64>) -> io::Result<()>,
) -> io::Result<usize> {
    pending.clear();
    let mut residues = symbols.iter().copied().filter(|&symbol| is_residue(symbol));
    let radius = parameters.window / 2;
    let mut sum = 0.0;
    let mut missing = 0usize;
    let mut position = 0usize;
    let mut ahead = radius;
    loop {
        if position.is_multiple_of(1024) && cancel.load(Ordering::Relaxed) {
            return Err(io::Error::new(
                io::ErrorKind::Interrupted,
                "The calculation was canceled.",
            ));
        }
        while pending.len() <= ahead
            && let Some(symbol) = residues.next()
        {
            let value = parameters.property.value(symbol, parameters.ph);
            if let Some(value) = value {
                sum += value
            } else {
                missing += 1
            }
            pending.push_back(value);
        }
        let behind = position.min(radius);
        if pending.len() <= behind {
            break;
        }
        emit(position, (missing == 0).then(|| sum / pending.len() as f64))?;
        if position >= radius {
            match pending.pop_front() {
                Some(Some(value)) => sum -= value,
                Some(None) => missing -= 1,
                None => break,
            }
        } else {
            ahead += 1;
        }
        position += 1;
    }
    Ok(position)
}

fn is_residue(symbol: u8) -> bool {
    !matches!(symbol, b'-' | b'.' | b'*')
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hydropathy_windows_clip_edges_and_keep_ambiguity_missing() {
        let mut observed = Vec::new();
        values(
            b"AC-G?VAV",
            ProfileParameters {
                property: Property::Hydropathy,
                ph: 7.0,
                window: 3,
            },
            &AtomicBool::new(false),
            |_, _, value| {
                observed.push(value);
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(observed.len(), 7);
        assert!((observed[0].unwrap() - 2.15).abs() < 1e-10);
        assert!((observed[1].unwrap() - 1.3).abs() < 1e-10);
        assert_eq!(&observed[2..5], &[None, None, None]);
        assert!((observed[5].unwrap() - 3.4).abs() < 1e-10);
        assert!((observed[6].unwrap() - 3.0).abs() < 1e-10);
    }

    #[test]
    fn windows_do_not_cross_internal_stops() {
        let profile = profile(
            b"DDD*VVV",
            0,
            ProfileParameters {
                property: Property::Hydropathy,
                ph: 7.0,
                window: 3,
            },
            &AtomicBool::new(false),
        )
        .unwrap();
        let boundary = &profile.samples[2..4];
        assert_eq!(boundary[0].peptide_segment, Some(1));
        assert_eq!(boundary[1].peptide_segment, Some(2));
        assert!((boundary[0].average + 3.5).abs() < 1e-10);
        assert!((boundary[1].average - 4.2).abs() < 1e-10);
    }
}
