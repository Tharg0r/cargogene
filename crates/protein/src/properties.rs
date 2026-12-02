//! Sequence properties for an unmodified linear polypeptide.
//!
//! Mass uses average IUPAC amino acid masses. Values for a free peptide include
//! one water molecule. Charge uses the ExPASy Bjellqvist pKa model.
//! Hydropathy uses Kyte and Doolittle (1982). Extinction at 280 nm uses the
//! coefficients recommended by Pace et al. (1995).

const SYMBOLS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
const WATER_MASS: f64 = 18.0153;
const FREE_MASS: [f64; 20] = [
    89.0932, 121.1582, 133.1027, 147.1293, 165.1891, 75.0666, 155.1546, 131.1729, 146.1876,
    131.1729, 149.2113, 132.1179, 115.1305, 146.1445, 174.2010, 105.0926, 119.1192, 117.1463,
    204.2252, 181.1885,
];
const HYDROPATHY: [f64; 20] = [
    1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8, 1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7,
    4.2, -0.9, -1.3,
];

#[derive(Clone, Debug)]
pub struct ProteinStats {
    pub composition: [usize; 26],
    pub residues: usize,
    pub gaps: usize,
    pub stops: usize,
    pub unsupported: usize,
    pub average_mass_da: Option<f64>,
    pub theoretical_pi: Option<f64>,
    pub net_charge: Option<f64>,
    pub extinction_reduced: Option<usize>,
    pub extinction_paired: Option<usize>,
    pub absorbance_reduced: Option<f64>,
    pub absorbance_paired: Option<f64>,
}

impl ProteinStats {
    pub fn calculate(symbols: &[u8], ph: f64) -> Self {
        let mut result = Self {
            composition: [0; 26],
            residues: 0,
            gaps: 0,
            stops: 0,
            unsupported: 0,
            average_mass_da: None,
            theoretical_pi: None,
            net_charge: None,
            extinction_reduced: None,
            extinction_paired: None,
            absorbance_reduced: None,
            absorbance_paired: None,
        };
        let mut mass = WATER_MASS;
        let mut first = None;
        let mut last = b' ';
        for byte in symbols.iter().map(u8::to_ascii_uppercase) {
            match byte {
                b'-' | b'.' => result.gaps += 1,
                b'?' => {
                    result.residues += 1;
                    result.unsupported += 1;
                }
                b'*' => result.stops += 1,
                b'A'..=b'Z' => {
                    result.composition[usize::from(byte - b'A')] += 1;
                    result.residues += 1;
                    first.get_or_insert(byte);
                    last = byte;
                    match index(byte) {
                        Some(index) => mass += FREE_MASS[index] - WATER_MASS,
                        None => result.unsupported += 1,
                    }
                }
                _ => result.unsupported += 1,
            }
        }
        // A terminal stop is notation. An internal stop separates peptides.
        if let Some(first) = first
            && result.unsupported == 0
            && (result.stops == 0
                || (result.stops == 1
                    && symbols
                        .iter()
                        .rev()
                        .find(|symbol| !matches!(symbol, b'-' | b'.'))
                        == Some(&b'*')))
        {
            result.average_mass_da = Some(mass);
            let charge = |ph| net_charge(&result.composition, first, last, ph);
            result.theoretical_pi = Some(zero_crossing(charge));
            if ph.is_finite() && (0.0..=14.0).contains(&ph) {
                result.net_charge = Some(charge(ph));
            }
            let reduced =
                count(&result.composition, b'W') * 5_500 + count(&result.composition, b'Y') * 1_490;
            let paired = reduced + count(&result.composition, b'C') / 2 * 125;
            result.extinction_reduced = Some(reduced);
            result.extinction_paired = Some(paired);
            result.absorbance_reduced = Some(reduced as f64 / mass);
            result.absorbance_paired = Some(paired as f64 / mass);
        }
        result
    }
}

pub fn hydropathy(residue: u8) -> Option<f64> {
    index(residue).map(|index| HYDROPATHY[index])
}

/// Charge from side-chain ionization. The peptide termini are excluded.
pub fn side_chain_charge(residue: u8, ph: f64) -> Option<f64> {
    let residue = residue.to_ascii_uppercase();
    index(residue)?;
    let value = match residue {
        b'K' => positive(ph, 10.0),
        b'R' => positive(ph, 12.0),
        b'H' => positive(ph, 5.98),
        b'D' => -negative(ph, 4.05),
        b'E' => -negative(ph, 4.45),
        b'C' => -negative(ph, 9.0),
        b'Y' => -negative(ph, 10.0),
        _ => 0.0,
    };
    Some(value)
}

/// The calculated pI for the free amino acid in the same charge model.
pub fn residue_pi(residue: u8) -> Option<f64> {
    let residue = residue.to_ascii_uppercase();
    index(residue)?;
    Some(zero_crossing(|ph| {
        positive(ph, n_term(residue)) - negative(ph, c_term(residue))
            + side_chain_charge(residue, ph).unwrap_or_default()
    }))
}

pub fn three_letter(residue: u8) -> &'static str {
    match residue.to_ascii_uppercase() {
        b'A' => "Ala",
        b'B' => "Asx",
        b'C' => "Cys",
        b'D' => "Asp",
        b'E' => "Glu",
        b'F' => "Phe",
        b'G' => "Gly",
        b'H' => "His",
        b'I' => "Ile",
        b'J' => "Xle",
        b'K' => "Lys",
        b'L' => "Leu",
        b'M' => "Met",
        b'N' => "Asn",
        b'O' => "Pyl",
        b'P' => "Pro",
        b'Q' => "Gln",
        b'R' => "Arg",
        b'S' => "Ser",
        b'T' => "Thr",
        b'U' => "Sec",
        b'V' => "Val",
        b'W' => "Trp",
        b'Y' => "Tyr",
        b'Z' => "Glx",
        b'*' => " * ",
        b'-' => " - ",
        b'.' => " . ",
        b'?' => " ? ",
        _ => "Xaa",
    }
}

fn index(residue: u8) -> Option<usize> {
    SYMBOLS.binary_search(&residue.to_ascii_uppercase()).ok()
}

fn count(composition: &[usize; 26], residue: u8) -> usize {
    composition[usize::from(residue - b'A')]
}

fn n_term(first: u8) -> f64 {
    match first {
        b'A' => 7.59,
        b'E' => 7.7,
        b'M' => 7.0,
        b'P' => 8.36,
        b'S' => 6.93,
        b'T' => 6.82,
        b'V' => 7.44,
        _ => 7.5,
    }
}

fn c_term(last: u8) -> f64 {
    match last {
        b'D' => 4.55,
        b'E' => 4.75,
        _ => 3.55,
    }
}

fn positive(ph: f64, pka: f64) -> f64 {
    1.0 / (1.0 + 10_f64.powf(ph - pka))
}

fn negative(ph: f64, pka: f64) -> f64 {
    1.0 / (1.0 + 10_f64.powf(pka - ph))
}

fn net_charge(composition: &[usize; 26], first: u8, last: u8, ph: f64) -> f64 {
    let terminal_charge = positive(ph, n_term(first)) - negative(ph, c_term(last));
    b"KRHDECY".iter().fold(terminal_charge, |charge, &residue| {
        charge
            + count(composition, residue) as f64
                * side_chain_charge(residue, ph).unwrap_or_default()
    })
}

fn zero_crossing(charge: impl Fn(f64) -> f64) -> f64 {
    let mut lower = 0.0;
    let mut upper = 14.0;
    while upper - lower > 0.0001 {
        let middle = f64::midpoint(lower, upper);
        if charge(middle) > 0.0 {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    f64::midpoint(lower, upper)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_biopython_reference_values() {
        let sequence = b"MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGT\
            RDRSDQHIQLQLSAESVGEVYIKSTETGQYLAMDTSGLLYGSQTPSEEC\
            LFLERLEENHYNTYTSKKHAEKNWFVGLKKNGSCKRGPRTHYGQKAILF\
            LPLPV";
        // Reference values from the Biopython ProtParam documentation.
        let stats = ProteinStats::calculate(sequence, 7.0);
        assert!((stats.average_mass_da.unwrap() - 17_103.16).abs() < 0.01);
        assert!((stats.theoretical_pi.unwrap() - 7.72).abs() < 0.01);
        assert_eq!(stats.extinction_reduced, Some(17_420));
        assert_eq!(stats.extinction_paired, Some(17_545));
    }

    #[test]
    fn distinguishes_gaps_stops_and_unknown_residues() {
        assert!(
            ProteinStats::calculate(b"AC-C*", 7.0)
                .average_mass_da
                .is_some()
        );
        assert!(
            ProteinStats::calculate(b"AC*C", 7.0)
                .average_mass_da
                .is_none()
        );
        let stats = ProteinStats::calculate(b"Ac-CX?", 7.0);
        assert_eq!(stats.residues, 5);
        assert_eq!(stats.gaps, 1);
        assert_eq!(stats.unsupported, 2);
        assert_eq!(stats.average_mass_da, None);
    }
}
