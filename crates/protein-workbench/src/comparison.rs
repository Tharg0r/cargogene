use bio::{
    alignment::{AlignmentOperation, pairwise::Aligner},
    scores::blosum62,
};
use cargogene_protein::{
    FeatureLocation, ProteinFeature, ProteinSequence, ResidueIndex, ResidueRange,
};
use command_group::{CommandGroup, GroupChild};
use std::{
    io::{self, Write},
    process::{Command, Stdio},
    sync::atomic::{AtomicBool, Ordering},
    thread,
    time::{Duration, Instant},
};

const GAP_OPEN: i32 = -11;
const GAP_EXTEND: i32 = -1;
const MAX_PAIRWISE_CELLS: usize = 8_000_000;
const MAX_MSA_SYMBOLS: usize = 200_000;
const MAX_MSA_OUTPUT: u64 = 8 * 1024 * 1024;
const STANDARD_RESIDUES: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ComparisonMethod {
    Global,
    Local,
    Multiple,
}

impl ComparisonMethod {
    pub fn label(self) -> &'static str {
        match self {
            Self::Global => "Global alignment",
            Self::Local => "Local alignment",
            Self::Multiple => "Multiple alignment",
        }
    }
}

pub struct AlignedRow {
    pub name: String,
    pub symbols: Vec<u8>,
    pub offsets: Vec<Option<ResidueIndex>>,
}

pub struct Comparison {
    pub method: ComparisonMethod,
    pub engine: String,
    pub rows: Vec<AlignedRow>,
    pub consensus: Vec<u8>,
    pub conservation: Vec<f32>,
    pub identity: Option<f64>,
    pub similarity: Option<f64>,
    pub score: Option<i32>,
}

pub fn compare(
    method: ComparisonMethod,
    records: &[(String, ProteinSequence)],
    cancel: &AtomicBool,
) -> io::Result<Comparison> {
    check_cancel(cancel)?;
    if method == ComparisonMethod::Multiple {
        multiple(records, cancel)
    } else {
        pairwise(method, records, cancel)
    }
}

fn pairwise(
    method: ComparisonMethod,
    records: &[(String, ProteinSequence)],
    cancel: &AtomicBool,
) -> io::Result<Comparison> {
    let [(left_name, left), (right_name, right)] = records else {
        return Err(invalid("Select two sequences for a pairwise alignment."));
    };
    if left.is_empty()
        || right.is_empty()
        || left
            .len()
            .saturating_add(1)
            .saturating_mul(right.len().saturating_add(1))
            > MAX_PAIRWISE_CELLS
    {
        return Err(invalid("The alignment exceeds the pairwise size limit."));
    }
    let left = ungapped(left);
    let right = ungapped(right);
    let mut aligner =
        Aligner::with_capacity(left.len(), right.len(), GAP_OPEN, GAP_EXTEND, substitution);
    let alignment = match method {
        ComparisonMethod::Global => aligner.global(&left, &right),
        ComparisonMethod::Local => aligner.local(&left, &right),
        ComparisonMethod::Multiple => unreachable!(),
    };
    check_cancel(cancel)?;
    let mut left_row = RowBuilder::new(left_name, alignment.xstart);
    let mut right_row = RowBuilder::new(right_name, alignment.ystart);
    let mut paired = 0usize;
    let mut identical = 0usize;
    let mut similar = 0usize;
    for operation in alignment.operations {
        match operation {
            AlignmentOperation::Match | AlignmentOperation::Subst => {
                let a = left[left_row.position];
                let b = right[right_row.position];
                left_row.push(a);
                right_row.push(b);
                if STANDARD_RESIDUES.contains(&a) && STANDARD_RESIDUES.contains(&b) {
                    paired += 1;
                    identical += usize::from(a == b);
                    similar += usize::from(substitution(a, b) > 0);
                }
            }
            AlignmentOperation::Ins => {
                left_row.push(left[left_row.position]);
                right_row.push(b'-');
            }
            AlignmentOperation::Del => {
                left_row.push(b'-');
                right_row.push(right[right_row.position]);
            }
            AlignmentOperation::Xclip(_) | AlignmentOperation::Yclip(_) => {
                return Err(invalid(
                    "The alignment engine returned an unexpected operation.",
                ));
            }
        }
    }
    let rows = vec![left_row.row, right_row.row];
    let (consensus, conservation) = summarize(&rows);
    Ok(Comparison {
        method,
        engine: "Rust-Bio 4.2.2 · BLOSUM62 · Gap −11, extend −1".into(),
        rows,
        consensus,
        conservation,
        identity: (paired > 0).then(|| identical as f64 / paired as f64),
        similarity: (paired > 0).then(|| similar as f64 / paired as f64),
        score: Some(alignment.score),
    })
}

fn multiple(records: &[(String, ProteinSequence)], cancel: &AtomicBool) -> io::Result<Comparison> {
    let count = records
        .iter()
        .map(|(_, sequence)| sequence.len())
        .sum::<usize>();
    if !(3..=128).contains(&records.len())
        || count > MAX_MSA_SYMBOLS
        || records.iter().any(|(_, sequence)| sequence.is_empty())
    {
        return Err(invalid(
            "Select 3 to 128 sequences with at most 200,000 residues in total.",
        ));
    }
    let directory = tempfile::tempdir()?;
    let input = directory.path().join("input.faa");
    let output = directory.path().join("alignment.faa");
    let mut file = std::fs::File::create(&input)?;
    for (index, (_, sequence)) in records.iter().enumerate() {
        let sequence = ungapped(sequence);
        writeln!(file, ">cg{index}")?;
        for line in sequence.chunks(60) {
            for byte in line {
                file.write_all(&[engine_symbol(*byte)])?;
            }
            file.write_all(b"\n")?;
        }
    }
    drop(file);
    let executable = std::env::var_os("CARGOGENE_MAFFT").unwrap_or_else(|| "mafft".into());
    let command = |arguments: &[&str], stdout: Stdio| {
        Command::new(&executable)
            .args(arguments)
            .current_dir(directory.path())
            .env("TMPDIR", directory.path())
            .stdin(Stdio::null())
            .stdout(stdout)
            .stderr(Stdio::null())
            .group_spawn()
            .map_err(|error| {
                if error.kind() == io::ErrorKind::NotFound {
                    io::Error::new(
                        error.kind(),
                        "Install MAFFT or set CARGOGENE_MAFFT to its path.",
                    )
                } else {
                    error
                }
            })
    };
    // MAFFT prints its version on standard error.
    let version = command_output_version(&executable, directory.path(), cancel)?;
    let child = command(
        &[
            "--auto",
            "--amino",
            "--thread",
            "1",
            "--inputorder",
            "input.faa",
        ],
        Stdio::from(std::fs::File::create(&output)?),
    )?;
    wait(child, &output, cancel)?;
    let document = cargogene_import::import(&output, cargogene_import::Limits::default(), cancel)?;
    let rows = crate::read_proteins(&document, crate::LoadMode::ExplicitFasta, cancel)?;
    if rows.len() != records.len() {
        return Err(invalid("MAFFT returned a different number of rows."));
    }
    let columns = rows[0].sequence.symbols().len();
    let mut aligned = Vec::with_capacity(rows.len());
    for (index, (alignment, (name, source))) in rows.into_iter().zip(records).enumerate() {
        let original = ungapped(source);
        let symbols = alignment.sequence.symbols();
        if alignment.name != format!("cg{index}") || symbols.len() != columns {
            return Err(invalid("MAFFT returned unexpected alignment rows."));
        }
        let mut row = RowBuilder::new(name, 0);
        for &observed in symbols {
            if matches!(observed, b'-' | b'.') {
                row.push(b'-');
            } else {
                let expected = *original
                    .get(row.position)
                    .ok_or_else(|| invalid("MAFFT added a residue."))?;
                if observed.to_ascii_uppercase() != engine_symbol(expected) {
                    return Err(invalid("MAFFT changed the sequence."));
                }
                row.push(expected);
            }
        }
        if row.position != original.len() {
            return Err(invalid("MAFFT removed a residue."));
        }
        aligned.push(row.row);
    }
    let (consensus, conservation) = summarize(&aligned);
    Ok(Comparison {
        method: ComparisonMethod::Multiple,
        engine: format!("MAFFT {version} · --auto"),
        rows: aligned,
        consensus,
        conservation,
        identity: None,
        similarity: None,
        score: None,
    })
}

fn command_output_version(
    executable: &std::ffi::OsStr,
    directory: &std::path::Path,
    cancel: &AtomicBool,
) -> io::Result<String> {
    let log = directory.join("version.txt");
    let child = Command::new(executable)
        .arg("--version")
        .current_dir(directory)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(std::fs::File::create(&log)?)
        .group_spawn()
        .map_err(|error| {
            if error.kind() == io::ErrorKind::NotFound {
                io::Error::new(
                    error.kind(),
                    "Install MAFFT or set CARGOGENE_MAFFT to its path.",
                )
            } else {
                error
            }
        })?;
    wait(child, &log, cancel)?;
    Ok(std::fs::read_to_string(log)?
        .split_whitespace()
        .next()
        .unwrap_or("")
        .to_owned())
}

fn wait(
    mut child: GroupChild,
    output: &std::path::Path,
    cancel: &AtomicBool,
) -> io::Result<()> {
    let start = Instant::now();
    let result = loop {
        if let Err(error) = check_cancel(cancel) {
            break Err(error);
        }
        if std::fs::metadata(output).is_ok_and(|metadata| metadata.len() > MAX_MSA_OUTPUT) {
            break Err(invalid("The MAFFT result exceeds the size limit."));
        }
        if start.elapsed() >= Duration::from_secs(60) {
            break Err(io::Error::new(
                io::ErrorKind::TimedOut,
                "MAFFT exceeded 60 seconds.",
            ));
        }
        match child.try_wait() {
            Ok(Some(status)) if status.success() => return Ok(()),
            Ok(Some(status)) => return Err(invalid(format!("MAFFT stopped with {status}."))),
            Ok(None) => thread::sleep(Duration::from_millis(25)),
            Err(error) => break Err(error),
        }
    };
    let _ = child.kill();
    let _ = child.wait();
    result
}

pub struct DotPlot {
    pub x_len: usize,
    pub y_len: usize,
    pub word_length: usize,
    pub bins: usize,
    pub counts: Vec<u32>,
}

pub fn dot_plot(
    x: &ProteinSequence,
    y: &ProteinSequence,
    cancel: &AtomicBool,
) -> io::Result<DotPlot> {
    const BINS: usize = 160;
    const MAX_CELLS: usize = 24_000_000;
    if x.len().saturating_mul(y.len()) > MAX_CELLS || x.is_empty() || y.is_empty() {
        return Err(invalid("Select shorter sequences for a dot plot."));
    }
    let x = ungapped(x);
    let y = ungapped(y);
    let word = 3.min(x.len()).min(y.len());
    let mut counts = vec![0u32; BINS * BINS];
    let starts_x = x.len() - word + 1;
    let starts_y = y.len() - word + 1;
    for (j, b) in y.windows(word).enumerate() {
        check_cancel(cancel)?;
        let row = j * BINS / starts_y;
        if b.iter().any(|symbol| !STANDARD_RESIDUES.contains(symbol)) {
            continue;
        }
        for (i, a) in x.windows(word).enumerate() {
            if a == b {
                counts[row * BINS + i * BINS / starts_x] += 1;
            }
        }
    }
    Ok(DotPlot {
        x_len: x.len(),
        y_len: y.len(),
        word_length: word,
        bins: BINS,
        counts,
    })
}

pub fn transfer_annotations(
    comparison: &Comparison,
    donor: &[ProteinFeature],
) -> Vec<ProteinFeature> {
    let [target, source] = comparison.rows.as_slice() else {
        return Vec::new();
    };
    let mut map = std::collections::BTreeMap::new();
    for column in 0..source.offsets.len() {
        if source.symbols[column] == target.symbols[column]
            && STANDARD_RESIDUES.contains(&source.symbols[column])
            && let (Some(a), Some(b)) = (source.offsets[column], target.offsets[column])
        {
            map.insert(a, b);
        }
    }
    let ranges = |range: ResidueRange| {
        let mut segments = Vec::new();
        let mut start = None;
        let mut last = 0usize;
        for position in range.offsets() {
            let mapped = map.get(&ResidueIndex::new(position))?.offset();
            if let Some(first) = start
                && mapped != last + 1
            {
                segments.push(ResidueRange::new(first, last + 1)?);
                start = None;
            }
            start.get_or_insert(mapped);
            last = mapped;
        }
        segments.push(ResidueRange::new(start?, last + 1)?);
        Some(segments)
    };
    donor
        .iter()
        .filter(|feature| !feature.stale)
        .filter_map(|feature| {
            let location = match &feature.location {
                FeatureLocation::Site(site) => FeatureLocation::Site(*map.get(site)?),
                FeatureLocation::Bond(first, second) => {
                    FeatureLocation::Bond(*map.get(first)?, *map.get(second)?)
                }
                FeatureLocation::Span(range) => {
                    let mut segments = ranges(*range)?;
                    if segments.len() == 1 {
                        FeatureLocation::Span(segments.remove(0))
                    } else {
                        FeatureLocation::Segments(segments)
                    }
                }
                FeatureLocation::Segments(spans) => {
                    let mut segments = Vec::new();
                    for &span in spans {
                        segments.extend(ranges(span)?);
                    }
                    FeatureLocation::Segments(segments)
                }
                FeatureLocation::Unmapped(_) => return None,
            };
            let mut feature = feature.clone();
            feature.location = location;
            feature.evidence.push(format!(
                "Transferred from {} · {}",
                source.name, comparison.engine
            ));
            Some(feature)
        })
        .collect()
}

pub fn column_logo(comparison: &Comparison, column: usize) -> Vec<(u8, f64)> {
    let mut counts = [0usize; 20];
    for symbol in comparison
        .rows
        .iter()
        .filter_map(|row| row.symbols.get(column))
    {
        if let Some(index) = STANDARD_RESIDUES
            .iter()
            .position(|residue| residue == symbol)
        {
            counts[index] += 1;
        }
    }
    let total = counts.iter().sum::<usize>() as f64;
    let mut frequencies = STANDARD_RESIDUES
        .iter()
        .copied()
        .zip(counts)
        .filter(|&(_, count)| count > 0)
        .map(|(symbol, count)| (symbol, count as f64 / total))
        .collect::<Vec<_>>();
    if total > 0.0 {
        let entropy = -frequencies
            .iter()
            .map(|(_, frequency)| frequency * frequency.log2())
            .sum::<f64>();
        let information = 20.0_f64.log2() - entropy;
        for (_, height) in &mut frequencies {
            *height *= information;
        }
    }
    frequencies.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    frequencies
}

fn summarize(rows: &[AlignedRow]) -> (Vec<u8>, Vec<f32>) {
    let columns = rows.first().map_or(0, |row| row.symbols.len());
    (0..columns)
        .map(|column| {
            let mut counts = [0usize; 26];
            for letter in rows.iter().map(|row| row.symbols[column]) {
                if letter.is_ascii_uppercase() {
                    counts[usize::from(letter - b'A')] += 1;
                }
            }
            let winner = counts.iter().copied().max().unwrap_or(0);
            let mut candidates = counts
                .iter()
                .enumerate()
                .filter(|&(_, &count)| count == winner);
            let first = candidates.next().map(|(index, _)| b'A' + index as u8);
            let consensus = if winner == 0 {
                b'-'
            } else if candidates.next().is_some() {
                b'X'
            } else {
                first.unwrap_or(b'X')
            };
            (consensus, winner as f32 / rows.len() as f32)
        })
        .unzip()
}

struct RowBuilder {
    position: usize,
    row: AlignedRow,
}

impl RowBuilder {
    fn new(name: &str, position: usize) -> Self {
        Self {
            position,
            row: AlignedRow {
                name: name.into(),
                symbols: Vec::new(),
                offsets: Vec::new(),
            },
        }
    }

    fn push(&mut self, symbol: u8) {
        self.row.symbols.push(symbol);
        self.row.offsets.push(if symbol == b'-' {
            None
        } else {
            let offset = ResidueIndex::new(self.position);
            self.position += 1;
            Some(offset)
        });
    }
}

fn ungapped(sequence: &ProteinSequence) -> Vec<u8> {
    sequence
        .symbols()
        .iter()
        .filter(|&&byte| !matches!(byte, b'-' | b'.' | b'*'))
        .map(u8::to_ascii_uppercase)
        .collect()
}

fn engine_symbol(symbol: u8) -> u8 {
    if STANDARD_RESIDUES.contains(&symbol) {
        symbol
    } else {
        b'X'
    }
}

fn substitution(a: u8, b: u8) -> i32 {
    blosum62(engine_symbol(a), engine_symbol(b))
}

fn check_cancel(cancel: &AtomicBool) -> io::Result<()> {
    if cancel.load(Ordering::Relaxed) {
        Err(io::Error::new(
            io::ErrorKind::Interrupted,
            "The comparison was canceled.",
        ))
    } else {
        Ok(())
    }
}

fn invalid(reason: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, reason.into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use cargogene_protein::FeatureKind;

    fn sequence(symbols: &[u8]) -> ProteinSequence {
        ProteinSequence::new(symbols).unwrap()
    }

    #[test]
    fn global_alignment_maps_inserted_and_original_residues() {
        let inputs = [
            ("target".into(), sequence(b"ACDMEFGHI")),
            ("donor".into(), sequence(b"ACDEFGHI")),
        ];
        let alignment =
            compare(ComparisonMethod::Global, &inputs, &AtomicBool::new(false)).unwrap();
        assert_eq!(&alignment.rows[0].symbols, b"ACDMEFGHI");
        assert_eq!(&alignment.rows[1].symbols, b"ACD-EFGHI");
        assert_eq!(alignment.rows[1].offsets[3], None);
        assert_eq!(alignment.rows[1].offsets[4], Some(ResidueIndex::new(3)));
        assert_eq!(alignment.identity, Some(1.0));

        let feature = ProteinFeature::new(
            FeatureKind::Domain,
            "Domain",
            FeatureLocation::Span(ResidueRange::new(2, 5).unwrap()),
        );
        let transferred = transfer_annotations(&alignment, &[feature]);
        assert_eq!(
            transferred[0].location,
            FeatureLocation::Segments(vec![
                ResidueRange::new(2, 3).unwrap(),
                ResidueRange::new(4, 6).unwrap(),
            ]),
        );
    }

    #[test]
    fn local_alignment_keeps_coordinates_in_original_sequence() {
        let inputs = [
            ("a".into(), sequence(b"DDDACFGVV")),
            ("b".into(), sequence(b"ACFG")),
        ];
        let result = compare(ComparisonMethod::Local, &inputs, &AtomicBool::new(false)).unwrap();
        assert_eq!(&result.consensus, b"ACFG");
        assert_eq!(result.rows[0].offsets[0], Some(ResidueIndex::new(3)));
        assert_eq!(result.rows[1].offsets[0], Some(ResidueIndex::new(0)));
    }

    #[test]
    fn dot_plot_matches_short_words_and_excludes_ambiguity() {
        let one = dot_plot(&sequence(b"AC"), &sequence(b"AC"), &AtomicBool::new(false)).unwrap();
        assert_eq!(one.word_length, 2);
        assert_eq!(one.counts.iter().sum::<u32>(), 1);
        let missing =
            dot_plot(&sequence(b"AX"), &sequence(b"AX"), &AtomicBool::new(false)).unwrap();
        assert_eq!(missing.counts.iter().sum::<u32>(), 0);
    }
}
