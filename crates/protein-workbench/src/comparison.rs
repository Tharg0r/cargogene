use bio::{
    alignment::{AlignmentOperation, pairwise::Aligner},
    scores::blosum62,
};
use cargogene_protein::{
    FeatureLocation, ProteinFeature, ProteinSequence, ResidueIndex, ResidueRange, peptide_segments,
};
use command_group::{CommandGroup, GroupChild};
use std::{
    io::{self, Read, Write},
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
const MAX_VERSION_OUTPUT: u64 = 4 * 1024;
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
    if records
        .iter()
        .any(|(_, sequence)| sequence.has_internal_stop())
    {
        return Err(invalid(
            "Select individual peptides for alignment. The input contains an internal stop.",
        ));
    }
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
    let mafft = || {
        let mut command = Command::new(&executable);
        command
            .current_dir(directory.path())
            .env("TMPDIR", directory.path())
            .stdin(Stdio::null());
        command
    };
    let version_file = directory.path().join("version.txt");
    read_process(
        mafft().arg("--version"),
        Capture::Stderr,
        &version_file,
        MAX_VERSION_OUTPUT,
        cancel,
    )?;
    let version_contents = std::fs::read_to_string(version_file)?;
    let version = version_contents
        .split_whitespace()
        .next()
        .ok_or_else(|| invalid("MAFFT did not report a version."))?;
    read_process(
        mafft().args([
            "--auto",
            "--amino",
            "--thread",
            "1",
            "--inputorder",
            "input.faa",
        ]),
        Capture::Stdout,
        &output,
        MAX_MSA_OUTPUT,
        cancel,
    )?;
    let limits = cargogene_import::Limits {
        source_bytes: MAX_MSA_OUTPUT,
        ..Default::default()
    };
    let document = cargogene_import::import(&output, limits, cancel)?;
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

enum Capture {
    Stdout,
    Stderr,
}

fn read_process(
    command: &mut Command,
    capture: Capture,
    path: &std::path::Path,
    limit: u64,
    cancel: &AtomicBool,
) -> io::Result<()> {
    check_cancel(cancel)?;
    let output = std::fs::File::create(path)?;
    match capture {
        Capture::Stdout => command.stdout(Stdio::piped()).stderr(Stdio::null()),
        Capture::Stderr => command.stdout(Stdio::null()).stderr(Stdio::piped()),
    };
    let mut child = command.group_spawn().map_err(|error| {
        if error.kind() == io::ErrorKind::NotFound {
            io::Error::new(
                error.kind(),
                "Install MAFFT or set CARGOGENE_MAFFT to its path.",
            )
        } else {
            error
        }
    })?;
    let reader: Box<dyn Read + Send> = match capture {
        Capture::Stdout => Box::new(child.inner().stdout.take().expect("piped output")),
        Capture::Stderr => Box::new(child.inner().stderr.take().expect("piped output")),
    };
    let task = thread::Builder::new()
        .name("mafft-output".into())
        .spawn(move || copy_bounded(reader, output, limit));
    let task = match task {
        Ok(task) => task,
        Err(error) => {
            end_process(&mut child);
            return Err(error);
        }
    };
    let mut task = Some(task);
    let start = Instant::now();
    let result = loop {
        if let Err(error) = check_cancel(cancel) {
            break Err(error);
        }
        if task.as_ref().is_some_and(|task| task.is_finished()) {
            match task.take().expect("finished output reader").join() {
                Ok(Ok(())) => {}
                Ok(Err(error)) => break Err(error),
                Err(_) => break Err(io::Error::other("The MAFFT output reader stopped.")),
            }
        }
        if start.elapsed() >= Duration::from_secs(60) {
            break Err(io::Error::new(
                io::ErrorKind::TimedOut,
                "MAFFT exceeded 60 seconds.",
            ));
        }
        match child.try_wait() {
            Ok(Some(status)) if status.success() && task.is_none() => return Ok(()),
            Ok(Some(status)) if !status.success() => {
                break Err(invalid(format!("MAFFT stopped with {status}.")));
            }
            Ok(_) => thread::sleep(Duration::from_millis(15)),
            Err(error) => break Err(error),
        }
    };
    end_process(&mut child);
    result
}

fn copy_bounded(mut reader: impl Read, mut output: impl Write, limit: u64) -> io::Result<()> {
    io::copy(&mut (&mut reader).take(limit), &mut output)?;
    if reader.read(&mut [0])? > 0 {
        return Err(invalid("The MAFFT result exceeds the size limit."));
    }
    Ok(())
}

fn end_process(child: &mut GroupChild) {
    let _ = child.kill();
    let _ = child.wait();
}

pub struct DotPlot {
    pub x_len: usize,
    pub y_len: usize,
    pub word_length: usize,
    pub bins: usize,
    pub counts: Vec<u32>,
}

impl DotPlot {
    pub fn query_at(&self, column: usize, row: usize) -> Option<ResidueRange> {
        if column >= self.bins
            || row >= self.bins
            || self.counts.get(row * self.bins + column)? == &0
        {
            return None;
        }
        let starts = self.x_len - self.word_length + 1;
        let first = (column * starts).div_ceil(self.bins);
        let end = ((column + 1) * starts).div_ceil(self.bins) + self.word_length - 1;
        ResidueRange::new(first, end)
    }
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
    let word = 3.min(x.len()).min(y.len());
    let (x, x_windows) = word_windows(x, word);
    let (y, y_windows) = word_windows(y, word);
    let mut counts = vec![0u32; BINS * BINS];
    let starts_x = x.len() - word + 1;
    let starts_y = y.len() - word + 1;
    for (j, b) in y.windows(word).enumerate() {
        check_cancel(cancel)?;
        let row = j * BINS / starts_y;
        if !y_windows[j] || b.iter().any(|symbol| !STANDARD_RESIDUES.contains(symbol)) {
            continue;
        }
        for (i, a) in x.windows(word).enumerate() {
            if x_windows[i] && a == b {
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

fn word_windows(sequence: &ProteinSequence, word: usize) -> (Vec<u8>, Vec<bool>) {
    let mut residues = Vec::with_capacity(sequence.len());
    let mut windows = Vec::with_capacity(sequence.len());
    for segment in peptide_segments(sequence.symbols()) {
        let start = residues.len();
        residues.extend(
            segment
                .iter()
                .filter(|&&byte| !matches!(byte, b'-' | b'.'))
                .map(u8::to_ascii_uppercase),
        );
        let count = residues.len() - start;
        let valid = count.saturating_sub(word - 1);
        windows.extend(std::iter::repeat_n(true, valid));
        windows.extend(std::iter::repeat_n(false, count - valid));
    }
    (residues, windows)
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
        assert_eq!(one.query_at(0, 0), ResidueRange::new(0, 2));
        assert_eq!(one.query_at(1, 0), None);
        let missing =
            dot_plot(&sequence(b"AX"), &sequence(b"AX"), &AtomicBool::new(false)).unwrap();
        assert_eq!(missing.counts.iter().sum::<u32>(), 0);
    }

    #[test]
    fn mafft_capture_never_writes_bytes_over_the_limit() {
        let mut output = Vec::new();
        assert!(copy_bounded(&b"abcde"[..], &mut output, 4).is_err());
        assert_eq!(output, b"abcd");
    }

    #[test]
    fn dot_words_and_alignments_respect_peptide_boundaries() {
        let split = sequence(b"AC*-DE");
        let contiguous = sequence(b"ACDE");
        let cancel = AtomicBool::new(false);
        let result = dot_plot(&split, &contiguous, &cancel).unwrap();
        assert_eq!(result.word_length, 3);
        assert_eq!(result.counts.iter().sum::<u32>(), 0);
        assert!(
            compare(
                ComparisonMethod::Global,
                &[("split".into(), split), ("intact".into(), contiguous)],
                &cancel
            )
            .is_err()
        );
    }

    #[test]
    #[ignore = "requires an installed MAFFT executable"]
    fn mafft_preserves_ungapped_sequences_and_residue_coordinates() {
        let inputs = [
            ("a".into(), sequence(b"ACDEFGHIK")),
            ("b".into(), sequence(b"ACDMEFGHIK")),
            ("c".into(), sequence(b"ACD?FGHIK*")),
        ];
        let result = compare(ComparisonMethod::Multiple, &inputs, &AtomicBool::new(false)).unwrap();
        assert!(result.engine.starts_with("MAFFT v7."));
        for (row, (_, original)) in result.rows.iter().zip(inputs) {
            assert_eq!(row.symbols.len(), result.consensus.len());
            let residues = row
                .symbols
                .iter()
                .copied()
                .filter(|&symbol| symbol != b'-')
                .collect::<Vec<_>>();
            assert_eq!(residues, ungapped(&original));
            assert_eq!(row.offsets.iter().flatten().count(), original.len());
        }
    }
}
