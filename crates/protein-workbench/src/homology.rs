//! Read standard BLASTP tabular results for an open protein.

use cargogene_protein::{ProteinRecord, ResidueRange};
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    ops::Range,
    path::{Path, PathBuf},
    sync::atomic::{AtomicBool, Ordering},
};

const MAX_FILE_BYTES: u64 = 32 * 1024 * 1024;
const MAX_LINE_BYTES: usize = 16 * 1024;
const MAX_ROWS: usize = 100_000;

pub struct BlastReport {
    pub path: PathBuf,
    pub file_revision: [u8; 32],
    pub query_revision: [u8; 32],
    pub skipped_rows: usize,
    pub hits: Vec<BlastHit>,
}

pub struct BlastHit {
    pub query_id: String,
    pub subject_id: String,
    pub query_span: ResidueRange,
    pub subject_span: Range<usize>,
    pub percent_identity: f64,
    pub alignment_length: usize,
    pub mismatches: usize,
    pub gap_openings: usize,
    pub evalue: f64,
    pub bit_score: f64,
    pub source_line: usize,
}

pub fn read_blastp(
    path: &Path,
    query: &ProteinRecord,
    cancel: &AtomicBool,
) -> io::Result<BlastReport> {
    check_cancel(cancel)?;
    if query.sequence.has_internal_stop() {
        return Err(invalid(
            "Select a single peptide for BLASTP query coordinates.",
        ));
    }
    if !path.metadata()?.is_file() {
        return Err(invalid("Select a regular file."));
    }
    let file = File::open(path)?;
    if !file.metadata()?.is_file() {
        return Err(invalid("Select a regular file."));
    }
    let limited = file.take(MAX_FILE_BYTES + 1);
    let mut buffer = BufReader::new(limited);
    let mut file_hash = Sha256::new();
    let mut file_bytes = 0u64;
    let mut line = Vec::new();
    let mut source_line = 0usize;
    let mut rows = 0usize;
    let mut skipped_rows = 0usize;
    let mut hits = Vec::new();
    let exported_id = crate::fasta_identifier(query);
    loop {
        check_cancel(cancel)?;
        line.clear();
        let count = buffer
            .by_ref()
            .take(MAX_LINE_BYTES as u64 + 1)
            .read_until(b'\n', &mut line)?;
        if count == 0 {
            break;
        }
        source_line += 1;
        file_bytes += count as u64;
        if file_bytes > MAX_FILE_BYTES {
            return Err(invalid("The BLASTP report exceeds 32 MiB."));
        }
        if count > MAX_LINE_BYTES {
            return Err(row_error(source_line, "The row exceeds 16 KiB."));
        }
        file_hash.update(&line);
        let row = std::str::from_utf8(&line)
            .map_err(|_| row_error(source_line, "The row is not UTF-8."))?;
        let row = row.trim_end_matches(['\n', '\r']);
        if row.is_empty() {
            continue;
        }
        rows += 1;
        if rows > MAX_ROWS {
            return Err(invalid("The BLASTP report has more than 100,000 rows."));
        }
        let fields = standard_fields(row).map_err(|message| row_error(source_line, message))?;
        let query_id = fields[0];
        if query_id != exported_id
            && query_id != query.name
            && query.accession.as_deref() != Some(query_id)
        {
            skipped_rows += 1;
            continue;
        }
        hits.push(
            hit(fields, query.sequence.len(), source_line)
                .map_err(|message| row_error(source_line, message))?,
        );
    }
    check_cancel(cancel)?;
    if hits.is_empty() && skipped_rows > 0 {
        return Err(invalid(
            "No query ID in the BLASTP report matches this protein.",
        ));
    }
    Ok(BlastReport {
        path: path.to_owned(),
        file_revision: file_hash.finalize().into(),
        query_revision: Sha256::digest(query.sequence.symbols()).into(),
        skipped_rows,
        hits,
    })
}

fn standard_fields(row: &str) -> Result<[&str; 12], &'static str> {
    let mut fields = row.split('\t');
    let values = std::array::from_fn(|_| fields.next().unwrap_or_default());
    if fields.next().is_some() || values.iter().any(|field| field.is_empty()) {
        return Err("Expected the 12 standard BLASTP tab-separated fields.");
    }
    if values[..2].iter().any(|id| {
        id.chars()
            .any(|character| character.is_whitespace() || character.is_control())
    }) {
        return Err("A query or subject ID contains an invalid character.");
    }
    Ok(values)
}

fn hit(
    fields: [&str; 12],
    query_length: usize,
    source_line: usize,
) -> Result<BlastHit, &'static str> {
    let [
        query_id,
        subject_id,
        identity,
        alignment_length,
        mismatches,
        gap_openings,
        query_start,
        query_end,
        subject_start,
        subject_end,
        evalue,
        bit_score,
    ] = fields;
    let query_span = ResidueRange::from_one_based(integer(query_start)?, integer(query_end)?)
        .filter(|range| range.end() <= query_length)
        .ok_or("The query span is outside this protein or has the wrong direction.")?;
    let subject_span = ResidueRange::from_one_based(integer(subject_start)?, integer(subject_end)?)
        .ok_or("The subject span has invalid coordinates or has the wrong direction.")?
        .offsets();
    let alignment_length = integer(alignment_length)?;
    let mismatches = integer(mismatches)?;
    let gap_openings = integer(gap_openings)?;
    let query_gaps = alignment_length
        .checked_sub(query_span.len())
        .ok_or("The alignment is shorter than its query span.")?;
    let subject_gaps = alignment_length
        .checked_sub(subject_span.len())
        .ok_or("The alignment is shorter than its subject span.")?;
    let gaps = query_gaps
        .checked_add(subject_gaps)
        .ok_or("The gap count exceeds the supported range.")?;
    let pairs = alignment_length
        .checked_sub(gaps)
        .filter(|&pairs| pairs > 0)
        .ok_or("The alignment has no residue pairs.")?;
    if mismatches > pairs || gap_openings > gaps || (gap_openings == 0 && gaps > 0) {
        return Err("The mismatch or gap counts disagree with the reported spans.");
    }
    let percent_identity = number(identity)?;
    if percent_identity > 100.0 {
        return Err("Percent identity exceeds 100%.");
    }
    Ok(BlastHit {
        query_id: query_id.to_owned(),
        subject_id: subject_id.to_owned(),
        query_span,
        subject_span,
        percent_identity,
        alignment_length,
        mismatches,
        gap_openings,
        evalue: number(evalue)?,
        bit_score: number(bit_score)?,
        source_line,
    })
}

fn integer(field: &str) -> Result<usize, &'static str> {
    if !field.bytes().all(|byte| byte.is_ascii_digit()) {
        return Err("Expected a nonnegative integer.");
    }
    field
        .parse()
        .map_err(|_| "A numeric field exceeds the supported range.")
}

fn number(field: &str) -> Result<f64, &'static str> {
    field
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite() && *value >= 0.0)
        .ok_or("Expected a finite nonnegative number.")
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

fn row_error(line: usize, message: &'static str) -> io::Error {
    invalid(format!("BLASTP row {line}. {message}"))
}

fn check_cancel(cancel: &AtomicBool) -> io::Result<()> {
    if cancel.load(Ordering::Relaxed) {
        Err(io::Error::new(
            io::ErrorKind::Interrupted,
            "The BLASTP import was canceled.",
        ))
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cargogene_protein::ProteinSequence;
    use std::io::Write;

    const ROW: &str = "XP_001.2\tsubject1\t66.667\t6\t1\t1\t2\t6\t9\t14\t1e-4\t20.3";

    fn read(bytes: &[u8], cancel: bool) -> io::Result<BlastReport> {
        let mut file = tempfile::NamedTempFile::new()?;
        file.write_all(bytes)?;
        let mut query = ProteinRecord::new(
            "QueryA",
            ProteinSequence::new(b"AC-DEFGH".to_vec()).unwrap(),
        );
        query.accession = Some("XP_001.2".into());
        read_blastp(file.path(), &query, &AtomicBool::new(cancel))
    }

    #[test]
    fn keeps_only_exact_query_matches_and_uses_residue_coordinates() {
        let bytes = format!("{}\n{ROW}\r\n", ROW.replace("XP_001.2", "XP_001.20"));
        let report = read(bytes.as_bytes(), false).unwrap();
        assert_eq!(report.skipped_rows, 1);
        assert_eq!(
            report.file_revision,
            <[u8; 32]>::from(Sha256::digest(bytes.as_bytes()))
        );
        assert_eq!(report.hits.len(), 1);
        assert_eq!(report.hits[0].query_span.offsets(), 1..6);
        assert_eq!(report.hits[0].subject_span, 8..14);
        assert_eq!(report.hits[0].source_line, 2);
    }

    #[test]
    fn reports_bad_ranges_nonfinite_scores_and_wrong_query() {
        for row in [
            ROW.replace("\t2\t6\t", "\t2\t8\t"),
            ROW.replace("\t1e-4\t", "\tNaN\t"),
            ROW.replace("XP_001.2", "xp_001.2"),
        ] {
            assert!(read(row.as_bytes(), false).is_err());
        }
        assert_eq!(
            read(ROW.as_bytes(), true).err().unwrap().kind(),
            io::ErrorKind::Interrupted
        );
    }

    #[test]
    fn bounds_long_rows_and_allows_an_empty_report() {
        assert!(read(&vec![b'A'; MAX_LINE_BYTES + 2], false).is_err());
        assert!(read(b"", false).unwrap().hits.is_empty());
    }

    #[test]
    fn matches_the_exported_identifier_of_a_fragment() {
        let parent = ProteinRecord::new(
            "Long protein name",
            ProteinSequence::new(*b"ACDEFGHIK").unwrap(),
        );
        let fragment = parent.extract(ResidueRange::new(1, 8).unwrap()).unwrap();
        let mut fasta = Vec::new();
        crate::write_fasta(&fragment, &mut fasta).unwrap();
        let header = std::str::from_utf8(&fasta).unwrap().lines().next().unwrap();
        let identifier = header
            .strip_prefix('>')
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap();
        assert!(header.contains("Long protein name"));
        let mut file = tempfile::NamedTempFile::new().unwrap();
        writeln!(file, "{}", ROW.replace("XP_001.2", identifier)).unwrap();
        let report = read_blastp(file.path(), &fragment, &AtomicBool::new(false)).unwrap();
        assert_eq!(report.hits[0].query_id, identifier);
        assert!(read_blastp(file.path(), &parent, &AtomicBool::new(false)).is_err());
    }
}
