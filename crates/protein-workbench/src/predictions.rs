use std::{
    io::{self, BufRead, Read},
    sync::atomic::{AtomicBool, Ordering},
};

use cargogene_protein::{
    FeatureKind, FeatureLocation, ProteinFeature, ProteinSequence, ResidueRange, SourceReference,
};

const HEADER: &str = "start\tend\tkind\tlabel\tmethod\tversion";
const HEADER_WITH_SCORE: &str = "start\tend\tkind\tlabel\tmethod\tversion\tscore";
const SEQUENCE_LINE_LIMIT: usize = 32 * 1024 * 1024 + "\u{feff}sequence\t".len();
const ROW_LIMIT: usize = 8 * 1024;
const TABLE_SIZE_LIMIT: usize = 16 * 1024 * 1024;
const MAX_FEATURES: usize = 100_000;

/// Read prediction features for the selected protein sequence.
///
/// The first line contains `sequence`, a tab, and the original sequence
/// symbols. The next line gives the column names. Whole residue positions
/// start at one. Both endpoints are included.
pub fn read_predictions(
    mut input: impl BufRead,
    sequence: &ProteinSequence,
    source_name: &str,
    cancel: &AtomicBool,
) -> io::Result<Vec<ProteinFeature>> {
    check_cancel(cancel)?;
    let mut buffer = Vec::new();
    read_line(&mut input, &mut buffer, SEQUENCE_LINE_LIMIT)?;
    let line = buffer.strip_prefix(b"\xef\xbb\xbf").unwrap_or(&buffer);
    let supplied_sequence = line
        .strip_prefix(b"sequence\t")
        .ok_or_else(|| invalid("Start the prediction file with a sequence row."))?;
    check_cancel(cancel)?;
    if supplied_sequence != sequence.symbols() {
        return Err(invalid(
            "The sequence in the prediction file differs from the selected protein.",
        ));
    }
    read_line(&mut input, &mut buffer, ROW_LIMIT)?;
    let with_score = match std::str::from_utf8(&buffer) {
        Ok(HEADER) => false,
        Ok(HEADER_WITH_SCORE) => true,
        _ => return Err(invalid("The prediction file has an invalid column header.")),
    };

    let mut features = Vec::new();
    let mut total_bytes = 0;
    for line in 3.. {
        check_cancel(cancel)?;
        let bytes = read_line(&mut input, &mut buffer, ROW_LIMIT)?;
        if bytes == 0 {
            break;
        }
        total_bytes += bytes;
        if total_bytes > TABLE_SIZE_LIMIT {
            return Err(invalid("The prediction table exceeds 16 MiB."));
        }
        if buffer.is_empty() {
            continue;
        }
        if features.len() == MAX_FEATURES {
            return Err(invalid(
                "The prediction table has more than 100,000 features.",
            ));
        }
        let feature = parse_feature(&buffer, with_score, sequence.len(), source_name)
            .map_err(|detail| invalid(format!("Line {line}. {detail}")))?;
        features.push(feature);
    }
    if features.is_empty() {
        return Err(invalid("The prediction table has no features."));
    }
    Ok(features)
}

fn parse_feature(
    row: &[u8],
    with_score: bool,
    length: usize,
    source_name: &str,
) -> Result<ProteinFeature, &'static str> {
    let row = std::str::from_utf8(row).map_err(|_| "Use UTF-8 text.")?;
    let mut fields = row.split('\t').map(str::trim);
    let [
        Some(start),
        Some(end),
        Some(kind),
        Some(label),
        Some(method),
        Some(version),
    ] = std::array::from_fn(|_| fields.next())
    else {
        return Err("Enter a value for each column. The score can be empty.");
    };
    let score = if with_score {
        fields
            .next()
            .ok_or("Include an empty field when the score is missing.")?
    } else {
        ""
    };
    if fields.next().is_some() {
        return Err("The number of fields must match the column header.");
    }
    if [kind, label, method, version].contains(&"") {
        return Err("Enter a kind, label, method, and method version.");
    }
    let position = |value: &str| value.parse::<usize>().ok();
    let range = position(start)
        .zip(position(end))
        .and_then(|(start, end)| ResidueRange::from_one_based(start, end))
        .filter(|range| range.end() <= length)
        .ok_or("Enter an ordered residue range within the selected protein.")?;
    if !score.is_empty() && !score.parse::<f64>().is_ok_and(f64::is_finite) {
        return Err("Enter a finite numeric score.");
    }
    let location = if range.len() == 1 {
        FeatureLocation::Site(range.start())
    } else {
        FeatureLocation::Span(range)
    };
    let mut feature = ProteinFeature::new(FeatureKind::from_name(kind), label, location);
    feature.source = Some(SourceReference {
        database: method.into(),
        accession: source_name.into(),
        release: Some(version.into()),
        url: None,
    });
    feature.evidence.push("Predicted".into());
    feature.description = (!score.is_empty()).then(|| format!("Score {score}"));
    Ok(feature)
}

fn read_line(
    input: &mut impl BufRead,
    buffer: &mut Vec<u8>,
    max_bytes: usize,
) -> io::Result<usize> {
    buffer.clear();
    let bytes = input
        .take((max_bytes + 2) as u64)
        .read_until(b'\n', buffer)?;
    if buffer.last() == Some(&b'\n') {
        buffer.pop();
        if buffer.last() == Some(&b'\r') {
            buffer.pop();
        }
    }
    if buffer.len() > max_bytes {
        return Err(invalid("A line in the prediction file is too large."));
    }
    Ok(bytes)
}

fn check_cancel(cancel: &AtomicBool) -> io::Result<()> {
    if cancel.load(Ordering::Relaxed) {
        Err(io::Error::new(
            io::ErrorKind::Interrupted,
            "Prediction import stopped.",
        ))
    } else {
        Ok(())
    }
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(symbols: &[u8], data: &str) -> io::Result<Vec<ProteinFeature>> {
        let sequence = ProteinSequence::new(symbols).unwrap();
        read_predictions(
            data.as_bytes(),
            &sequence,
            "test.tsv",
            &AtomicBool::new(false),
        )
    }

    #[test]
    fn imports_coordinates_and_prediction_provenance() {
        let features = read(
            b"ACD-EFG*",
            &format!(
                "\u{feff}sequence\tACD-EFG*\r\n{HEADER_WITH_SCORE}\r\n3\t5\tDisorder\tPredicted region\tExample\t2.1\t1.25e-2\r\n6\t6\tMotif\tResidue\tExample\t2.1\t"
            ),
        )
        .unwrap();
        assert_eq!(features[0].kind, FeatureKind::Disorder);
        assert_eq!(features[0].location.to_string(), "3–5");
        assert_eq!(features[0].description.as_deref(), Some("Score 1.25e-2"));
        assert_eq!(features[0].evidence, ["Predicted"]);
        let source = features[0].source.as_ref().unwrap();
        assert_eq!(source.database, "Example");
        assert_eq!(source.release.as_deref(), Some("2.1"));
        assert_eq!(source.accession, "test.tsv");
        assert!(matches!(features[1].location, FeatureLocation::Site(_)));
        assert_eq!(features[1].description, None);
    }

    #[test]
    fn rejects_a_different_sequence() {
        let error = read(
            b"ACD-EFG*",
            &format!("sequence\tACDEFG*\n{HEADER}\n1\t1\tMotif\tSite\tExample\t2.1"),
        )
        .unwrap_err();
        assert!(error.to_string().contains("differs"));
    }

    #[test]
    fn rejects_invalid_coordinates_and_nonfinite_scores() {
        for (start, end, score) in [
            ("0", "1", ""),
            ("2", "1", ""),
            ("1", "5", ""),
            ("1", "4", "NaN"),
        ] {
            let error = read(
                b"ACD-E*",
                &format!("sequence\tACD-E*\n{HEADER_WITH_SCORE}\n{start}\t{end}\tMotif\tRegion\tExample\t1\t{score}"),
            )
            .unwrap_err();
            assert!(error.to_string().starts_with("Line 3."));
        }
    }

    #[test]
    fn checks_cancellation_and_row_limits() {
        let sequence = ProteinSequence::new(*b"ACDE").unwrap();
        let data = format!(
            "sequence\tACDE\n{HEADER}\n1\t1\tMotif\t{}\tExample\t1",
            "a".repeat(ROW_LIMIT + 1)
        );
        assert!(read(sequence.symbols(), &data).is_err());
        let error = read_predictions(
            data.as_bytes(),
            &sequence,
            "test.tsv",
            &AtomicBool::new(true),
        )
        .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Interrupted);
    }
}
