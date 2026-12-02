use std::{
    io::{self, BufRead, Read},
    sync::atomic::AtomicBool,
};

use crate::{Emit, Entry, Format, Limits, check_cancel, invalid, source::Source};

#[derive(Debug)]
pub struct ReadRecord {
    pub header: Vec<u8>,
    pub sequence: Vec<u8>,
    pub separator: Vec<u8>,
    pub quality: Vec<u8>,
}

#[derive(Clone, Debug)]
pub struct FlatHeader {
    pub identifier: String,
    pub topology: Option<Topology>,
    pub declared_length: Option<u64>,
    pub molecule: Option<Molecule>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Molecule {
    Nucleotide,
    Protein,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Topology {
    Linear,
    Circular,
}

#[derive(Debug)]
pub struct FlatRecord {
    pub header: FlatHeader,
    pub sections: Vec<FlatSection>,
    pub features: Vec<Annotation>,
    pub sequence_length: u64,
    pub assembly_location: Option<gb_io::seq::Location>,
}

#[derive(Debug)]
pub struct FlatSection {
    pub key: String,
    pub lines: Vec<String>,
}

#[derive(Debug)]
pub struct Annotation {
    pub kind: String,
    pub location: String,
    pub parsed_location: Option<gb_io::seq::Location>,
    pub qualifiers: Vec<Qualifier>,
}

#[derive(Debug)]
pub struct Qualifier {
    pub key: String,
    pub value: Option<String>,
}

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let mut input = source.reader()?;
    if source.format == Format::Fastq {
        fastq(&mut input, limits, cancel, emit)
    } else {
        flat(&mut input, source.format, limits, cancel, emit)
    }
}

pub(crate) fn line(
    input: &mut impl BufRead,
    output: &mut Vec<u8>,
    limit: usize,
) -> io::Result<bool> {
    line_bytes(input, output, limit).map(|length| length != 0)
}

pub(crate) fn line_bytes(
    input: &mut impl BufRead,
    output: &mut Vec<u8>,
    limit: usize,
) -> io::Result<usize> {
    output.clear();
    let content = bounded_line(
        input,
        output,
        limit,
        "The line exceeds the item size limit.",
    )?;
    let length = output.len();
    output.truncate(content);
    Ok(length)
}

pub(crate) fn bounded_line(
    input: &mut impl BufRead,
    output: &mut Vec<u8>,
    limit: usize,
    error: &str,
) -> io::Result<usize> {
    let start = output.len();
    input
        .take(limit.saturating_add(2) as u64)
        .read_until(b'\n', output)?;
    let mut content = &output[start..];
    if let Some(line) = content.strip_suffix(b"\n") {
        content = line.strip_suffix(b"\r").unwrap_or(line);
    }
    if content.len() > limit {
        return Err(invalid(error));
    }
    Ok(content.len())
}

fn fastq(
    input: &mut impl BufRead,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let mut buffer = Vec::new();
    while line(input, &mut buffer, limits.header_bytes)? {
        check_cancel(cancel)?;
        let header = buffer
            .strip_prefix(b"@")
            .filter(|header| !header.trim_ascii().is_empty())
            .ok_or_else(|| invalid("Expected a FASTQ read header."))?
            .to_vec();
        let mut sequence = Vec::new();
        let separator = loop {
            check_cancel(cancel)?;
            if !line(input, &mut buffer, limits.item_bytes)? {
                return Err(invalid("Missing FASTQ separator."));
            }
            if let Some(sep) = buffer.strip_prefix(b"+") {
                if sep.len() > limits.header_bytes {
                    return Err(invalid("The separator exceeds the header size limit."));
                }
                break sep.to_vec();
            }
            if buffer.iter().any(|&byte| !is_symbol(byte)) {
                return Err(invalid("Invalid FASTQ sequence symbol."));
            }
            if buffer.len() > limits.item_bytes - sequence.len() {
                return Err(invalid("The read exceeds the item size limit."));
            }
            sequence.extend_from_slice(&buffer);
        };
        if sequence.is_empty() {
            return Err(invalid("The FASTQ read has no sequence."));
        }
        let mut quality = Vec::with_capacity(sequence.len());
        while quality.len() < sequence.len() {
            check_cancel(cancel)?;
            if !line(input, &mut buffer, sequence.len() - quality.len())? {
                return Err(invalid("The FASTQ quality string is incomplete."));
            }
            if buffer.iter().any(|&score| !(33..=126).contains(&score)) {
                return Err(invalid("Invalid FASTQ quality character."));
            }
            quality.extend_from_slice(&buffer);
        }
        emit(Entry::Fastq(ReadRecord {
            header,
            sequence,
            separator,
            quality,
        }))?;
    }
    Ok(())
}

fn is_symbol(byte: u8) -> bool {
    byte.is_ascii_alphabetic() || matches!(byte, b'-' | b'.' | b'*' | b'?')
}

fn flat(
    input: &mut impl BufRead,
    format: Format,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let embl = format == Format::Embl;
    let start = if embl { "ID" } else { "LOCUS" };
    let mut buffer = Vec::new();
    let mut record = None;
    let mut bytes = 0usize;
    let mut section = String::new();
    let mut completed = false;
    let mut inside_quote = false;
    while line(input, &mut buffer, limits.item_bytes)? {
        check_cancel(cancel)?;
        let text = std::str::from_utf8(&buffer).map_err(invalid)?;
        if text.trim() == "//" {
            if inside_quote {
                return Err(invalid("Missing feature qualifier closing quote."));
            }
            let mut complete: FlatRecord = record
                .take()
                .ok_or_else(|| invalid("Unexpected end of sequence record."))?;
            for feature in &mut complete.features {
                feature.parsed_location = parse_location(&feature.location)?;
            }
            let assembly: String = complete
                .sections
                .iter()
                .filter(|field| matches!(field.key.as_str(), "CONTIG" | "CO"))
                .flat_map(|field| field.lines.iter())
                .map(|line| line.trim())
                .collect();
            if !assembly.is_empty() {
                complete.assembly_location = parse_location(&assembly)?;
            }
            if complete.sequence_length != 0
                && complete
                    .header
                    .declared_length
                    .is_some_and(|length| length != complete.sequence_length)
            {
                return Err(invalid(
                    "The sequence length differs from the length in the record header.",
                ));
            }
            emit(Entry::AnnotatedSequence(complete))?;
            completed = true;
            section.clear();
            bytes = 0;
            continue;
        }
        if text.trim().is_empty() && record.is_none() {
            continue;
        }
        let width = if embl { 2 } else { 12 };
        let (key, value) = text.split_at_checked(width).unwrap_or((text, ""));
        let key = key.trim();
        if key == start {
            if record.is_some() {
                return Err(invalid("Missing annotated sequence record terminator."));
            }
            let header = flat_header(value)?;
            emit(Entry::AnnotatedHeader(header.clone()))?;
            record = Some(FlatRecord {
                header,
                sections: Vec::new(),
                features: Vec::new(),
                sequence_length: 0,
                assembly_location: None,
            });
        }
        let record = record
            .as_mut()
            .ok_or_else(|| invalid("Expected an annotated sequence record header."))?;
        let sequence_line = (!embl && section == "ORIGIN" && text.starts_with(' '))
            || (embl && section == "SQ" && key.is_empty());
        if sequence_line {
            let mut symbols = Vec::with_capacity(text.len());
            for byte in text.bytes() {
                if is_symbol(byte) {
                    symbols.push(byte);
                } else if !byte.is_ascii_whitespace() && !byte.is_ascii_digit() {
                    return Err(invalid("Invalid annotated sequence symbol."));
                }
            }
            record.sequence_length += symbols.len() as u64;
            if !symbols.is_empty() {
                emit(Entry::AnnotatedSymbols(symbols))?;
            }
            continue;
        }
        bytes = bytes
            .checked_add(text.len() + 1)
            .filter(|&size| size <= limits.item_bytes)
            .ok_or_else(|| {
                invalid("The annotated sequence metadata exceeds the item size limit.")
            })?;
        if (!embl && section == "FEATURES" && text.starts_with(' ')) || key == "FT" {
            feature_line(record, text, &mut inside_quote)?;
        } else if key.is_empty() {
            record
                .sections
                .last_mut()
                .ok_or_else(|| invalid("Invalid metadata continuation."))?
                .lines
                .push(value.to_owned());
        } else {
            section = key.to_owned();
            record.sections.push(FlatSection {
                key: key.to_owned(),
                lines: vec![value.to_owned()],
            });
        }
    }
    if record.is_some() {
        return Err(invalid("Missing annotated sequence record terminator."));
    }
    if !completed {
        return Err(invalid("The file contains no annotated sequence records."));
    }
    Ok(())
}

fn flat_header(text: &str) -> io::Result<FlatHeader> {
    let mut fields = text
        .split(|character: char| character.is_ascii_whitespace() || character == ';')
        .filter(|part| !part.is_empty());
    let identifier = fields
        .next()
        .ok_or_else(|| invalid("Missing annotated sequence identifier."))?
        .to_owned();
    let mut previous = None;
    let mut topology = None;
    let mut declared_length = None;
    let mut molecule = None;
    for field in fields {
        if field.eq_ignore_ascii_case("linear") {
            topology = Some(Topology::Linear);
        } else if field.eq_ignore_ascii_case("circular") {
            topology = Some(Topology::Circular);
        } else {
            let unit = field.trim_end_matches('.');
            if unit.eq_ignore_ascii_case("bp") && previous.is_some() {
                molecule = Some(Molecule::Nucleotide);
                declared_length = previous;
            } else if unit.eq_ignore_ascii_case("aa") && previous.is_some() {
                molecule = Some(Molecule::Protein);
                declared_length = previous;
            }
        }
        previous = field.parse().ok();
    }
    Ok(FlatHeader {
        identifier,
        topology,
        declared_length,
        molecule,
    })
}

fn parse_location(text: &str) -> io::Result<Option<gb_io::seq::Location>> {
    let mut depth = 0usize;
    for character in text.bytes() {
        match character {
            b'(' => depth += 1,
            b')' => depth = depth.saturating_sub(1),
            _ => (),
        }
        if depth > 32 {
            return Err(invalid("The feature location is nested too deeply."));
        }
    }
    Ok(gb_io::seq::Location::from_gb_format(text).ok())
}

fn feature_line(record: &mut FlatRecord, text: &str, inside_quote: &mut bool) -> io::Result<()> {
    let (prefix, value) = text.split_at_checked(21).unwrap_or((text, ""));
    let (_, kind) = prefix.split_at_checked(5).unwrap_or((prefix, ""));
    let value = value.trim();
    if !kind.trim().is_empty() {
        if *inside_quote {
            return Err(invalid("Missing feature qualifier closing quote."));
        }
        record.features.push(Annotation {
            kind: kind.trim().to_owned(),
            location: value.to_owned(),
            parsed_location: None,
            qualifiers: Vec::new(),
        });
    } else if !value.is_empty() {
        let feature = record
            .features
            .last_mut()
            .ok_or_else(|| invalid("Missing feature key."))?;
        if let Some(qualifier) = value.strip_prefix('/').filter(|_| !*inside_quote) {
            let (key, value) = match qualifier.split_once('=') {
                Some((key, value)) => (key, Some(value.to_owned())),
                None => (qualifier, None),
            };
            *inside_quote = value
                .as_deref()
                .is_some_and(|value| value.starts_with('"') && odd_quotes(value));
            feature.qualifiers.push(Qualifier {
                key: key.to_owned(),
                value,
            });
        } else if let Some(qualifier) = feature.qualifiers.last_mut() {
            let qualifier = qualifier
                .value
                .as_mut()
                .ok_or_else(|| invalid("Unexpected qualifier continuation."))?;
            *inside_quote ^= *inside_quote && odd_quotes(value);
            qualifier.push('\n');
            qualifier.push_str(value);
        } else {
            feature.location.push_str(value);
        }
    }
    Ok(())
}

fn odd_quotes(value: &str) -> bool {
    value.bytes().filter(|&byte| byte == b'"').count() % 2 == 1
}
