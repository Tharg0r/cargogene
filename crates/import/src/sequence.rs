use std::{
    io::{self, BufRead, Read},
    sync::atomic::AtomicBool,
};

use crate::{Emit, Entry, Limits, check_cancel, invalid, source::Source};

#[derive(Debug)]
pub struct ReadRecord {
    pub header: Vec<u8>,
    pub sequence: Vec<u8>,
    pub separator: Vec<u8>,
    pub quality: Vec<u8>,
}

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let mut input = source.reader()?;
    fastq(&mut input, limits, cancel, emit)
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
    let length = input
        .take(limit.saturating_add(2) as u64)
        .read_until(b'\n', output)?;
    if output.last() == Some(&b'\n') {
        output.pop();
        if output.last() == Some(&b'\r') {
            output.pop();
        }
    }
    if output.len() > limit {
        return Err(invalid("The line exceeds the item size limit."));
    }
    Ok(length)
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
