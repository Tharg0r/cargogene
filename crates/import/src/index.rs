use noodles::fasta;
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, BufRead, BufReader, Read, Seek, SeekFrom},
    ops::Range,
    path::{Path, PathBuf},
    sync::atomic::AtomicBool,
};

use crate::{
    Format, Limits, check_cancel, invalid,
    sequence::{bounded_line, line_bytes},
    source::Source,
};

#[derive(Debug, PartialEq)]
pub struct IndexRecord {
    pub name: Vec<u8>,
    pub length: u64,
    pub sequence_offset: u64,
    pub line_symbols: u64,
    pub line_bytes: u64,
    pub quality_offset: Option<u64>,
}

pub(crate) struct SequenceIndex {
    records: BTreeMap<Vec<u8>, IndexRecord>,
    pub revision: [u8; 32],
}

pub(crate) fn companion(path: &Path) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(".fai");
    name.into()
}

impl SequenceIndex {
    pub fn open(
        path: &Path,
        source: &Source,
        limits: Limits,
        cancel: &AtomicBool,
    ) -> io::Result<Self> {
        let file = File::open(path)?;
        let mut hash = Sha256::new();
        let mut reader = BufReader::new(file);
        let mut records = BTreeMap::new();
        let mut ordered = Vec::new();
        let mut bytes = 0usize;
        let mut buffer = Vec::new();
        while reader.fill_buf()?.first().is_some() {
            check_cancel(cancel)?;
            buffer.clear();
            let count = reader
                .by_ref()
                .take(limits.header_bytes.saturating_add(3) as u64)
                .read_until(b'\n', &mut buffer)?;
            bytes = bytes.saturating_add(count);
            if count > limits.header_bytes
                || bytes > limits.total_header_bytes
                || ordered.len() == limits.records
            {
                return Err(invalid("The sequence index exceeds the size limit."));
            }
            hash.update(&buffer);
            let mut fields = buffer.trim_ascii_end().split(|&b| b == b'\t');
            let name = fields.next().unwrap();
            if name.is_empty() || name.iter().any(u8::is_ascii_whitespace) {
                return Err(invalid("Invalid sequence index name."));
            }
            let length = parse(fields.next())?;
            let sequence_offset = parse(fields.next())?;
            let line_symbols = parse(fields.next())?;
            let line_bytes = parse(fields.next())?;
            let quality_offset = if source.format == Format::Fastq {
                Some(parse(fields.next())?)
            } else {
                None
            };
            if fields.next().is_some()
                || length == 0
                || line_symbols == 0
                || line_symbols > length
                || line_bytes < line_symbols
                || line_bytes - line_symbols > 2
            {
                return Err(invalid("Invalid sequence index record."));
            }
            let record = IndexRecord {
                name: name.to_vec(),
                length,
                sequence_offset,
                line_symbols,
                line_bytes,
                quality_offset,
            };
            if records.insert(name.to_vec(), record).is_some() {
                return Err(invalid("Duplicate name in the sequence index."));
            }
            ordered.push(name.to_vec());
        }
        let actual = Self {
            records,
            revision: hash.finalize().into(),
        };
        match source.format {
            Format::Fasta => actual.verify_fasta(source, &ordered, limits, cancel)?,
            Format::Fastq => actual.verify_fastq(source, &ordered, limits, cancel)?,
            _ => return Err(invalid("Expected a FASTA or FASTQ file.")),
        }
        Ok(actual)
    }

    pub fn entries(&self) -> impl Iterator<Item = &IndexRecord> {
        self.records.values()
    }

    pub fn verify_symbols(&self, fasta_records: &[crate::Record]) -> io::Result<()> {
        for record in fasta_records {
            let name = record
                .header
                .as_bytes()
                .trim_ascii_start()
                .split(u8::is_ascii_whitespace)
                .next()
                .unwrap();
            if self
                .records
                .get(name)
                .is_none_or(|indexed| indexed.length != record.length)
            {
                return Err(mismatch());
            }
        }
        Ok(())
    }
    pub fn fasta_index(&self) -> fasta::fai::Index {
        self.entries()
            .map(|record| {
                fasta::fai::Record::new(
                    record.name.clone(),
                    record.length,
                    record.sequence_offset,
                    record.line_symbols.try_into().unwrap(),
                    record.line_bytes.try_into().unwrap(),
                )
            })
            .collect::<Vec<_>>()
            .into()
    }

    fn verify_fasta(
        &self,
        source: &Source,
        ordered: &[Vec<u8>],
        limits: Limits,
        cancel: &AtomicBool,
    ) -> io::Result<()> {
        let mut indexer = fasta::io::Indexer::new(FastaIndexReader {
            input: source.reader()?,
            cancel,
            header_bytes: limits.header_bytes,
            header_remaining: limits.total_header_bytes,
        });
        let mut next = || {
            let result = indexer.index_record();
            check_cancel(cancel)?;
            result.map_err(io::Error::from)
        };
        for name in ordered {
            check_cancel(cancel)?;
            let expected = &self.records[name];
            let actual = next()?.ok_or_else(mismatch)?;
            if actual.name() != &expected.name[..]
                || actual.length() != expected.length
                || actual.position() != expected.sequence_offset
                || actual.line_base_count().get() != expected.line_symbols
                || actual.line_width().get() != expected.line_bytes
            {
                return Err(mismatch());
            }
        }
        if next()?.is_some() {
            return Err(mismatch());
        }
        Ok(())
    }

    fn verify_fastq(
        &self,
        source: &Source,
        ordered: &[Vec<u8>],
        limits: Limits,
        cancel: &AtomicBool,
    ) -> io::Result<()> {
        let mut input = source.reader()?;
        let mut line = Vec::new();
        let mut position = 0;
        for name in ordered {
            check_cancel(cancel)?;
            let record = &self.records[name];
            position += line_bytes(&mut input, &mut line, limits.header_bytes)? as u64;
            let actual_name = line.strip_prefix(b"@").and_then(|header| {
                header
                    .trim_ascii_start()
                    .split(u8::is_ascii_whitespace)
                    .next()
            });
            if actual_name != Some(&name[..]) || position != record.sequence_offset {
                return Err(mismatch());
            }
            position += verify_block(&mut input, &mut line, record, limits, cancel)?;
            position += line_bytes(&mut input, &mut line, limits.header_bytes)? as u64;
            if !line.starts_with(b"+") || Some(position) != record.quality_offset {
                return Err(mismatch());
            }
            position += verify_block(&mut input, &mut line, record, limits, cancel)?;
        }
        if !input.fill_buf()?.is_empty() {
            return Err(mismatch());
        }
        Ok(())
    }

    pub fn read(
        &self,
        source: &Source,
        name: &[u8],
        range: Range<u64>,
        quality: bool,
        limits: Limits,
        cancel: &AtomicBool,
    ) -> io::Result<Vec<u8>> {
        let record = self
            .records
            .get(name)
            .ok_or_else(|| invalid("Unknown indexed sequence."))?;
        let count = range
            .end
            .checked_sub(range.start)
            .filter(|_| range.end <= record.length)
            .ok_or_else(|| invalid("The range is outside the sequence."))?;
        if count > limits.item_bytes as u64 {
            return Err(invalid("The range exceeds the item size limit."));
        }
        check_cancel(cancel)?;
        let offset = if quality {
            record
                .quality_offset
                .ok_or_else(|| invalid("The sequence has no quality data."))?
        } else {
            record.sequence_offset
        };
        if count == 0 {
            return Ok(Vec::new());
        }
        let mut input = source.reader()?;
        let mut result = Vec::with_capacity(count as usize);
        let line_inset = range.start % record.line_symbols;
        let byte_start =
            offset + (range.start / record.line_symbols) * record.line_bytes + line_inset;
        input.seek(SeekFrom::Start(byte_start))?;
        let mut available = record.line_symbols - line_inset;
        while result.len() < count as usize {
            check_cancel(cancel)?;
            let take = available.min(count - result.len() as u64);
            let end = result.len() + take as usize;
            let start = result.len();
            result.resize(end, 0);
            input.read_exact(&mut result[start..end])?;
            if end < count as usize {
                input.seek_relative((record.line_bytes - record.line_symbols) as i64)?;
                available = record.line_symbols;
            }
        }
        Ok(result)
    }
}

fn parse(field: Option<&[u8]>) -> io::Result<u64> {
    let field = field.ok_or_else(mismatch)?;
    std::str::from_utf8(field)
        .map_err(invalid)?
        .parse()
        .map_err(invalid)
}

fn mismatch() -> io::Error {
    invalid("The sequence index does not match the source file.")
}

fn verify_block(
    input: &mut impl BufRead,
    buffer: &mut Vec<u8>,
    record: &IndexRecord,
    limits: Limits,
    cancel: &AtomicBool,
) -> io::Result<u64> {
    let mut remaining = record.length;
    let mut total = 0;
    while remaining > 0 {
        check_cancel(cancel)?;
        let count = line_bytes(input, buffer, limits.item_bytes)? as u64;
        let expected = remaining.min(record.line_symbols);
        if buffer.len() as u64 != expected
            || (remaining > record.line_symbols && count != record.line_bytes)
        {
            return Err(mismatch());
        }
        total += count;
        remaining -= expected;
    }
    Ok(total)
}

struct FastaIndexReader<'a, R> {
    input: R,
    cancel: &'a AtomicBool,
    header_bytes: usize,
    header_remaining: usize,
}

impl<R: Read> Read for FastaIndexReader<'_, R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        check_cancel(self.cancel).map_err(io::Error::other)?;
        self.input.read(buffer)
    }
}

impl<R: BufRead> BufRead for FastaIndexReader<'_, R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        check_cancel(self.cancel).map_err(io::Error::other)?;
        self.input.fill_buf()
    }

    fn consume(&mut self, length: usize) {
        self.input.consume(length);
    }

    fn read_until(&mut self, byte: u8, buffer: &mut Vec<u8>) -> io::Result<usize> {
        check_cancel(self.cancel).map_err(io::Error::other)?;
        if byte != b'\n' {
            return self.input.read_until(byte, buffer);
        }

        // The indexer buffers definition lines, but reads sequence lines in chunks.
        let start = buffer.len();
        let limit = self.header_bytes.min(self.header_remaining);
        let content = bounded_line(
            &mut self.input,
            buffer,
            limit.saturating_add(1),
            "The FASTA definition exceeds the header size limit.",
        )?;
        self.header_remaining -= content.saturating_sub(1);
        Ok(buffer.len() - start)
    }
}
