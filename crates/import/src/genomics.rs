use noodles::{bam, bcf, cram, fasta, sam, vcf};
use std::{
    io::{self, BufRead, Read},
    sync::atomic::AtomicBool,
};

use crate::{Emit, Entry, Format, Limits, check_cancel, sequence::bounded_line, source::Source};

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    reference: Option<&Source>,
    index: Option<&fasta::fai::Index>,
    emit: &mut Emit,
) -> io::Result<()> {
    let input = source.reader()?;
    match source.format {
        Format::Sam => {
            let mut reader = sam::io::Reader::new(TextReader::new(input, b'@', limits, cancel));
            let header = reader.read_header()?;
            alignments(&header, reader.records(), cancel, emit)
        }
        Format::Bam => {
            if source.is_gzip() {
                let mut reader = bam::io::Reader::new(input);
                let header = reader.read_header()?;
                alignments(&header, reader.records(), cancel, emit)
            } else {
                let mut reader = bam::io::Reader::from(input);
                let header = reader.read_header()?;
                alignments(&header, reader.records(), cancel, emit)
            }
        }
        Format::Cram => {
            let repository = match (reference, index) {
                (Some(reference), Some(index)) => {
                    let indexed = fasta::io::IndexedReader::new(reference.reader()?, index.clone());
                    fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(indexed))
                }
                _ => fasta::Repository::default(),
            };
            let mut reader = cram::io::reader::Builder::default()
                .set_reference_sequence_repository(repository)
                .build_from_reader(input);
            let definition = reader.read_file_definition()?;
            emit(Entry::CramDefinition(definition))?;
            let header = reader.read_file_header()?;
            alignments(&header, reader.records(&header), cancel, emit)
        }
        Format::Vcf => {
            let mut reader = vcf::io::Reader::new(TextReader::new(input, b'#', limits, cancel));
            let header = reader.read_header()?;
            variants(&header, reader.records(), cancel, emit)
        }
        Format::Bcf => {
            if source.is_gzip() {
                let mut reader = bcf::io::Reader::new(input);
                let header = reader.read_header()?;
                variants(&header, reader.records(), cancel, emit)
            } else {
                let mut reader = bcf::io::Reader::from(input);
                let header = reader.read_header()?;
                variants(&header, reader.records(), cancel, emit)
            }
        }
        _ => unreachable!(),
    }
}

struct TextReader<'a, R> {
    input: R,
    limits: Limits,
    cancel: &'a AtomicBool,
    header_prefix: Option<u8>,
    header_remaining: usize,
    line: Vec<u8>,
    position: usize,
}

impl<'a, R> TextReader<'a, R> {
    fn new(input: R, header_prefix: u8, limits: Limits, cancel: &'a AtomicBool) -> Self {
        Self {
            input,
            limits,
            cancel,
            header_prefix: Some(header_prefix),
            header_remaining: limits.total_header_bytes,
            line: Vec::new(),
            position: 0,
        }
    }
}

impl<R: BufRead> Read for TextReader<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let count = self.fill_buf()?.read(buf)?;
        self.consume(count);
        Ok(count)
    }
}

impl<R: BufRead> BufRead for TextReader<'_, R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.position == self.line.len() {
            check_cancel(self.cancel).map_err(io::Error::other)?;
            let first = self.input.fill_buf()?.first().copied();
            self.line.clear();
            if self
                .header_prefix
                .is_some_and(|prefix| first == Some(prefix))
            {
                let limit = self.limits.header_bytes.min(self.header_remaining);
                let content = bounded_line(
                    &mut self.input,
                    &mut self.line,
                    limit,
                    "The file exceeds the header size limit.",
                )?;
                self.header_remaining -= content;
            } else {
                self.header_prefix = None;
                bounded_line(
                    &mut self.input,
                    &mut self.line,
                    self.limits.item_bytes,
                    "The record exceeds the item size limit.",
                )?;
            }
            self.position = 0;
        }
        Ok(&self.line[self.position..])
    }

    fn consume(&mut self, count: usize) {
        self.position += count;
    }
}

fn alignments<R: sam::alignment::Record>(
    header: &sam::Header,
    records: impl Iterator<Item = io::Result<R>>,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    emit(Entry::AlignmentHeader(header.clone()))?;
    for record in records {
        check_cancel(cancel)?;
        let record = sam::alignment::RecordBuf::try_from_alignment_record(header, &record?)?;
        emit(Entry::Alignment(record))?;
    }
    Ok(())
}

fn variants<R: vcf::variant::Record>(
    header: &vcf::Header,
    records: impl Iterator<Item = io::Result<R>>,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    emit(Entry::VariantHeader(header.clone()))?;
    for record in records {
        check_cancel(cancel)?;
        let record = vcf::variant::RecordBuf::try_from_variant_record(header, &record?)?;
        emit(Entry::Variant(record))?;
    }
    Ok(())
}
