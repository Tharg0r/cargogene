use noodles::{bam, bcf, cram, fasta, sam, vcf};
use std::{io, sync::atomic::AtomicBool};

use crate::{Emit, Entry, Format, check_cancel, source::Source};

pub(crate) fn scan(
    source: &Source,
    cancel: &AtomicBool,
    reference: Option<&Source>,
    index: Option<&fasta::fai::Index>,
    emit: &mut Emit,
) -> io::Result<()> {
    let input = source.reader()?;
    match source.format {
        Format::Sam => {
            let mut reader = sam::io::Reader::new(input);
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
            let mut reader = vcf::io::Reader::new(input);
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
