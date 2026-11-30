use noodles::{bam, sam};
use std::{io, sync::atomic::AtomicBool};

use crate::{Emit, Entry, Format, check_cancel, source::Source};

pub(crate) fn scan(source: &Source, cancel: &AtomicBool, emit: &mut Emit) -> io::Result<()> {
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
