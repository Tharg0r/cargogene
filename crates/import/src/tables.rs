use csv_core::ReadRecordResult;
use std::{
    io::{self, BufRead},
    sync::atomic::AtomicBool,
};

use crate::{Emit, Entry, Format, Limits, check_cancel, invalid, source::Source};

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let delimiter = match source.format {
        Format::Csv => b',',
        Format::Tsv => b'\t',
        _ => unreachable!(),
    };
    let mut input = source.reader()?;
    let mut parser = csv_core::ReaderBuilder::new().delimiter(delimiter).build();
    let mut scratch = [0; 8192];
    let mut ends = [0; 256];
    let mut row_bytes = Vec::new();
    let mut row = csv::ByteRecord::new();
    let mut consumed = 0usize;
    let mut field_start = 0;
    loop {
        check_cancel(cancel)?;
        let (status, read, written, fields) =
            parser.read_record(input.fill_buf()?, &mut scratch, &mut ends);
        input.consume(read);
        consumed = consumed.saturating_add(read);
        if consumed > limits.item_bytes {
            return Err(invalid("The row exceeds the item size limit."));
        }
        row_bytes.extend_from_slice(&scratch[..written]);
        for &end in &ends[..fields] {
            row.push_field(&row_bytes[field_start..end]);
            field_start = end;
        }
        match status {
            ReadRecordResult::Record => {
                emit(Entry::TableRow(std::mem::take(&mut row)))?;
                row_bytes.clear();
                consumed = 0;
                field_start = 0;
            }
            ReadRecordResult::End => return Ok(()),
            _ => (),
        }
    }
}
