use noodles::{bam, sam};
use std::{
    io::{self, BufRead, Read},
    mem::size_of,
    sync::atomic::AtomicBool,
};

use crate::{Emit, Limits, check_cancel, invalid};

const HEADER_LIMIT: &str = "The BAM header exceeds the header size limit.";
const FIELD_BYTES: usize = size_of::<u32>();

pub(super) fn scan(
    mut input: impl BufRead,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let header = read_header(&mut input, limits, cancel)?;
    let records = std::iter::from_fn(|| read_record(&mut input, limits, cancel).transpose());
    super::alignments(&header, records, cancel, emit)
}

fn read_header(
    input: &mut impl Read,
    limits: Limits,
    cancel: &AtomicBool,
) -> io::Result<sam::Header> {
    let magic = read_field(input)?;
    if &magic != b"BAM\x01" {
        return Err(invalid("Invalid BAM signature."));
    }

    // Keep the checked header bytes for the Noodles parser.
    let mut header = Vec::from(magic);
    let text_size = append_field(input, &mut header)?;
    let mut remaining = limits.total_header_bytes;
    reserve_header_bytes(&mut remaining, text_size)?;
    let text = append_bytes(input, &mut header, text_size)?;
    for line in text.split_inclusive(|&byte| byte == b'\n') {
        check_cancel(cancel)?;
        if line.starts_with(b"\0") {
            break;
        }
        let content = line
            .strip_suffix(b"\n")
            .map_or(line, |line| line.strip_suffix(b"\r").unwrap_or(line));
        if content.len() > limits.header_bytes {
            return Err(invalid(HEADER_LIMIT));
        }
    }

    let count = append_field(input, &mut header)?;
    // Each reference needs two size fields and a name with a NUL terminator.
    let min_reference_bytes = 2 * FIELD_BYTES + 1;
    if count > limits.records || count > remaining / min_reference_bytes {
        return Err(invalid(HEADER_LIMIT));
    }
    for _ in 0..count {
        check_cancel(cancel)?;
        reserve_header_bytes(&mut remaining, 2 * FIELD_BYTES)?;
        let name_size = append_field(input, &mut header)?;
        if name_size == 0 {
            return Err(invalid("Invalid BAM reference name size."));
        }
        if name_size - 1 > limits.header_bytes {
            return Err(invalid(HEADER_LIMIT));
        }
        reserve_header_bytes(&mut remaining, name_size)?;
        append_bytes(input, &mut header, name_size)?;
        append_field(input, &mut header)?;
    }

    bam::io::Reader::from(header.as_slice()).read_header()
}

fn reserve_header_bytes(remaining: &mut usize, bytes: usize) -> io::Result<()> {
    *remaining = remaining
        .checked_sub(bytes)
        .ok_or_else(|| invalid(HEADER_LIMIT))?;
    Ok(())
}

fn append_bytes<'a>(
    input: &mut impl Read,
    buffer: &'a mut Vec<u8>,
    size: usize,
) -> io::Result<&'a [u8]> {
    let start = buffer.len();
    input.take(size as u64).read_to_end(buffer)?;
    if buffer.len() - start != size {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    Ok(&buffer[start..])
}

fn append_field(input: &mut impl Read, buffer: &mut Vec<u8>) -> io::Result<usize> {
    let field = read_field(input)?;
    buffer.extend_from_slice(&field);
    Ok(u32::from_le_bytes(field) as usize)
}

fn read_field(input: &mut impl Read) -> io::Result<[u8; FIELD_BYTES]> {
    let mut field = [0; FIELD_BYTES];
    input.read_exact(&mut field)?;
    Ok(field)
}

fn read_record(
    input: &mut impl BufRead,
    limits: Limits,
    cancel: &AtomicBool,
) -> io::Result<Option<bam::Record>> {
    check_cancel(cancel)?;
    if input.fill_buf()?.is_empty() {
        return Ok(None);
    }

    let size = read_field(input)?;
    if u32::from_le_bytes(size) as usize > limits.item_bytes {
        return Err(invalid("The BAM record exceeds the item size limit."));
    }
    let mut reader = bam::io::Reader::from(size.as_slice().chain(input));
    let mut record = bam::Record::default();
    let length = reader.read_record(&mut record)?;
    if length == 0 {
        return Err(invalid("Invalid BAM record size."));
    }
    Ok(Some(record))
}
