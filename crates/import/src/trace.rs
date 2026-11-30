use std::{
    io::{self, Read},
    sync::atomic::AtomicBool,
};

use crate::{Emit, Entry, Format, Limits, check_cancel, invalid, source::Source};

#[derive(Debug)]
pub struct AbifDirectoryEntry {
    pub tag: [u8; 4],
    pub number: i32,
    pub element_type: u16,
    pub element_size: u16,
    pub elements: u32,
    pub data_size: u32,
    pub inline_or_offset: [u8; 4],
    pub handle: u32,
}

#[derive(Debug)]
pub enum AbifValue {
    Bytes(Vec<u8>),
    Characters(Vec<u8>),
    UnsignedShorts(Vec<u16>),
    Shorts(Vec<i16>),
    Longs(Vec<i32>),
    Floats(Vec<f32>),
    Doubles(Vec<f64>),
    Dates(Vec<(i16, u8, u8)>),
    Times(Vec<[u8; 4]>),
    Thumbprints(Vec<(i32, i32, u8, u8)>),
    Booleans(Vec<bool>),
    String(Vec<u8>),
    Opaque(Vec<u8>),
}

#[derive(Debug)]
pub struct ScfHeader {
    pub version: [u8; 4],
    pub samples: u32,
    pub samples_offset: u32,
    pub bases: u32,
    pub left_clip: u32,
    pub right_clip: u32,
    pub bases_offset: u32,
    pub comments_size: u32,
    pub comments_offset: u32,
    pub sample_size: u32,
    pub code_set: u32,
    pub private_size: u32,
    pub private_offset: u32,
    pub reserved: [u32; 18],
}

#[derive(Debug)]
pub struct ScfBase {
    pub peak_index: u32,
    pub probabilities: [u8; 4],
    pub symbol: u8,
    pub reserved: [u8; 3],
}

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    if source.decoded_bytes() > limits.item_bytes as u64 {
        return Err(invalid("The chromatogram exceeds the item size limit."));
    }
    let mut input = source.reader()?;
    let mut data = Vec::new();
    let mut chunk = [0; 64 * 1024];
    loop {
        check_cancel(cancel)?;
        let n = input.read(&mut chunk)?;
        if n == 0 {
            break;
        }
        data.extend_from_slice(&chunk[..n]);
    }
    match source.format {
        Format::Abif => abif(&data, cancel, emit),
        Format::Scf => scf(&data, cancel, emit),
        _ => unreachable!(),
    }
}

fn part(data: &[u8], offset: usize, length: usize) -> io::Result<&[u8]> {
    data.get(offset..)
        .and_then(|tail| tail.get(..length))
        .ok_or_else(|| invalid("A chromatogram section extends past the end of the file."))
}

fn u32_at(data: &[u8], offset: usize) -> u32 {
    u32::from_be_bytes(data[offset..offset + 4].try_into().unwrap())
}

fn abif_entry(data: &[u8]) -> AbifDirectoryEntry {
    AbifDirectoryEntry {
        tag: data[0..4].try_into().unwrap(),
        number: i32::from_be_bytes(data[4..8].try_into().unwrap()),
        element_type: u16::from_be_bytes(data[8..10].try_into().unwrap()),
        element_size: u16::from_be_bytes(data[10..12].try_into().unwrap()),
        elements: u32_at(data, 12),
        data_size: u32_at(data, 16),
        inline_or_offset: data[20..24].try_into().unwrap(),
        handle: u32_at(data, 24),
    }
}

fn abif(data: &[u8], cancel: &AtomicBool, emit: &mut Emit) -> io::Result<()> {
    let header = part(data, 0, 34)?;
    if &header[..4] != b"ABIF" {
        return Err(invalid("Missing ABIF signature."));
    }
    let version = u16::from_be_bytes(header[4..6].try_into().unwrap());
    let root = abif_entry(&header[6..]);
    let count = root.elements as usize;
    let directory_size = count
        .checked_mul(28)
        .ok_or_else(|| invalid("Invalid ABIF directory length."))?;
    let directory = part(
        data,
        u32::from_be_bytes(root.inline_or_offset) as usize,
        directory_size,
    )?;
    if (root.data_size as usize) < directory_size {
        return Err(invalid("Invalid ABIF directory length."));
    }
    emit(Entry::AbifHeader {
        version,
        directory: root,
    })?;
    for bytes in directory.chunks_exact(28) {
        check_cancel(cancel)?;
        let field = abif_entry(bytes);
        let size = field.data_size as usize;
        let bytes = if size <= 4 {
            &field.inline_or_offset[..size]
        } else {
            part(
                data,
                u32::from_be_bytes(field.inline_or_offset) as usize,
                size,
            )?
        };
        let value = abif_value(&field, bytes)?;
        emit(Entry::AbifField { field, value })?;
    }
    Ok(())
}

fn abif_value(field: &AbifDirectoryEntry, bytes: &[u8]) -> io::Result<AbifValue> {
    let width = match field.element_type {
        1 | 2 | 13 | 18 | 19 => 1,
        3 | 4 => 2,
        5 | 7 | 10 | 11 => 4,
        8 => 8,
        12 => 10,
        _ => return Ok(AbifValue::Opaque(bytes.to_vec())),
    };
    if bytes.len() % width != 0 || bytes.len() / width != field.elements as usize {
        return Err(invalid("Invalid ABIF element count."));
    }
    let chunks = bytes.chunks_exact(width);
    Ok(match field.element_type {
        1 => AbifValue::Bytes(bytes.to_vec()),
        2 => AbifValue::Characters(bytes.to_vec()),
        3 => AbifValue::UnsignedShorts(
            chunks
                .map(|b| u16::from_be_bytes(b.try_into().unwrap()))
                .collect(),
        ),
        4 => AbifValue::Shorts(
            chunks
                .map(|b| i16::from_be_bytes(b.try_into().unwrap()))
                .collect(),
        ),
        5 => AbifValue::Longs(
            chunks
                .map(|b| i32::from_be_bytes(b.try_into().unwrap()))
                .collect(),
        ),
        7 => AbifValue::Floats(
            chunks
                .map(|b| f32::from_be_bytes(b.try_into().unwrap()))
                .collect(),
        ),
        8 => AbifValue::Doubles(
            chunks
                .map(|b| f64::from_be_bytes(b.try_into().unwrap()))
                .collect(),
        ),
        10 => AbifValue::Dates(
            chunks
                .map(|b| (i16::from_be_bytes([b[0], b[1]]), b[2], b[3]))
                .collect(),
        ),
        11 => AbifValue::Times(chunks.map(|b| b.try_into().unwrap()).collect()),
        12 => AbifValue::Thumbprints(
            chunks
                .map(|b| (u32_at(b, 0) as i32, u32_at(b, 4) as i32, b[8], b[9]))
                .collect(),
        ),
        13 => AbifValue::Booleans(bytes.iter().map(|&b| b != 0).collect()),
        18 => {
            let (&length, text) = bytes
                .split_first()
                .ok_or_else(|| invalid("Missing ABIF string length."))?;
            if usize::from(length) != text.len() {
                return Err(invalid("Invalid ABIF string length."));
            }
            AbifValue::String(text.to_vec())
        }
        19 => AbifValue::String(
            bytes
                .strip_suffix(&[0])
                .ok_or_else(|| invalid("Missing ABIF string terminator."))?
                .to_vec(),
        ),
        _ => unreachable!(),
    })
}

fn scf(data: &[u8], cancel: &AtomicBool, emit: &mut Emit) -> io::Result<()> {
    let bytes = part(data, 0, 128)?;
    if &bytes[..4] != b".scf" {
        return Err(invalid("Missing SCF signature."));
    }
    let mut header = ScfHeader {
        version: bytes[36..40].try_into().unwrap(),
        samples: u32_at(bytes, 4),
        samples_offset: u32_at(bytes, 8),
        bases: u32_at(bytes, 12),
        left_clip: u32_at(bytes, 16),
        right_clip: u32_at(bytes, 20),
        bases_offset: u32_at(bytes, 24),
        comments_size: u32_at(bytes, 28),
        comments_offset: u32_at(bytes, 32),
        sample_size: u32_at(bytes, 40),
        code_set: u32_at(bytes, 44),
        private_size: u32_at(bytes, 48),
        private_offset: u32_at(bytes, 52),
        reserved: std::array::from_fn(|i| u32_at(bytes, 56 + 4 * i)),
    };
    let version: f64 = std::str::from_utf8(&header.version)
        .map_err(invalid)?
        .parse()
        .map_err(invalid)?;
    if !(1.0..4.0).contains(&version) {
        return Err(invalid("Unsupported SCF version."));
    }
    if version < 2.0 && header.sample_size == 0 {
        header.sample_size = 1;
    }
    let width = header.sample_size as usize;
    if !matches!(width, 1 | 2) {
        return Err(invalid("Invalid SCF sample size."));
    }
    let samples = header.samples as usize;
    let bases = header.bases as usize;
    let sample_bytes = part(
        data,
        header.samples_offset as usize,
        size(samples, 4 * width)?,
    )?;
    let base_bytes = part(data, header.bases_offset as usize, size(bases, 12)?)?;
    let comments = part(
        data,
        header.comments_offset as usize,
        header.comments_size as usize,
    )?;
    let private = part(
        data,
        header.private_offset as usize,
        header.private_size as usize,
    )?;
    let planar = version >= 3.0;
    emit(Entry::ScfHeader(header))?;
    for channel in 0..4 {
        let mut trace = Vec::with_capacity(samples);
        let mut delta = 0u16;
        let mut level = 0u16;
        let mask = if width == 1 { 0xff } else { u16::MAX };
        for sample in 0..samples {
            if sample % 16384 == 0 {
                check_cancel(cancel)?;
            }
            let index = if planar {
                channel * samples + sample
            } else {
                sample * 4 + channel
            };
            let offset = index * width;
            let raw = if width == 1 {
                u16::from(sample_bytes[offset])
            } else {
                u16::from_be_bytes([sample_bytes[offset], sample_bytes[offset + 1]])
            };
            let value = if planar {
                delta = delta.wrapping_add(raw) & mask;
                level = level.wrapping_add(delta) & mask;
                level
            } else {
                raw
            };
            trace.push(value);
        }
        emit(Entry::ScfTrace {
            base: b"ACGT"[channel],
            samples: trace,
        })?;
    }
    for i in 0..bases {
        if i % 16384 == 0 {
            check_cancel(cancel)?;
        }
        let base = if planar {
            ScfBase {
                peak_index: u32_at(base_bytes, i * 4),
                probabilities: std::array::from_fn(|channel| base_bytes[(4 + channel) * bases + i]),
                symbol: base_bytes[8 * bases + i],
                reserved: std::array::from_fn(|column| base_bytes[(9 + column) * bases + i]),
            }
        } else {
            let base = &base_bytes[i * 12..(i + 1) * 12];
            ScfBase {
                peak_index: u32_at(base, 0),
                probabilities: base[4..8].try_into().unwrap(),
                symbol: base[8],
                reserved: base[9..12].try_into().unwrap(),
            }
        };
        emit(Entry::ScfBase(base))?;
    }
    emit(Entry::ScfComments(comments.to_vec()))?;
    emit(Entry::ScfPrivate(private.to_vec()))
}

fn size(count: usize, width: usize) -> io::Result<usize> {
    count
        .checked_mul(width)
        .ok_or_else(|| invalid("The chromatogram section is too large."))
}
