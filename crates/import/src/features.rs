use noodles::{
    gff::{
        self,
        feature::record::{Attributes, Phase, Record, Strand},
    },
    gtf,
};
use std::{io, ops::Range, sync::atomic::AtomicBool};

use crate::{Emit, Entry, Format, Limits, check_cancel, invalid, sequence::line, source::Source};

#[derive(Debug)]
pub struct Feature {
    pub reference: Vec<u8>,
    pub source: Vec<u8>,
    pub kind: Vec<u8>,
    pub range: Range<u64>,
    pub score: Option<f32>,
    pub strand: Strand,
    pub phase: Option<Phase>,
    pub attributes: Vec<Attribute>,
    pub comment: Option<Vec<u8>>,
}

#[derive(Debug)]
pub struct Attribute {
    pub key: Vec<u8>,
    pub values: Vec<Vec<u8>>,
}

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let mut input = source.reader()?;
    let mut buffer = Vec::new();
    while line(&mut input, &mut buffer, limits.item_bytes)? {
        check_cancel(cancel)?;
        if buffer.trim_ascii().is_empty() {
            continue;
        }
        if source.format == Format::Gff3 {
            let mut line = gff::Line::default();
            gff::io::Reader::new(&buffer[..]).read_line(&mut line)?;
            if let Some(directive) = line.as_directive() {
                let directive = gff::DirectiveBuf::from(directive);
                let starts_fasta = directive.key() == gff::directive_buf::key::FASTA;
                emit(Entry::FeatureDirective(directive))?;
                if starts_fasta {
                    crate::fasta::scan(input, limits, cancel, emit)?;
                    break;
                }
            } else if let Some(comment) = line.as_comment() {
                emit(Entry::FeatureComment(comment.to_vec()))?;
            } else if let Some(record) = line.as_record() {
                let record = record?;
                emit(Entry::Feature(feature(
                    &record,
                    &record.attributes(),
                    None,
                )?))?;
            }
        } else if let Some(comment) = buffer.strip_prefix(b"#") {
            emit(Entry::FeatureComment(comment.to_vec()))?;
        } else {
            let (fields, comment) = split_gtf_comment(&buffer);
            let mut line = gtf::Line::default();
            gtf::io::Reader::new(fields).read_line(&mut line)?;
            let record = line
                .as_record()
                .ok_or_else(|| invalid("Expected a GTF feature."))??;
            let attributes = record.attributes()?;
            emit(Entry::Feature(feature(&record, &attributes, comment)?))?;
        }
    }
    Ok(())
}

fn feature(
    record: &impl Record,
    attributes: &dyn Attributes,
    comment: Option<&[u8]>,
) -> io::Result<Feature> {
    let start = usize::from(record.feature_start()?) as u64 - 1;
    let end = usize::from(record.feature_end()?) as u64;
    if end <= start {
        return Err(invalid("The feature end precedes its start."));
    }
    let mut decoded = Vec::new();
    for field in attributes.iter() {
        let (key, value) = field?;
        let values = value
            .iter()
            .map(|result| result.map(|bytes| bytes.to_vec()))
            .collect::<io::Result<_>>()?;
        decoded.push(Attribute {
            key: key.to_vec(),
            values,
        });
    }
    Ok(Feature {
        reference: record.reference_sequence_name().to_vec(),
        source: record.source().to_vec(),
        kind: record.ty().to_vec(),
        range: start..end,
        score: record.score().transpose()?,
        strand: record.strand()?,
        phase: record.phase().transpose()?,
        attributes: decoded,
        comment: comment.map(<[u8]>::to_vec),
    })
}

fn split_gtf_comment(buffer: &[u8]) -> (&[u8], Option<&[u8]>) {
    let mut tabs = 0;
    let mut quoted = false;
    let mut escaped = false;
    for (i, byte) in buffer.iter().copied().enumerate() {
        if tabs < 8 {
            tabs += usize::from(byte == b'\t');
            continue;
        }
        if escaped {
            escaped = false;
            continue;
        }
        match byte {
            b'\\' if quoted => escaped = true,
            b'"' => quoted = !quoted,
            b'#' if !quoted => return (buffer[..i].trim_ascii_end(), Some(&buffer[i + 1..])),
            _ => (),
        }
    }
    (buffer, None)
}
