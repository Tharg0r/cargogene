use bigtools::{BigWigRead, ZoomRecord};
use std::{io, ops::Range, sync::atomic::AtomicBool};

use crate::{Emit, Entry, Format, Limits, check_cancel, invalid, sequence::line, source::Source};

#[derive(Debug)]
pub struct BedRecord {
    pub reference: String,
    pub range: Range<u64>,
    pub name: Option<String>,
    pub score: Option<u16>,
    pub strand: Option<char>,
    pub thick_start: Option<u64>,
    pub thick_end: Option<u64>,
    pub rgb: Option<String>,
    pub block_count: Option<usize>,
    pub block_sizes: Option<Vec<u64>>,
    pub block_starts: Option<Vec<u64>>,
    pub extra_columns: Vec<String>,
}

#[derive(Debug)]
pub struct Coverage {
    pub reference: String,
    pub range: Range<u64>,
    pub value: f64,
}

#[derive(Debug)]
pub struct CoverageZoom {
    pub reference: String,
    pub reduction: u32,
    pub record: ZoomRecord,
}

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    if source.format == Format::BigWig {
        return bigwig(source, cancel, emit);
    }
    let mut input = source.reader()?;
    let mut buffer = Vec::new();
    let mut wig = None;
    while line(&mut input, &mut buffer, limits.item_bytes)? {
        check_cancel(cancel)?;
        let text = std::str::from_utf8(&buffer).map_err(invalid)?;
        let trimmed = text.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || matches!(
                trimmed.split_ascii_whitespace().next(),
                Some("track" | "browser")
            )
        {
            emit(Entry::TrackDirective(text.to_owned()))?;
            continue;
        }
        match source.format {
            Format::Bed => emit(Entry::Bed(bed(text)?))?,
            Format::BedGraph => {
                let mut fields = trimmed.split_ascii_whitespace();
                let reference = next(&mut fields)?.to_owned();
                let range = interval(next(&mut fields)?, next(&mut fields)?)?;
                let value = number(next(&mut fields)?)?;
                if fields.next().is_some() {
                    return Err(invalid("Expected four bedGraph columns."));
                }
                emit(Entry::Coverage(Coverage {
                    reference,
                    range,
                    value,
                }))?;
            }
            Format::Wig
                if matches!(
                    trimmed.split_ascii_whitespace().next(),
                    Some("variableStep" | "fixedStep")
                ) =>
            {
                wig = Some(WigBlock::parse(trimmed)?);
                emit(Entry::TrackDirective(text.to_owned()))?;
            }
            Format::Wig => {
                let block = wig
                    .as_mut()
                    .ok_or_else(|| invalid("Missing WIG step declaration."))?;
                emit(Entry::Coverage(block.value(trimmed)?))?;
            }
            _ => unreachable!(),
        }
    }
    Ok(())
}

fn next<'a>(fields: &mut impl Iterator<Item = &'a str>) -> io::Result<&'a str> {
    fields
        .next()
        .ok_or_else(|| invalid("Missing interval field."))
}

fn number<T: std::str::FromStr>(text: &str) -> io::Result<T>
where
    T::Err: std::fmt::Display,
{
    text.parse().map_err(invalid)
}

fn interval(start: &str, end: &str) -> io::Result<Range<u64>> {
    let range = number(start)?..number(end)?;
    if range.start > range.end {
        return Err(invalid("The interval end precedes its start."));
    }
    Ok(range)
}

fn numbers(text: &str) -> io::Result<Vec<u64>> {
    if text.is_empty() {
        return Ok(Vec::new());
    }
    text.strip_suffix(',')
        .unwrap_or(text)
        .split(',')
        .map(number)
        .collect()
}

fn bed(text: &str) -> io::Result<BedRecord> {
    let mut fields: Box<dyn Iterator<Item = &str>> = if text.contains('\t') {
        Box::new(text.split('\t'))
    } else {
        Box::new(text.split_ascii_whitespace())
    };
    let reference = next(&mut fields)?.to_owned();
    if reference.is_empty() {
        return Err(invalid("Missing BED reference name."));
    }
    let range = interval(next(&mut fields)?, next(&mut fields)?)?;
    let name = fields.next().map(str::to_owned);
    let score = fields.next().map(number).transpose()?;
    let strand = fields
        .next()
        .map(|value| match value {
            "+" => Ok('+'),
            "-" => Ok('-'),
            "." => Ok('.'),
            _ => Err(invalid("Invalid BED strand.")),
        })
        .transpose()?;
    let thick_start = fields.next().map(number).transpose()?;
    let thick_end = fields.next().map(number).transpose()?;
    if thick_start
        .zip(thick_end)
        .is_some_and(|(start, end)| start > end)
    {
        return Err(invalid("The thick interval end precedes its start."));
    }
    let rgb = fields.next().map(str::to_owned);
    let block_count = fields.next().map(number).transpose()?;
    let block_sizes = fields.next().map(numbers).transpose()?;
    let block_starts = fields.next().map(numbers).transpose()?;
    for blocks in [&block_sizes, &block_starts].into_iter().flatten() {
        if Some(blocks.len()) != block_count {
            return Err(invalid(
                "The BED block count does not match the number of blocks.",
            ));
        }
    }
    Ok(BedRecord {
        reference,
        range,
        name,
        score,
        strand,
        thick_start,
        thick_end,
        rgb,
        block_count,
        block_sizes,
        block_starts,
        extra_columns: fields.map(str::to_owned).collect(),
    })
}

struct WigBlock {
    reference: String,
    span: u64,
    next: u64,
    step: Option<u64>,
}

impl WigBlock {
    fn parse(text: &str) -> io::Result<Self> {
        let mut fields = text.split_ascii_whitespace();
        let fixed = fields.next() == Some("fixedStep");
        let mut reference = None;
        let mut span = 1;
        let mut start = None;
        let mut step = None;
        for field in fields {
            let (key, value) = field
                .split_once('=')
                .ok_or_else(|| invalid("Invalid WIG parameter."))?;
            match key {
                "chrom" => reference = Some(value.to_owned()),
                "span" => span = number(value)?,
                "start" if fixed => start = Some(number(value)?),
                "step" if fixed => step = Some(number(value)?),
                _ => return Err(invalid("Unknown WIG parameter.")),
            }
        }
        if span == 0 || (fixed && (start.unwrap_or(0) == 0 || step.unwrap_or(0) == 0)) {
            return Err(invalid("WIG start, span, and step must be positive."));
        }
        Ok(Self {
            reference: reference.ok_or_else(|| invalid("Missing WIG reference name."))?,
            span,
            next: start.unwrap_or(0),
            step,
        })
    }

    fn value(&mut self, text: &str) -> io::Result<Coverage> {
        let mut fields = text.split_ascii_whitespace();
        let position = if let Some(step) = self.step {
            let position = self.next;
            self.next = self
                .next
                .checked_add(step)
                .ok_or_else(|| invalid("WIG position overflow."))?;
            position
        } else {
            number(next(&mut fields)?)?
        };
        let value = number(next(&mut fields)?)?;
        if fields.next().is_some() {
            return Err(invalid("Unexpected WIG data column."));
        }
        let start = position
            .checked_sub(1)
            .ok_or_else(|| invalid("WIG positions must be positive."))?;
        let end = start
            .checked_add(self.span)
            .ok_or_else(|| invalid("WIG interval overflow."))?;
        Ok(Coverage {
            reference: self.reference.clone(),
            range: start..end,
            value,
        })
    }
}

fn bigwig(source: &Source, cancel: &AtomicBool, emit: &mut Emit) -> io::Result<()> {
    let mut reader = BigWigRead::open(source.reader()?).map_err(invalid)?;
    let info = reader.info().clone();
    let references = info.chrom_info.clone();
    let zooms = info.zoom_headers.clone();
    emit(Entry::BigWigInfo(info))?;
    emit(Entry::BigWigSummary(reader.get_summary()?))?;
    for reference in references {
        check_cancel(cancel)?;
        for result in reader
            .get_interval(&reference.name, 0, reference.length)
            .map_err(invalid)?
        {
            check_cancel(cancel)?;
            let value = result.map_err(invalid)?;
            emit(Entry::Coverage(Coverage {
                reference: reference.name.clone(),
                range: u64::from(value.start)..u64::from(value.end),
                value: f64::from(value.value),
            }))?;
        }
        for zoom in &zooms {
            for result in reader
                .get_zoom_interval(&reference.name, 0, reference.length, zoom.reduction_level)
                .map_err(invalid)?
            {
                check_cancel(cancel)?;
                emit(Entry::CoverageZoom(CoverageZoom {
                    reference: reference.name.clone(),
                    reduction: zoom.reduction_level,
                    record: result.map_err(invalid)?,
                }))?;
            }
        }
    }
    Ok(())
}
