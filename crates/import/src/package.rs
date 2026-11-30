use quick_xml::{Reader, events::Event};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    sync::atomic::AtomicBool,
};
use zip::ZipArchive;

use crate::{Emit, Entry, Format, Limits, check_cancel, invalid, source::Source};

#[derive(Clone, Debug)]
pub struct WorkbookPart {
    pub name: String,
    pub bytes: u64,
    pub compressed_bytes: u64,
    pub directory: bool,
}

pub(crate) enum WorkbookKind {
    Xls,
    Xlsx,
    Xlsb,
    Ods,
}

pub(crate) fn inspect(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<WorkbookKind> {
    let mut input = source.reader()?;
    if input
        .fill_buf()?
        .starts_with(&[0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1])
    {
        return Ok(WorkbookKind::Xls);
    }
    let mut archive = ZipArchive::new(input).map_err(invalid)?;
    let mut expanded = 0u64;
    if archive.len() > limits.records {
        return Err(invalid("The workbook contains too many parts."));
    }
    let mut xlsx = false;
    let mut xlsb = false;
    let mut ods = false;
    for index in 0..archive.len() {
        check_cancel(cancel)?;
        let part = archive.by_index_raw(index).map_err(invalid)?;
        let bytes = part.size();
        expanded = expanded
            .checked_add(bytes)
            .filter(|&total| total <= limits.source_bytes)
            .ok_or_else(|| invalid("The expanded workbook exceeds the source size limit."))?;
        if bytes > limits.item_bytes as u64 {
            return Err(invalid("A workbook part exceeds the item size limit."));
        }
        let name = part.name().map_err(invalid)?;
        xlsx |= name.eq_ignore_ascii_case("xl/workbook.xml");
        xlsb |= name.eq_ignore_ascii_case("xl/workbook.bin");
        ods |= name.eq_ignore_ascii_case("content.xml");
        emit(Entry::WorkbookPart(WorkbookPart {
            name: name.into_owned(),
            bytes,
            compressed_bytes: part.compressed_size(),
            directory: part.is_dir(),
        }))?;
    }
    match (xlsx, xlsb, ods) {
        (true, false, false) => Ok(WorkbookKind::Xlsx),
        (false, true, false) => Ok(WorkbookKind::Xlsb),
        (false, false, true) => Ok(WorkbookKind::Ods),
        _ => Err(invalid("Expected one supported workbook in the archive.")),
    }
}

fn archive(source: &Source) -> io::Result<ZipArchive<BufReader<File>>> {
    if source.format != Format::Workbook {
        return Err(invalid("Select a spreadsheet."));
    }
    ZipArchive::new(source.reader()?).map_err(invalid)
}

pub(crate) fn read_part(
    source: &Source,
    name: &str,
    limits: Limits,
    cancel: &AtomicBool,
) -> io::Result<Vec<u8>> {
    check_cancel(cancel)?;
    let mut archive = archive(source)?;
    let mut part = archive.by_name(name).map_err(invalid)?;
    let mut buffer = [0; 64 * 1024];
    let mut result = Vec::new();
    loop {
        check_cancel(cancel)?;
        let length = part.read(&mut buffer)?;
        if length == 0 {
            return Ok(result);
        }
        if length > limits.item_bytes.saturating_sub(result.len()) {
            return Err(invalid("The workbook part exceeds the item size limit."));
        }
        result.extend_from_slice(&buffer[..length]);
    }
}

pub(crate) fn visit_xml(
    source: &Source,
    name: &str,
    limits: Limits,
    cancel: &AtomicBool,
    mut visit: impl FnMut(Event<'_>) -> io::Result<()>,
) -> io::Result<()> {
    check_cancel(cancel)?;
    let mut archive = archive(source)?;
    let part = archive.by_name(name).map_err(invalid)?;
    let mut reader = Reader::from_reader(BufReader::new(
        part.take(limits.item_bytes.saturating_add(1) as u64),
    ));
    reader.config_mut().check_comments = true;
    let mut buffer = Vec::new();
    loop {
        check_cancel(cancel)?;
        let event = reader.read_event_into(&mut buffer).map_err(invalid)?;
        if reader.buffer_position() > limits.item_bytes as u64 {
            return Err(invalid("The workbook part exceeds the item size limit."));
        }
        if matches!(event, Event::Eof) {
            return Ok(());
        }
        visit(event)?;
        buffer.clear();
    }
}
