use calamine::{Ods, Reader, Sheets, Xls, Xlsb, Xlsx};
use csv_core::ReadRecordResult;
use std::{
    io::{self, BufRead},
    sync::atomic::AtomicBool,
};

use crate::package::{self, WorkbookKind};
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
        Format::Workbook => return workbook(source, limits, cancel, emit),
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

fn workbook(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    if source.decoded_bytes() > limits.item_bytes as u64 {
        return Err(invalid("The workbook exceeds the item size limit."));
    }
    let mut book = match package::inspect(source, limits, cancel, emit)? {
        WorkbookKind::Xlsx => Sheets::Xlsx(Xlsx::new(source.reader()?).map_err(invalid)?),
        WorkbookKind::Xlsb => Sheets::Xlsb(Xlsb::new(source.reader()?).map_err(invalid)?),
        WorkbookKind::Ods => Sheets::Ods(Ods::new(source.reader()?).map_err(invalid)?),
        WorkbookKind::Xls => Sheets::Xls(Xls::new(source.reader()?).map_err(invalid)?),
    };
    emit(Entry::WorkbookProperties(
        book.workbook_properties().map_err(invalid)?,
    ))?;
    let pictures = book.pictures_with_metadata();
    if pictures.is_empty() {
        for (extension, data) in book.pictures().into_iter().flatten() {
            check_cancel(cancel)?;
            emit(Entry::WorkbookImage { extension, data })?;
        }
    } else {
        for picture in pictures {
            check_cancel(cancel)?;
            emit(Entry::WorkbookPicture(picture))?;
        }
    }
    if let Sheets::Xlsx(book) = &mut book {
        book.load_tables().map_err(invalid)?;
    }
    emit(Entry::DefinedNames(book.defined_names().to_vec()))?;
    if let Some(project) = book.vba_project().map_err(invalid)? {
        emit(Entry::WorkbookMacros(project))?;
    }
    for sheet in book.sheets_metadata().to_vec() {
        check_cancel(cancel)?;
        let name = sheet.name.clone();
        let worksheet = matches!(
            sheet.typ,
            calamine::SheetType::WorkSheet | calamine::SheetType::MacroSheet
        );
        emit(Entry::Sheet(sheet))?;
        if !worksheet {
            continue;
        }
        match &mut book {
            Sheets::Xlsx(book) => {
                let merged = book.merge_cells_by_sheet_name(&name).map_err(invalid)?;
                emit(Entry::SheetMerges(merged))?;
                let hyperlinks = book.hyperlinks_by_sheet_name(&name).map_err(invalid)?;
                emit(Entry::SheetHyperlinks(hyperlinks))?;
                let tables = book
                    .table_names_in_sheet(&name)
                    .into_iter()
                    .cloned()
                    .collect();
                emit(Entry::SheetTableNames(tables))?;
                emit(Entry::SheetStyles(
                    book.worksheet_style(&name).map_err(invalid)?,
                ))?;
                let mut cells = book.worksheet_cells_reader(&name).map_err(invalid)?;
                while let Some(cell) = cells.next_cell_with_formula_metadata().map_err(invalid)? {
                    check_cancel(cancel)?;
                    emit(Entry::WorkbookCell {
                        position: cell.pos,
                        value: cell.value.into(),
                        formula: cell.formula,
                    })?;
                }
            }
            Sheets::Xlsb(book) => {
                let mut cells = book.worksheet_cells_reader(&name).map_err(invalid)?;
                while let Some(cell) = cells.next_cell().map_err(invalid)? {
                    check_cancel(cancel)?;
                    emit(Entry::WorkbookCell {
                        position: cell.get_position(),
                        value: cell.get_value().clone().into(),
                        formula: None,
                    })?;
                }
                drop(cells);
                let mut cells = book.worksheet_cells_reader(&name).map_err(invalid)?;
                while let Some(cell) = cells.next_formula().map_err(invalid)? {
                    check_cancel(cancel)?;
                    emit(Entry::WorkbookFormula(cell))?;
                }
            }
            Sheets::Xls(book) => {
                emit(Entry::SheetMerges(
                    book.merge_cells_by_sheet_name(&name).map_err(invalid)?,
                ))?;
                emit(Entry::SheetValues(
                    book.worksheet_range(&name).map_err(invalid)?,
                ))?;
                emit(Entry::SheetFormulas(
                    book.worksheet_formula(&name).map_err(invalid)?,
                ))?;
            }
            _ => {
                emit(Entry::SheetValues(
                    book.worksheet_range(&name).map_err(invalid)?,
                ))?;
                emit(Entry::SheetFormulas(
                    book.worksheet_formula(&name).map_err(invalid)?,
                ))?;
            }
        }
    }
    Ok(())
}
