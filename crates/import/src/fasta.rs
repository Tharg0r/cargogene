use crate::{Entry, Limits, check_cancel};
use std::{
    io::{self, BufRead},
    sync::atomic::AtomicBool,
};

#[derive(Debug)]
pub struct Record {
    pub header: String,
    pub length: u64,
}

#[derive(Default)]
enum Line {
    #[default]
    Start,
    Header(Vec<u8>),
    Sequence,
}

struct Scanner {
    records: Vec<Record>,
    line: Line,
    number: u64,
    header_bytes: usize,
    limits: Limits,
}

impl Scanner {
    fn error(&self, reason: &str) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Line {}. {reason}", self.number),
        )
    }

    fn require_sequence(&self) -> io::Result<()> {
        if self.records.last().is_some_and(|record| record.length == 0) {
            return Err(self.error("The preceding record has no sequence."));
        }
        Ok(())
    }

    fn chunk(&mut self, mut part: &[u8], emit: &mut crate::Emit) -> io::Result<()> {
        if part.is_empty() {
            return Ok(());
        }
        if matches!(self.line, Line::Start) {
            if part[0] == b'>' {
                self.require_sequence()?;
                if self.records.len() >= self.limits.records {
                    return Err(self.error("The file exceeds the record limit."));
                }
                self.line = Line::Header(Vec::new());
                part = &part[1..];
            } else {
                self.line = Line::Sequence;
            }
        }
        match &mut self.line {
            Line::Header(header) => {
                self.header_bytes += part.len();
                if header.len() + part.len() > self.limits.header_bytes
                    || self.header_bytes > self.limits.total_header_bytes
                {
                    return Err(self.error("The file exceeds the header size limit."));
                }
                header.extend_from_slice(part);
            }
            Line::Sequence => {
                let mut symbols = Vec::with_capacity(part.len());
                for &byte in part {
                    match byte {
                        b'A'..=b'Z' | b'a'..=b'z' | b'-' | b'.' | b'*' | b'?' => symbols.push(byte),
                        b' ' | b'\t' => (),
                        _ => {
                            return Err(self.error(&format!("Invalid sequence byte 0x{byte:02X}.")));
                        }
                    }
                }
                if !symbols.is_empty() {
                    if self.records.is_empty() {
                        return Err(self.error("Expected a FASTA header before the sequence."));
                    }
                    self.records.last_mut().unwrap().length += symbols.len() as u64;
                    emit(Entry::FastaSymbols(symbols))?;
                }
            }
            Line::Start => unreachable!(),
        }
        Ok(())
    }

    fn end_line(&mut self, emit: &mut crate::Emit) -> io::Result<()> {
        if let Line::Header(bytes) = std::mem::take(&mut self.line) {
            let header = String::from_utf8(bytes)
                .map_err(|_| self.error("The header must contain UTF-8 text."))?;
            if header.trim().is_empty() || header.chars().any(|c| c.is_control() && c != '\t') {
                return Err(self.error("Expected a record name in the header."));
            }
            emit(Entry::FastaHeader(header.clone()))?;
            self.records.push(Record { header, length: 0 });
        }
        self.number += 1;
        Ok(())
    }
}

pub(crate) fn scan(
    mut reader: impl BufRead,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut crate::Emit,
) -> io::Result<Vec<Record>> {
    let mut parser = Scanner {
        records: Vec::new(),
        line: Line::Start,
        number: 1,
        header_bytes: 0,
        limits,
    };
    let mut pending_cr = false;
    loop {
        check_cancel(cancel)?;
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let mut rest = buf;
        while !rest.is_empty() {
            if pending_cr {
                pending_cr = false;
                if rest[0] == b'\n' {
                    rest = &rest[1..];
                    continue;
                }
            }
            let end = rest
                .iter()
                .position(|b| matches!(b, b'\n' | b'\r'))
                .unwrap_or(rest.len());
            parser.chunk(&rest[..end], emit)?;
            rest = &rest[end..];
            if let Some((&separator, tail)) = rest.split_first() {
                parser.end_line(emit)?;
                pending_cr = separator == b'\r';
                rest = tail;
            }
        }
        let consumed = buf.len();
        reader.consume(consumed);
    }
    if !matches!(parser.line, Line::Start) {
        parser.end_line(emit)?;
    }
    parser.require_sequence()?;
    if parser.records.is_empty() {
        return Err(parser.error("The file contains no FASTA records."));
    }
    Ok(parser.records)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufReader, Read};

    fn names(input: &[u8], limits: Limits) -> io::Result<Vec<Record>> {
        scan(
            BufReader::with_capacity(1, input),
            limits,
            &AtomicBool::new(false),
            &mut |_| Ok(()),
        )
    }

    #[test]
    fn handles_split_crlf_utf8_headers_and_duplicate_names() {
        let records = names(">é\r\na c\tU\r>é\r\nN-*".as_bytes(), Limits::default()).unwrap();
        assert_eq!(records.len(), 2);
        for r in records {
            assert_eq!(r.header, "é");
            assert_eq!(r.length, 3);
        }
    }

    #[test]
    fn reports_malformed_input() {
        for (input, expected) in [
            (&b""[..], "no FASTA records"),
            (b"AC", "Line 1"),
            (b"> \nA", "Line 1"),
            (b">a\n>b", "Line 2"),
            (b">a\nNN\n$", "Line 3"),
            (b">a\n", "no sequence"),
            (b">\xff\nA", "UTF-8"),
        ] {
            assert!(
                names(input, Limits::default())
                    .unwrap_err()
                    .to_string()
                    .contains(expected)
            );
        }
    }

    #[test]
    fn enforces_limits_and_cancellation() {
        for limits in [
            Limits {
                header_bytes: 1,
                ..Limits::default()
            },
            Limits {
                records: 1,
                ..Limits::default()
            },
            Limits {
                total_header_bytes: 2,
                ..Limits::default()
            },
        ] {
            assert!(
                names(b">ab\nA\n>b\nB", limits)
                    .unwrap_err()
                    .to_string()
                    .contains("limit")
            );
        }
        assert_eq!(
            scan(
                &b">a\nA"[..],
                Limits::default(),
                &AtomicBool::new(true),
                &mut |_| Ok(())
            )
            .unwrap_err()
            .kind(),
            io::ErrorKind::Interrupted
        );
    }

    #[test]
    fn counts_an_unwrapped_sequence_in_small_chunks() {
        let length = 8 * 1024 * 1024 + 1;
        let input = (&b">long\n"[..]).chain(io::repeat(b'N').take(length));
        let records = scan(
            BufReader::with_capacity(127, input),
            Limits::default(),
            &AtomicBool::new(false),
            &mut |_| Ok(()),
        )
        .unwrap();
        assert_eq!(records[0].length, length);
    }
}
