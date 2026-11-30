use flate2::read::MultiGzDecoder;
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{self, BufReader, Read, Write},
    path::Path,
    sync::atomic::AtomicBool,
};
use tempfile::NamedTempFile;

use crate::{Format, Limits, check_cancel, invalid};

pub(crate) struct Source {
    raw: NamedTempFile,
    decoded: Option<NamedTempFile>,
    decoded_bytes: u64,
    gzip: bool,
    pub format: Format,
    pub bytes: u64,
    pub revision: [u8; 32],
}

impl Source {
    pub fn open(path: &Path, limits: Limits, cancel: &AtomicBool) -> io::Result<Self> {
        check_cancel(cancel)?;
        if !std::fs::metadata(path)?.is_file() {
            return Err(invalid("Select a regular file."));
        }
        let file = File::open(path)?;
        if !file.metadata()?.is_file() {
            return Err(invalid("Select a regular file."));
        }
        let mut raw = NamedTempFile::new()?;
        let mut hash = Sha256::new();
        let bytes = copy(file, &mut raw, limits.source_bytes, cancel, |chunk| {
            hash.update(chunk)
        })?;
        let revision = hash.finalize().into();
        let mut prefix = Vec::new();
        raw.reopen()?.take(4096).read_to_end(&mut prefix)?;
        let compressed = prefix.starts_with(&[0x1f, 0x8b]);
        if compressed {
            prefix.clear();
            MultiGzDecoder::new(raw.reopen()?)
                .take(4096)
                .read_to_end(&mut prefix)?;
        }
        let format =
            Format::detect(path, &prefix).ok_or_else(|| invalid("Unknown file format."))?;
        let (decoded, decoded_bytes) = if compressed && !matches!(format, Format::Bam | Format::Bcf)
        {
            let mut output = NamedTempFile::new()?;
            let length = copy(
                MultiGzDecoder::new(BufReader::new(raw.reopen()?)),
                &mut output,
                limits.source_bytes,
                cancel,
                |_| {},
            )?;
            (Some(output), length)
        } else {
            (None, bytes)
        };
        Ok(Self {
            raw,
            decoded,
            decoded_bytes,
            gzip: compressed,
            bytes,
            revision,
            format,
        })
    }

    pub fn reader(&self) -> io::Result<BufReader<File>> {
        Ok(BufReader::with_capacity(
            64 * 1024,
            self.decoded.as_ref().unwrap_or(&self.raw).reopen()?,
        ))
    }

    pub fn is_gzip(&self) -> bool {
        self.gzip
    }

    pub fn decoded_bytes(&self) -> u64 {
        self.decoded_bytes
    }

    pub fn original(&self) -> io::Result<File> {
        File::open(self.raw.path())
    }
}

fn copy(
    mut reader: impl Read,
    mut output: impl Write,
    limit: u64,
    cancel: &AtomicBool,
    mut on_chunk: impl FnMut(&[u8]),
) -> io::Result<u64> {
    let mut buffer = [0; 64 * 1024];
    let mut bytes = 0;
    loop {
        check_cancel(cancel)?;
        let length = reader.read(&mut buffer)?;
        if length == 0 {
            return Ok(bytes);
        }
        bytes += length as u64;
        if bytes > limit {
            return Err(invalid("The file exceeds the source size limit."));
        }
        let chunk = &buffer[..length];
        output.write_all(chunk)?;
        on_chunk(chunk);
    }
}
