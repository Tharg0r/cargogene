mod fasta;
mod format;
mod limits;
mod sequence;
mod source;

pub use fasta::Record;
pub use format::Format;
pub use limits::Limits;
pub use sequence::ReadRecord;
use source::Source;
use std::{
    fs::File,
    io,
    path::{Path, PathBuf},
    sync::atomic::{AtomicBool, Ordering},
};

#[non_exhaustive]
pub enum Entry {
    FastaHeader(String),
    FastaSymbols(Vec<u8>),
    Fastq(ReadRecord),
}

pub(crate) type Emit<'a> = dyn FnMut(Entry) -> io::Result<()> + 'a;

pub struct Document {
    pub path: PathBuf,
    pub bytes: u64,
    pub revision: [u8; 32],
    pub format: Format,
    pub records: Vec<Record>,
    pub limits: Limits,
    pub importer_version: &'static str,
    source: Source,
}

impl Document {
    pub fn visit(
        &self,
        cancel: &AtomicBool,
        mut emit: impl FnMut(Entry) -> io::Result<()>,
    ) -> io::Result<()> {
        self.scan(cancel, &mut emit).map(|_| ())
    }

    pub fn open_original(&self) -> io::Result<File> {
        self.source.original()
    }

    fn scan(&self, cancel: &AtomicBool, emit: &mut Emit) -> io::Result<Vec<Record>> {
        check_cancel(cancel)?;
        match self.format {
            Format::Fasta => return fasta::scan(self.source.reader()?, self.limits, cancel, emit),
            Format::Fastq => sequence::scan(&self.source, self.limits, cancel, emit)?,
        }
        Ok(Vec::new())
    }
}

pub fn import(path: &Path, limits: Limits, cancel: &AtomicBool) -> io::Result<Document> {
    let source = Source::open(path, limits, cancel)?;
    let mut document = Document {
        path: path.to_owned(),
        bytes: source.bytes,
        revision: source.revision,
        format: source.format,
        records: Vec::new(),
        limits,
        importer_version: env!("CARGO_PKG_VERSION"),
        source,
    };
    document.records = document.scan(cancel, &mut |_| Ok(()))?;
    check_cancel(cancel)?;
    Ok(document)
}

pub(crate) fn invalid(error: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error.to_string())
}

pub(crate) fn check_cancel(cancel: &AtomicBool) -> io::Result<()> {
    if cancel.load(Ordering::Relaxed) {
        return Err(io::Error::new(
            io::ErrorKind::Interrupted,
            "Import canceled.",
        ));
    }
    Ok(())
}
