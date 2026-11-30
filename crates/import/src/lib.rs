mod fasta;
mod format;
mod index;
mod limits;
mod sequence;
mod source;
mod tables;

pub use fasta::Record;
pub use format::Format;
pub use index::IndexRecord;
pub use limits::Limits;
pub use sequence::{
    Annotation, FlatHeader, FlatRecord, FlatSection, Qualifier, ReadRecord, Topology,
};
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
    AnnotatedHeader(FlatHeader),
    AnnotatedSymbols(Vec<u8>),
    AnnotatedSequence(FlatRecord),
    TableRow(csv::ByteRecord),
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
    pub index_revision: Option<[u8; 32]>,
    sequence_index: Option<index::SequenceIndex>,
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

    pub fn sequence_index(&self) -> Option<impl Iterator<Item = &IndexRecord>> {
        self.sequence_index
            .as_ref()
            .map(index::SequenceIndex::entries)
    }

    pub fn read_indexed_sequence(
        &self,
        name: &[u8],
        range: std::ops::Range<u64>,
        cancel: &AtomicBool,
    ) -> io::Result<Vec<u8>> {
        self.read_indexed(name, range, false, cancel)
    }

    pub fn read_indexed_quality(
        &self,
        name: &[u8],
        range: std::ops::Range<u64>,
        cancel: &AtomicBool,
    ) -> io::Result<Vec<u8>> {
        self.read_indexed(name, range, true, cancel)
    }

    fn read_indexed(
        &self,
        name: &[u8],
        range: std::ops::Range<u64>,
        quality: bool,
        cancel: &AtomicBool,
    ) -> io::Result<Vec<u8>> {
        self.sequence_index
            .as_ref()
            .ok_or_else(|| invalid("The file has no sequence index."))?
            .read(&self.source, name, range, quality, self.limits, cancel)
    }

    pub fn open_original(&self) -> io::Result<File> {
        self.source.original()
    }

    fn scan(&self, cancel: &AtomicBool, emit: &mut Emit) -> io::Result<Vec<Record>> {
        check_cancel(cancel)?;
        match self.format {
            Format::Fasta => return fasta::scan(self.source.reader()?, self.limits, cancel, emit),
            Format::Fastq | Format::GenBank | Format::Embl => {
                sequence::scan(&self.source, self.limits, cancel, emit)?
            }
            Format::Csv | Format::Tsv => tables::scan(&self.source, self.limits, cancel, emit)?,
        }
        Ok(Vec::new())
    }
}

pub fn import(path: &Path, limits: Limits, cancel: &AtomicBool) -> io::Result<Document> {
    let source = Source::open(path, limits, cancel)?;
    let sidecar = index::companion(path);
    let sequence_index =
        if matches!(source.format, Format::Fasta | Format::Fastq) && sidecar.try_exists()? {
            Some(index::SequenceIndex::open(
                &sidecar, &source, limits, cancel,
            )?)
        } else {
            None
        };
    let mut document = Document {
        path: path.to_owned(),
        bytes: source.bytes,
        revision: source.revision,
        format: source.format,
        records: Vec::new(),
        limits,
        importer_version: env!("CARGO_PKG_VERSION"),
        index_revision: sequence_index.as_ref().map(|index| index.revision),
        sequence_index,
        source,
    };
    document.records = document.scan(cancel, &mut |_| Ok(()))?;
    if document.format == Format::Fasta {
        if let Some(index) = &document.sequence_index {
            index.verify_symbols(&document.records)?;
        }
    }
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
