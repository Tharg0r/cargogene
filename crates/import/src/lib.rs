mod coverage;
mod fasta;
mod features;
mod format;
mod genomics;
mod index;
mod limits;
mod package;
mod phylogeny;
mod sequence;
mod source;
mod tables;
mod trace;

pub use coverage::{BedRecord, Coverage, CoverageZoom};
pub use fasta::Record;
pub use features::{Attribute, Feature};
pub use format::Format;
pub use index::IndexRecord;
pub use limits::Limits;
use noodles::{cram, fasta as indexed_fasta, gff, sam, vcf};
pub use package::WorkbookPart;
pub use phylogeny::{NexusTranslation, Node, Statement, Token, Tree};
pub use sequence::{
    Annotation, FlatHeader, FlatRecord, FlatSection, Molecule, Qualifier, ReadRecord, Topology,
};
use source::Source;
use std::{
    fs::File,
    io,
    path::{Path, PathBuf},
    sync::atomic::{AtomicBool, Ordering},
};
pub use trace::{AbifDirectoryEntry, AbifValue, ScfBase, ScfHeader};

#[non_exhaustive]
pub enum Entry {
    FastaHeader(String),
    FastaSymbols(Vec<u8>),
    Fastq(ReadRecord),
    AnnotatedHeader(FlatHeader),
    AnnotatedSymbols(Vec<u8>),
    AnnotatedSequence(FlatRecord),
    TableRow(csv::ByteRecord),
    WorkbookPart(WorkbookPart),
    WorkbookProperties(calamine::WorkbookProperties),
    WorkbookPicture(calamine::Picture),
    WorkbookImage {
        extension: String,
        data: Vec<u8>,
    },
    WorkbookFormula(calamine::Cell<String>),
    WorkbookCell {
        position: (u32, u32),
        value: calamine::Data,
        formula: Option<calamine::XlsxFormulaMetadata>,
    },
    DefinedNames(Vec<(String, String)>),
    WorkbookMacros(calamine::vba::VbaProject),
    Sheet(calamine::Sheet),
    SheetHyperlinks(Vec<calamine::Hyperlink>),
    SheetMerges(Vec<calamine::Dimensions>),
    SheetStyles(calamine::StyleRange),
    SheetTableNames(Vec<String>),
    SheetValues(calamine::Range<calamine::Data>),
    SheetFormulas(calamine::Range<String>),
    AlignmentHeader(sam::Header),
    CramDefinition(cram::FileDefinition),
    Alignment(sam::alignment::RecordBuf),
    VariantHeader(vcf::Header),
    Variant(vcf::variant::RecordBuf),
    Feature(Feature),
    FeatureDirective(gff::DirectiveBuf),
    FeatureComment(Vec<u8>),
    TrackDirective(String),
    Bed(BedRecord),
    Coverage(Coverage),
    CoverageZoom(CoverageZoom),
    BigWigInfo(bigtools::BBIFileInfo),
    BigWigSummary(bigtools::Summary),
    AbifHeader {
        version: u16,
        directory: AbifDirectoryEntry,
    },
    AbifField {
        field: AbifDirectoryEntry,
        value: AbifValue,
    },
    ScfHeader(ScfHeader),
    ScfTrace {
        base: u8,
        samples: Vec<u16>,
    },
    ScfBase(ScfBase),
    ScfComments(Vec<u8>),
    ScfPrivate(Vec<u8>),
    Tree(Tree),
    TreeStatement(Statement),
    TreeTranslation(NexusTranslation),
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
    pub has_annotated_protein: bool,
    pub has_coding_sequences: bool,
    pub index_revision: Option<[u8; 32]>,
    sequence_index: Option<index::SequenceIndex>,
    pub reference_revision: Option<[u8; 32]>,
    pub reference_index_revision: Option<[u8; 32]>,
    source: Source,
    reference: Option<Source>,
    reference_index: Option<indexed_fasta::fai::Index>,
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

    pub fn read_workbook_part(&self, name: &str, cancel: &AtomicBool) -> io::Result<Vec<u8>> {
        package::read_part(&self.source, name, self.limits, cancel)
    }

    pub fn visit_workbook_xml(
        &self,
        name: &str,
        cancel: &AtomicBool,
        visit: impl FnMut(quick_xml::events::Event<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        package::visit_xml(&self.source, name, self.limits, cancel, visit)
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
            Format::Csv | Format::Tsv | Format::Workbook => {
                tables::scan(&self.source, self.limits, cancel, emit)?
            }
            Format::Sam | Format::Bam | Format::Cram | Format::Vcf | Format::Bcf => genomics::scan(
                &self.source,
                self.limits,
                cancel,
                self.reference.as_ref(),
                self.reference_index.as_ref(),
                emit,
            )?,
            Format::Gff3 | Format::Gtf => features::scan(&self.source, self.limits, cancel, emit)?,
            Format::Newick | Format::Nexus => {
                phylogeny::scan(&self.source, self.limits, cancel, emit)?
            }
            Format::Bed | Format::BedGraph | Format::Wig | Format::BigWig => {
                coverage::scan(&self.source, self.limits, cancel, emit)?
            }
            Format::Abif | Format::Scf => trace::scan(&self.source, self.limits, cancel, emit)?,
        }
        Ok(Vec::new())
    }
}

pub fn import(path: &Path, limits: Limits, cancel: &AtomicBool) -> io::Result<Document> {
    load(path, None, limits, cancel)
}

pub fn import_cram(
    path: &Path,
    reference: &Path,
    limits: Limits,
    cancel: &AtomicBool,
) -> io::Result<Document> {
    let index = index::companion(reference);
    let reference = Source::open(reference, limits, cancel)?;
    if reference.format != Format::Fasta {
        return Err(invalid("The reference must be a FASTA file."));
    }
    let index = index::SequenceIndex::open(&index, &reference, limits, cancel)?;
    let records = fasta::scan(reference.reader()?, limits, cancel, &mut |_| Ok(()))?;
    index.verify_symbols(&records)?;
    load(path, Some((reference, index)), limits, cancel)
}

fn load(
    path: &Path,
    reference: Option<(Source, index::SequenceIndex)>,
    limits: Limits,
    cancel: &AtomicBool,
) -> io::Result<Document> {
    let source = Source::open(path, limits, cancel)?;
    if reference.is_some() && source.format != Format::Cram {
        return Err(invalid("Select a CRAM file."));
    }
    let (reference, reference_index) = reference.unzip();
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
        has_annotated_protein: false,
        has_coding_sequences: false,
        index_revision: sequence_index.as_ref().map(|index| index.revision),
        sequence_index,
        reference_revision: reference.as_ref().map(|source| source.revision),
        source,
        reference,
        reference_index_revision: reference_index.as_ref().map(|index| index.revision),
        reference_index: reference_index
            .as_ref()
            .map(index::SequenceIndex::fasta_index),
    };
    let mut has_annotated_protein = false;
    let mut has_coding_sequences = false;
    document.records = document.scan(cancel, &mut |entry| {
        if let Entry::AnnotatedSequence(record) = entry {
            has_annotated_protein |= record.header.molecule == Some(Molecule::Protein);
            has_coding_sequences |= record.header.molecule == Some(Molecule::Nucleotide)
                && record.features.iter().any(|feature| feature.kind == "CDS");
        }
        Ok(())
    })?;
    document.has_annotated_protein = has_annotated_protein;
    document.has_coding_sequences = has_coding_sequences;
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
