mod comparison;
mod figure;
mod homology;
mod load;
mod predictions;
mod profile;
mod translation;
mod working_file;

pub use comparison::{
    Comparison, ComparisonMethod, DotPlot, column_logo, compare, dot_plot, transfer_annotations,
};
pub use figure::{write_feature_csv, write_feature_pdf, write_feature_svg};
pub use homology::{BlastHit, BlastReport, read_blastp};
pub use load::{LoadMode, read_proteins};
pub use predictions::read_predictions;
pub use profile::{Profile, ProfileParameters, Property, profile, write_profile_csv};
pub use translation::{
    CdsProduct, CodonMapping, GenomicBase, Strand, Translation, read_coding_sequences,
};
pub use working_file::{read_working_protein, write_working_protein};

use cargogene_protein::ProteinRecord;
use std::{
    io::{self, Write},
    path::Path,
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum FastaLoss {
    Features,
    Provenance,
}

pub fn fasta_losses(record: &ProteinRecord) -> impl Iterator<Item = FastaLoss> {
    [
        (!record.features.is_empty()).then_some(FastaLoss::Features),
        (record.source.is_some() || record.accession.is_some() || record.fragment.is_some())
            .then_some(FastaLoss::Provenance),
    ]
    .into_iter()
    .flatten()
}

pub fn write_fasta(record: &ProteinRecord, output: &mut impl Write) -> io::Result<()> {
    let identifier = fasta_identifier(record);
    let name = record.name.replace(['\n', '\r'], " ");
    write!(output, ">{identifier}")?;
    if identifier != name {
        write!(output, " {name}")?;
    }
    if let Some(description) = record
        .description
        .as_deref()
        .filter(|value| !value.is_empty())
    {
        write!(output, " {}", description.replace(['\n', '\r'], " "))?;
    }
    writeln!(output)?;
    for row in record.sequence.symbols().chunks(60) {
        output.write_all(row)?;
        output.write_all(b"\n")?;
    }
    Ok(())
}

pub(crate) fn fasta_identifier(record: &ProteinRecord) -> String {
    let key = record
        .accession
        .as_deref()
        .filter(|value| !value.is_empty())
        .unwrap_or(&record.name);
    let identifier: String = key
        .chars()
        .map(|symbol| {
            if symbol.is_ascii_graphic() && symbol != '>' {
                symbol
            } else {
                '_'
            }
        })
        .collect();
    if identifier.is_empty() {
        "protein".into()
    } else {
        identifier
    }
}

pub fn save(
    path: &Path,
    write: impl FnOnce(&mut std::fs::File) -> io::Result<()>,
) -> io::Result<()> {
    let directory = path.parent().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "Select a file in a directory.")
    })?;
    let mut temporary = tempfile::NamedTempFile::new_in(directory)?;
    write(temporary.as_file_mut())?;
    temporary.as_file().sync_all()?;
    temporary.persist(path).map_err(|error| error.error)?;
    Ok(())
}
