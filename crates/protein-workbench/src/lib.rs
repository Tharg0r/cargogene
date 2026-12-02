mod load;
mod profile;

pub use load::{LoadMode, read_proteins};
pub use profile::{Profile, ProfileParameters, Property, profile, write_profile_csv};

use cargogene_protein::ProteinRecord;
use std::{
    io::{self, Write},
    path::Path,
};

pub fn write_fasta(
    record: &ProteinRecord,
    symbols: &[u8],
    output: &mut impl Write,
) -> io::Result<()> {
    let name = record.name.replace(['\n', '\r'], " ");
    write!(output, ">{name}")?;
    if let Some(description) = record
        .description
        .as_deref()
        .filter(|value| !value.is_empty())
    {
        write!(output, " {}", description.replace(['\n', '\r'], " "))?;
    }
    writeln!(output)?;
    for row in symbols.chunks(60) {
        output.write_all(row)?;
        output.write_all(b"\n")?;
    }
    Ok(())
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
