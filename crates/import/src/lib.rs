mod fasta;

pub use fasta::{Limits, Record};
use std::{
    fs::File,
    io::{self, BufReader},
    path::{Path, PathBuf},
    sync::atomic::AtomicBool,
};

pub struct Document {
    pub path: PathBuf,
    pub bytes: u64,
    pub revision: [u8; 32],
    pub records: Vec<Record>,
    pub limits: Limits,
    pub importer_version: &'static str,
}

pub fn import(path: &Path, limits: Limits, cancel: &AtomicBool) -> io::Result<Document> {
    let file = File::open(path)?;
    if !file.metadata()?.is_file() {
        return Err(io::Error::other("Select a regular file."));
    }
    let reader = BufReader::with_capacity(64 * 1024, file);
    let (records, bytes, revision) = fasta::scan(reader, limits, cancel)?;
    Ok(Document {
        path: path.to_owned(),
        bytes,
        revision,
        records,
        limits,
        importer_version: env!("CARGO_PKG_VERSION"),
    })
}
