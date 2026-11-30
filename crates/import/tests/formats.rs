use cargogene_import::{Limits, import};
use std::{fs, io, path::PathBuf, sync::atomic::AtomicBool};
use tempfile::TempDir;

fn write(dir: &TempDir, name: &str, bytes: &[u8]) -> PathBuf {
    let path = dir.path().join(name);
    fs::write(&path, bytes).unwrap();
    path
}

#[test]
fn rejects_truncated_reads_and_honors_cancel_before_open() {
    let dir = TempDir::new().unwrap();
    let path = write(&dir, "reads.fq", b"@r\nACGT\n+\n!\n");
    assert_eq!(
        import(&path, Limits::default(), &AtomicBool::new(false))
            .err()
            .unwrap()
            .kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(
        import(&path, Limits::default(), &AtomicBool::new(true))
            .err()
            .unwrap()
            .kind(),
        io::ErrorKind::Interrupted
    );
}
