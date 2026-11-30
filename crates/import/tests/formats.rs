use cargogene_import::{Entry, Format, Limits, import};
use flate2::{Compression, write::GzEncoder};
use std::{
    fs,
    io::{self, Read, Write},
    path::PathBuf,
    sync::atomic::AtomicBool,
};
use tempfile::TempDir;

fn write(dir: &TempDir, name: &str, bytes: &[u8]) -> PathBuf {
    let path = dir.path().join(name);
    fs::write(&path, bytes).unwrap();
    path
}

#[test]
fn original_snapshot_and_indexed_fasta_are_stable() {
    let dir = TempDir::new().unwrap();
    let input = b">seq label\r\nACGT\r\nnR*-\r\n?";
    let path = write(&dir, "sample.fa", input);
    let index = write(&dir, "sample.fa.fai", b"seq\t9\t12\t4\t6\n");
    let cancel = AtomicBool::new(false);
    let document = import(&path, Limits::default(), &cancel).unwrap();
    assert_eq!(document.records[0].length, 9);
    assert!(document.index_revision.is_some());
    fs::write(&path, b">changed\nGGGG").unwrap();
    let mut original = Vec::new();
    document
        .open_original()
        .unwrap()
        .read_to_end(&mut original)
        .unwrap();
    assert_eq!(original, input);
    assert_eq!(
        document
            .read_indexed_sequence(b"seq", 2..9, &cancel)
            .unwrap(),
        b"GTnR*-?"
    );
    assert_eq!(
        document
            .read_indexed_sequence(b"seq", 9..9, &cancel)
            .unwrap(),
        b""
    );
    assert!(
        document
            .read_indexed_sequence(b"seq", 0..10, &cancel)
            .is_err()
    );
    let mut symbols = Vec::new();
    document
        .visit(&cancel, |entry| {
            if let Entry::FastaSymbols(chunk) = entry {
                symbols.extend(chunk);
            }
            Ok(())
        })
        .unwrap();
    assert_eq!(symbols, b"ACGTnR*-?");
    fs::write(&path, input).unwrap();
    fs::write(index, b"seq\t9\t11\t4\t6\n").unwrap();
    assert!(import(&path, Limits::default(), &cancel).is_err());
}

#[test]
fn wrapped_gzip_fastq_preserves_all_fields_and_uses_uncompressed_offsets() {
    let dir = TempDir::new().unwrap();
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder
        .write_all(b"@SQ\tlabel\nACnR\n*-\n+annot\n@+IJ\n!~\n")
        .unwrap();
    let compressed = encoder.finish().unwrap();
    let path = write(&dir, "reads.fastq.gz", &compressed);
    write(&dir, "reads.fastq.gz.fai", b"SQ\t6\t10\t4\t5\t25\n");
    let cancel = AtomicBool::new(false);
    let doc = import(&path, Limits::default(), &cancel).unwrap();
    assert_eq!(doc.format, Format::Fastq);
    assert_eq!(doc.bytes, compressed.len() as u64);
    assert_eq!(
        doc.read_indexed_sequence(b"SQ", 3..6, &cancel).unwrap(),
        b"R*-"
    );
    assert_eq!(
        doc.read_indexed_quality(b"SQ", 2..6, &cancel).unwrap(),
        b"IJ!~"
    );
    doc.visit(&cancel, |entry| {
        let Entry::Fastq(read) = entry else {
            panic!("Expected a FASTQ read.")
        };
        assert_eq!(read.header, b"SQ\tlabel");
        assert_eq!(read.sequence, b"ACnR*-");
        assert_eq!(read.separator, b"annot");
        assert_eq!(read.quality, b"@+IJ!~");
        Ok(())
    })
    .unwrap();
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
