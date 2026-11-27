use cargogene_import::{Limits, import};
use std::{path::Path, sync::atomic::AtomicBool};

#[test]
fn imports_headers_lengths_and_source_revision() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/records.fa");
    let doc = import(&path, Limits::default(), &AtomicBool::new(false)).unwrap();
    let records: Vec<_> = doc
        .records
        .iter()
        .map(|r| (r.header.as_str(), r.length))
        .collect();
    assert_eq!(records, [("fern sample A", 12), ("moss sample B", 5)]);
    assert_eq!(doc.path, path);
    assert_eq!(
        doc.bytes,
        include_bytes!("fixtures/records.fa").len() as u64
    );
    let revision: String = doc.revision.iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(
        revision,
        "47b55e20daa72324144d236b716a669e7c12ed4bb5c5ee24e339f20e0435646d"
    );
}
