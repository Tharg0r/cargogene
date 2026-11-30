# 0001. File import and source storage

## Status

Accepted.

## Decision

The import crate owns format detection, parsing, and validation. Desktop code
calls the same import functions that other clients can call. Each reader sends
typed entries to the client. The desktop keeps the FASTA summary and shows the
file type and size for other formats.

Import copies the source to a temporary local file and calculates its SHA-256
revision. Each read uses this copy. The document removes the copy when it closes.
Compressed inputs with gzip or BGZF keep their original bytes. Readers that
need uncompressed input use a second temporary file.

An import reads the entries once to find format errors. Later reads parse the
same copy and send entries in order. FASTA and annotated sequence readers send
sequence symbols in chunks. Alignment, variant, and interval readers send one
record at a time. A matching FAI file gives direct access to FASTA and FASTQ
ranges. The importer checks the index against the source before it uses the
index. CRAM files that need a reference use a selected FASTA file with an FAI
file. The document records both reference revisions.

The readers use Noodles for alignment, variant, and feature records, gb-io for
INSDC feature locations, Calamine for spreadsheets, and Bigtools for bigWig.
Feature, BED, and coverage ranges start at zero and exclude the end. The
Noodles alignment and variant types keep the coordinates of the file format.

## Consequences

File import needs temporary disk space. Import and later entry reads each do
a full scan. Indexed sequence reads can access a range directly. The original
source stays available when a reader cannot interpret a field.

The spreadsheet reader exposes worksheet data and the workbook metadata that
Calamine can read. For ZIP-based workbooks, clients can also read package parts
and visit XML elements, including drawing and comment elements. The reader
does not interpret every legacy Excel object. The NEXUS reader supplies trees
and translation tables. It keeps other block commands as tokens with line
breaks. These commands have no format-specific data model at this time.

The import crate has no dependency on GPUI, project storage, or a network service.
