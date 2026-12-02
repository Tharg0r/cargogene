# 0005. Local protein analysis and exchange formats

## Status

Proposed.

## Decision

Use Rust-Bio with BLOSUM62 for local and global pairwise alignment. Use the
installed MAFFT executable for multiple alignment. Find it on the process path
or use the path in `CARGOGENE_MAFFT`. Keep the input local. Use a temporary
directory, a size limit, and a time limit. Stop the process group on
cancellation. Verify output rows against their source sequences.
Align individual peptides. Do not match dot plot words across an internal stop.

Store alignment columns separately from residue positions. Transfer an
annotation only when its required residues map to identical residues. Preserve
split spans and bonds. Show a preview before adding the result.

Use the NCBI genetic code assigned to each coding sequence. Keep the sequence
record revision, reading frame, strand, and source coordinates with the
translation. Keep the deposited peptide when a calculated peptide differs.
Show the disagreement and disable the unverified map.

Use one feature map for SVG and PDF export. Put full annotations in CSV.
Save a working protein in a versioned `.cgprotein` file. Keep its sequence,
feature locations, evidence, and source fields. Keep editor history in the
open session.
Prediction tracks can use UTF-8 TSV. The first line has `sequence`, one tab,
and the original protein symbols. The next line has `start`, `end`, `kind`,
`label`, `method`, and `version` columns, with an optional `score` column.
Positions start at one and include both ends. Stops and gaps have no residue
position. Check the original symbols before adding a track.

## Consequences

Pairwise work and export run in process. Multiple alignments need MAFFT on the
local computer. Imported prediction rows need a method and version. Export
shows dense features at an aggregate scale. The table keeps their full locations.
