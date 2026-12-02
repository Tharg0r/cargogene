# 0002. Protein documents and residue maps

## Status

Proposed.

## Decision

Keep the imported file as the source. Open its protein records in a workbench
document. A declared protein type can open the viewer directly. A FASTA file
without a declared molecule type needs an explicit choice.

The protein model owns residue coordinates and feature locations. A range
starts at zero and excludes its end. The viewer shows positions that start
at one. A feature can refer to a range, a site, or a bond. Apply source-specific
coordinate conversions at import. Use separate maps for structure residues,
alignment columns, and translated codons. Store the source and revision of
each map. Use only a verified map to move a selection between views.

The desktop owns the viewport, selection, and visible tracks. Operations for
file access, properties, comparison, and export run outside the UI thread.
Record operation parameters with results. Edits create working revisions.
Keep source annotations and mark results for review when their inputs change.

## Consequences

Protein records can share the sequence model with other clients. The
workbench needs typed adapters for each source and each coordinate map.
Large files need bounded processing. The viewer uses a fixed record and
symbol limit until it can page a protein collection from local storage.
