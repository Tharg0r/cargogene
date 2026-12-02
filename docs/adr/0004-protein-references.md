# 0004. Public protein reference data

## Status

Proposed.

## Decision

Use explicit actions to query UniProt, Ensembl, InterPro, RCSB PDB, or the
AlphaFold Protein Structure Database. Send public identifiers or the text the
user enters in a public search. Keep open sequence files local.

Run network requests on a background worker. Keep the remote response in the
local cache with its URL, release, retrieval date, and digest. Check response
size, timeout, and cancellation. The cache is disposable.

Before adding an annotation to a local sequence, compare it with the remote
sequence. Apply annotations only when the sequences agree. Use each reference
provider's coordinate contract. Keep release and source information with the
result. Show an error when the service cannot supply a dataset.

## Consequences

Local sequence work runs offline. Public lookups use cached data when possible.
Some providers cover only some species, accessions, or releases. The view can
show the protein when data such as a score, haplotype, or transcript is missing.
