# AGENTS.md

## Architecture

cargogene is a local-first scientific workbench. The README defines its long-term scope.

- Keep biological domain types, scientific algorithms and file formats independent of presentation, persistence and network services.
- Desktop, CLI, workflows and future remote workers must share the same application operations, not duplicate scientific logic.
- Organize the Cargo workspace around stable responsibilities: domain, application, formats, storage, analysis, execution and integrations. Introduce workflow/plugin boundaries as needed; do not scaffold unused crates.
- Operations should expose typed inputs, parameters, outputs and provenance. Jobs must support cancellation, failure reporting and resource limits.
- Prefer established, validated scientific implementations over rewriting algorithms. Keep external engines replaceable; check licensing and redistribution terms before bundling.
- Extend existing repository conventions. Record consequential architecture decisions in `docs/adr/` rather than expanding this file.

## Biological data contracts

- Use zero-based, half-open internal linear coordinates. Explicitly distinguish reference, read, alignment-column and ungapped coordinates; convert at format/UI boundaries.
- Preserve ambiguity symbols, gaps, missing values, strand, topology, circular wraparound and compound feature locations. Do not silently normalize away scientific information.
- Use stable document IDs and revisions. Edits must be undoable and update, invalidate or mark dependent annotations/results stale.
- Preserve source metadata and report lossy format conversions.

## Persistence and scale

- Separate immutable raw inputs, editable documents and derived artifacts. Use SQLite for structured metadata and filesystem-backed storage for large objects; publish changes recoverably and support schema migrations.
- Design for chromosome-scale sequences and large sequencing datasets: streaming I/O, indexed random access, bounded memory, viewport rendering and multiscale aggregation. Avoid allocating UI elements per nucleotide/read.
- Keep caches disposable and keyed by input revisions, parameters and tool/reference versions.
- Keep computation off the UI thread. Remote services are optional; no mandatory account, telemetry or implicit upload of research data.

## Scientific correctness

- Record input revisions, resolved parameters, operation/tool versions, reference versions, warnings and seeds where relevant.
- Validate scientific operations against independent implementations or published fixtures; document assumptions, tolerances and limitations. Account for multiple valid outputs.
- Test coordinate conversions, reverse strands, circular boundaries, ambiguity symbols, malformed files and large inputs. Use synthetic or redistributable fixtures.
- Do not present placeholders or unvalidated outputs as working scientific functionality. Mark roadmap items complete only after end-to-end implementation and validation.
