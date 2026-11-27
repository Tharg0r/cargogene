# cargogene

![Status: early development](https://img.shields.io/badge/status-early%20development-orange)
![Language: Rust](https://img.shields.io/badge/language-Rust-orange)

An open-source, local-first desktop workbench for molecular biology, sequence analysis and computational genomics.

**Status:** Pre-alpha · No stable release · Target platforms: macOS, Linux, Windows

## Roadmap

### Workspace

- [ ] Projects, collections, document tabs, split views, search and metadata
- [ ] Drag-and-drop and batch import/export, format detection and compressed files
- [ ] FASTA, FASTQ, GenBank, EMBL, CSV, TSV and spreadsheet support
- [ ] Persistent storage, autosave, undo/redo, backups and recovery
- [ ] Background jobs, progress, cancellation and analysis history

### Sequence analysis

- [ ] DNA, RNA and protein viewer/editor; linear and circular sequences
- [ ] Interactive plasmid maps, feature tracks and annotation editing
- [ ] Sequence extraction, concatenation, reverse complement, transcription and translation
- [ ] Reading frames, genetic codes, back translation and consensus
- [ ] Motif, repeat, ORF and restriction site analysis
- [ ] GC content, composition, molecular properties and melting-temperature estimates
- [ ] Automated annotation, feature transfer and gene prediction
- [ ] RNA secondary structures and 3D protein structure visualization
- [ ] Publication-quality figure export (SVG, PDF, raster)

### Alignments and databases

- [ ] Global and local pairwise nucleotide/protein alignment
- [ ] Multiple sequence alignment (MAFFT, MUSCLE, Clustal Omega)
- [ ] Alignment editing, consensus, conservation, translation and statistics
- [ ] Trimming, masking and coordinate mapping
- [ ] Whole-genome alignment, synteny and rearrangement visualization
- [ ] Local sequence databases and BLAST
- [ ] Remote BLAST, NCBI, UniProt, structural databases, taxonomy and literature search
- [ ] Saved searches, result import and public repository submission

### Molecular biology

- [ ] Construct design, reusable feature libraries and lineage tracking
- [ ] Molecular cloning workflows and construct validation
- [ ] Restriction-based, homology-based, modular and recombination-based cloning support
- [ ] Primer/probe libraries and validated primer design integrations
- [ ] Virtual gels and fragment analysis
- [ ] Genome-editing experiment records and analysis-result visualization
- [ ] Batch validation and experimental reports

### Sanger sequencing

- [ ] AB1/ABI and SCF chromatograms, quality tracks and base-call editing
- [ ] Trace trimming, filtering and comparison
- [ ] Reference-based and de novo assembly, contig editing and consensus
- [ ] Disagreement inspection, variant review and batch validation
- [ ] Microsatellite analysis, peak review, allele binning and genotype export

### Phylogenetics

- [ ] Distance matrices and distance-based tree inference
- [ ] Maximum-likelihood and Bayesian inference integrations
- [ ] Model selection, bootstrap and branch support analysis
- [ ] Newick/NEXUS import/export and interactive tree visualization
- [ ] Rerooting, clade selection, metadata tracks and figure export

### High-throughput sequencing

- [ ] Indexed FASTA/FASTQ, SAM/BAM/CRAM, VCF/BCF, BED, GFF3/GTF and coverage tracks
- [ ] Short-read, long-read, paired-end and hybrid datasets
- [ ] Quality reports, trimming, filtering, demultiplexing, deduplication and read merging
- [ ] Error correction, normalization and chimera filtering
- [ ] Reference mapping and de novo assembly
- [ ] Contig inspection, assembly metrics and finishing
- [ ] Genome browser, coverage, pileups, read alignments and synchronized tracks
- [ ] Variant calling, annotation, filtering, genotyping and consensus
- [ ] RNA-seq quantification, differential expression, PCA, heatmaps and volcano plots
- [ ] Amplicon/metagenomic analysis, taxonomy, abundance and diversity

### Automation and extensibility

- [ ] CLI and headless execution
- [ ] Visual workflows, reusable templates, branching and batch operations
- [ ] Workflow versioning, caching, resumability and provenance
- [ ] External tool management and resource-aware scheduling
- [ ] Plugin API for analysis, formats, databases and visualization
- [ ] Remote computation and programmatic bindings

### Collaboration and distribution

- [ ] Portable project archives and shared workspaces
- [ ] Optional synchronization, permissions, revision history and conflict handling
- [ ] Self-hosted collaboration and remote compute
- [ ] Cross-platform installers, signed releases and updates
- [ ] Documentation, example datasets, accessibility and localization

## Scientific reliability

Validate scientific operations against reference datasets or established implementations. Record input revisions, parameters, reference data and tool versions for reproducibility.

## Contributing

See [AGENTS.md](AGENTS.md) for architectural constraints.

## License

cargogene is licensed under the GNU General Public License v3.0
or later (GPL-3.0-or-later). See [LICENSE](LICENSE) for details.
