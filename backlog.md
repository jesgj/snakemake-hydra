# Backlog

Track notable changes and implementation work here.

## Implemented
- Resume interrupted ENA fixture downloads with bounded retries and restart when the server rejects range requests.
- Update CI to Pixi 0.87.0 and setup-pixi 0.11.4 with one shared CLI pin. Keep the existing v7 lockfile and scientific tool versions.
- Split alignment and sorting CPU budgets for RNA and ChIP, honor Slurm allocations, add alignment and denoising benchmarks, and provide an optional memory profile.
- Cache verified prepared fixture inputs in CI and collect lint once per workflow without reducing fixture or replay coverage.
- 2026-11-19: Track isolated WGBS reference/index outputs and ATAC prebuilt index provenance; verify explicit fixture output contracts, compare clean RNA-seq and paired 16S replays, and retain locked run/input identities for CI and release evidence.
- 2026-11-19: Add shared FASTQ synchronization/SE audit rules across the pipelines, deterministic Bowtie2/HISAT2/Bismark read groups with shared per-BAM validation, declared validator scripts as rule inputs, and fixed bare-mate discovery so `sample1`/`sample2` remain single-end samples. Amplicon keeps its existing shared-reader audit; merged read-group validation remains ATAC-only.
- 2026-11-19: Make the shared original-pipeline MultiQC report consume an exact current-cohort source list instead of scanning analysis directories. Track parsed FastQC/FastP/alignment/BAM-QC/deepTools/peak files plus the exact Kallisto, Bowtie2, and Sambamba markdup logs; keep the amplicon separate reporting path. Add repeat and stale-cohort source regressions.
- 2026-11-19: Select PR fixture jobs by pipeline impact, with shared dependency mapping, a fail-safe full suite for unmapped changes, and a stable CI gate. Keep full checks on main and manual runs.
- 2026-11-19: Retry interrupted CI fixture downloads with bounded curl retries while retaining size limits and pinned source checksums.
- 2026-10-11: Reject ambiguous/orphan discovered FASTQs, warn on separate lanes, support empty ATAC consensus/count/report outputs, correct shared Picard reference/bisulfite options, scale Bismark allocation to effective threads (including its implicit single-thread mode), default RNA gene-body coverage off, and fix MultiQC path quoting, ChIP control selection, generated-data ignores, amplicon JSON tracking (including rebuilding deleted Cutadapt JSON reports from the default target), and config diagnostics. Add discovery/empty-peak regressions and pin expected fixture source SHA-256 values from committed provenance.
- 2026-10-11: Cover full PR/push ranges in CI whitespace checks, and exercise ATAC multi-run merging with disjoint partitions of real reads plus merged read-group metadata and record-count verification; retain legacy single-run coverage with Genrich.
- 2026-10-11: Add GitHub Actions CI with locked and cached Pixi installation, Python syntax and whitespace checks, the complete 16S smoke/regression suite, an eight-variant real-data matrix covering the other four pipelines, selected fixture downloads and assay-output verification, retained diagnostic artifacts, and an opt-in manual public ENA V4 execution test.
- 2026-10-10: Pair audited amplicon reads positionally in DADA2 to support archive-style headers; declare filtered reads and error-model directories as denoising outputs. Add header-equivalence and deleted-directory rebuild checks plus a reproducible bounded ENA ERR777695 V4 fixture with RDP 19 taxonomy.
- 2026-10-08: Add configurable SE/PE 16S amplicons with strict input discovery/TSV/YAML manifests, explicit Cutadapt primer handling, DADA2 batch-aware denoising and chimera removal, optional versioned taxonomy, ASV/read-retention outputs, and MultiQC.
- 2026-10-08: Redesign the README workflow SVG with larger typography, consistent analysis cards, explicit alternative-branch/reporting connections, and run-aware ATAC validation/alignment/merging; move the overview near the README introduction.
- 2026-10-02: Reconcile run-aware ATAC processing with effective alignment/filter thread budgets; give featureCounts a unique temporary directory to avoid a buffer overflow with long output-directory paths.
- 2026-10-02: Add ATAC Bowtie2 read groups for Picard duplicate metrics; budget alignment/sorting and Sambamba filtering/sorting against effective threads, including sequential one-core execution.
- 2026-10-02: Fix shared SE QC/trimming wildcard constraints to match configured samples; make ChIP/CUT&RUN duplicate marking produce a temporary BAM and preserve the filter-to-Sambamba-sort pipe with effective thread allocation and a one-core sequential fallback.
- 2026-10-02: Add reproducible small real-data fixtures for all four pipeline modes, including actual CUT&RUN, ChIP PE/SE handling, RNA gene body coverage, and both ATAC peak callers; retain synchronized random subsets with checksums and remove temporary source FASTQs.
- 2026-07-25: Add run-aware ATAC manifests, complete original-pair validation, per-run trimming/alignment/RG QC, retained run metrics, sample-level BAM merging, and one post-merge Picard duplicate-marking step.
- 2026-07-24: Validate ATAC-seq FASTQ mates before trimming, propagate and verify read groups, replace Sambamba markdup with Picard MarkDuplicates, and aggregate Picard duplication metrics in consolidated QC.
- 2026-07-22: Validate selected-pipeline Sambamba filters during workflow construction, safely quote filter arguments, and propagate ChIP/CUT&RUN pipeline failures with `pipefail`.
- 2026-07-22: Replace ATAC-seq Picard MarkDuplicates with configurable Sambamba markdup and parse its duplication report in the consolidated QC summary.
- 2026-07-16: Add explicit read-only ATAC prebuilt Bowtie2 index support, concrete `.bt2`/`.bt2l` dependencies, generated large-index selection, and pipeline-owned one-time validation markers.
- 2026-07-16: Correct ATAC-seq MACS3 to true BAMPE fragment mode, add strict failure handling to alignment/filter pipelines, and validate Bowtie2 indexes before use.
- 2026-07-16: Sort ATAC peak inputs before consensus overlap, aggregate multi-library Picard duplicate metrics, and validate peak-caller and mitochondrial-contig configuration.
- 2026-07-16: Add an R-free ATAC-seq consensus peak set with configurable sample support, an all-sample featureCounts matrix over filtered BAMs, and per-sample FRiP metrics.
- 2026-07-16: Add ATAC-seq aligned-BAM mitochondrial metrics, filtered-BAM coverage tables, and a consolidated QC summary rendered as MultiQC custom content.
- 2026-04-10: Add configurable `wgbs.log_dir` support so WGBS logs can live outside the repository, and update the checked-in WGBS config defaults.
- 2026-04-06: Fix WGBS Bismark output naming to match the workflow's `_pe` convention and wire `wgbs.bismark.threads` into Bowtie2 thread allocation.
- 2026-04-06: Make the WGBS Sambamba filter step tolerate empty `wgbs.sambamba.extra_args` instead of emitting an invalid `-F ""` command.
- 2026-03-19: Fix broken WGBS and ATAC Sambamba filter expressions to use `ref_name` for mitochondrial-contig exclusion instead of a corrupted path-like string.
- 2026-03-19: Restore backward-compatible `multiqc_results_dir` defaults, make reference-file validation lazy again at workflow parse time, and point WGBS MultiQC scans at real analysis directories instead of the report output folder.
- 2026-03-19: Clarify that reference FASTA/BED inputs are user-managed, add fail-fast reference-path validation, and fix malformed reference keys in the checked-in config examples.
- 2026-03-19: Make MultiQC report locations configurable per pipeline via `multiqc_results_dir` instead of hardcoding `results/<pipeline>`.
- 2026-03-18: Fix RNA-seq Picard duplicate-marking index tracking to expect Picard's `*.markdup.bai` output instead of a nonexistent `*.markdup.bam.bai`.
- 2026-03-18: Mark each top-level conditional `all` rule as Snakemake's default target so unqualified runs execute the selected pipeline entrypoint.
- 2026-03-18: Add per-sample HISAT2 read groups to RNA-seq alignments so downstream Picard duplicate marking receives BAMs with `@RG` metadata.
- 2026-03-18: Redirect RNA-seq config output directories from repository defaults to an external workspace.
- 2026-03-18: Configure the RNA-seq pipeline for a paired-end dataset stored outside the repository.
- 2026-03-03: Add RNA-seq bigWig generation via deeptools bamCoverage (RPKM, binSize 10).
- 2026-03-03: Add RNA-seq config keys for bigWig output paths and deeptools settings.
- 2026-03-03: Wire bigWig outputs into the RNA-seq workflow targets and MultiQC inputs.
- 2026-03-05: Add explicit RNA-seq BAM indexing before bamCoverage and fail fast for empty or non-paired RNA-seq sample sets.
- 2026-03-05: Stabilize the WGBS workflow with PE-only validation, indexed filtered BAM dependencies, tracked Bismark/MethylDackel artifacts, and configurable WGBS runtime settings.
- 2026-03-05: Rewrite the README as a full bilingual English/Spanish guide and remove stale documentation references.
- 2026-03-16: Add RNA-seq RSeQC gene body coverage QC with configurable BED12 input, tracked outputs, and a dry-run placeholder BED file.
- 2026-03-16: Add RNA-seq Picard MarkDuplicates QC to mark duplicate reads without removal and report duplication metrics in MultiQC.
- 2026-03-17: Make RNA-seq gene body coverage optional via `gene_body_coverage.enabled` and skip its validation and tracked outputs when disabled.
- 2026-03-17: Add ATAC-seq Picard duplicate marking metrics and remove duplicate-flagged reads during filtered BAM generation.
- 2026-03-17: Refactor shared deepTools QC rules for fingerprint and correlation plots, and add ATAC-seq fingerprint/correlation QC on explicitly indexed filtered BAMs.
- 2026-03-17: Add RNA-seq deepTools multiBamSummary/plotCorrelation QC on explicitly indexed aligned BAMs, skipping the correlation step when fewer than 2 samples are available.
- 2026-03-17: Add configurable ATAC-seq peak calling with default MACS3 support and an optional Genrich path that uses a queryname-sorted filtered BAM intermediate.
- 2026-03-17: Harden RNA-seq HISAT2 index tracking, write per-sample HISAT2 summary files, and make MultiQC wait on config-aware RNA-seq report artifacts.
- 2026-03-17: Add ATAC-seq defaults for output directories, configurable Sambamba filter/sort threads, config-aware MultiQC scan dirs, and explicit filtered-BAM index dependencies for bamCoverage.
- 2026-03-17: Fix ChIP/CUT&RUN Bowtie2 shell syntax, infer missing manual sample types, support underscore-rich subtraction pairs, and make bigWig/MultiQC dependencies more explicit.

## Planned
- (Add upcoming work items here.)
