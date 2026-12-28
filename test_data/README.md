# Small real-data fixtures

These fixtures cover all four pipeline values and the distinct ChIP-seq and
CUT&RUN assays supported by `chip_cr`. They test software behavior, not biological
accuracy or production-scale performance. No simulated reads are used.

| Assay | Real source | Retained size | Reference |
| --- | --- | --- | --- |
| RNA-seq | [GSE110004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110004), SRR6357070/71/72 | 10,000 pairs each, 3 biological replicates | Yeast R64-1-1 chromosome I and matching transcriptome/GTF |
| ATAC-seq | [GSE66386](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66386), SRR1822153/54 | 20,000 pairs each, 2 biological replicates | Yeast R64-1-1 genome (~12 Mb) |
| ChIP-seq | [SRR5204807](https://www.ncbi.nlm.nih.gov/sra/?term=SRR5204807) and [SRR5204809](https://www.ncbi.nlm.nih.gov/sra/?term=SRR5204809), Spt5 IP1 and matched Input1 | 20,000 pairs each | Yeast R64-1-1 genome and BED |
| CUT&RUN | [GSM2413650](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2413650), SRR5071545, Cse4 20s | 20,000 pairs | Yeast R64-1-1 genome and BED |
| WGBS | [GSE65685 / PRJNA274767](https://www.ebi.ac.uk/ena/browser/view/PRJNA274767), SRR1792821, methylC-seq F2__89 | 20,000 pairs | Arabidopsis TAIR10 chromosome 5 (~27 Mb), Ensembl Plants release 62 |

The complete TAIR10 genome (~120 Mb, including organelles) is also downloaded to
`references/tair10/genome.fa`. Use `wgbs_full.yaml` to align the same subset across
the full genome. Full and chromosome-only WGBS FASTAs are kept in separate
directories. Hydra stages each configured FASTA alone and tracks its index files in that variant’s `reference_dir`.
The complete yeast genome is shared by ATAC-seq, ChIP-seq, and CUT&RUN.

## Sampling and provenance

Run from the repository root:

```bash
pixi run --locked python test_data/prepare.py
```

To prepare one CI variant without downloading the other assays, use:

```bash
pixi run --locked python test_data/prepare.py --variants rnaseq --provenance test_data/work/ci/rnaseq/provenance.json
```

`--variants` accepts one or more config names from the table below. Its default
still prepares all variants. Fresh provenance and execution evidence default to
`test_data/work/evidence/`; `--provenance` and `--evidence` override those destinations.
The committed JSON records are historical.

CI caches prepared FASTQs and references, including the derived RNA BED12 and
ATAC run partitions, alongside their SHA-256 manifest. Cache keys include the
fixture variant, runner OS/architecture, dataset catalog, preparation code,
and Pixi lockfile. Only pushes to `main` populate the cache, before workflow
execution. A hit must pass `prepare.py --verify-prepared` to be reused; a failed
check causes CI to prepare clean inputs from source. Configs are generated
fresh, and results and generated indexes are not cached.

`datasets.json` records source URLs, pinned nf-core repository revisions, the
retained pair counts, and seed `20261002`. RNA-seq, ATAC-seq, and ChIP-seq use
small real-data subsets already hosted by nf-core; the RNA-seq source is enriched
for chromosome I. See the source [RNA-seq sampling method](https://github.com/nf-core/test-datasets/blob/626c8fab639062eade4b10747e919341cbf9b41a/README.md)
and [ATAC-seq sampling method](https://github.com/nf-core/test-datasets/blob/cd022b097372b078a68d8afadb172ad7342fd91f/README.md).

WGBS and CUT&RUN use their entire original libraries as the sampling population.
The preparer downloads one source pair into a temporary directory, validates mate
identifiers and FASTQ records, and uniformly samples pairs without replacement
using reservoir sampling. R1/R2 remain synchronized and retain their original
sequences and qualities. Both temporary source files are deleted when that sample
finishes, including on failure. Full source FASTQs are never pipeline inputs.
The script rejects downloads larger than 100 MiB per file and retries failed
transfers up to twice outside ENA. For ENA it makes up to eight HTTP/1.1
attempts with exponential backoff, resuming interrupted files where supported.
Source checksum verification still runs before sampling.

Only the sampled FASTQs and small references remain under this directory.
`provenance.json` records actual source/retained counts, source and output SHA-256
checksums, compressed sizes, and sampling scope. WGBS source MD5s are also checked
against ENA metadata. Stored gzip outputs have deterministic headers. RAM for
sampling scales with the retained count, not library size.

The catalog also pins expected SHA-256 values for every source FASTQ and reference,
taken from the matching URLs in committed provenance. Preparation rejects a
checksum mismatch before sampling or unpacking a source.

This is uniform sampling within the specified source population. The nf-core
subsets and chromosome-restricted references introduce deliberate limitations:
WGBS reads from other chromosomes will not map; CUT&RUN spike-in reads will not
map to yeast; RNA-seq covers chromosome I. Small libraries can yield empty peak
sets or sparse QC plots. Do not compare their metrics with production benchmarks.

## Pipeline modes and bounded execution

The preparer generates independent configs in `test_data/configs/`, keeping all
four required module mappings. Outputs and indexes use `test_data/work/<variant>`.
WGBS logs use its configured test directory; other workflows have fixed
`logs/<pipeline>` paths. Use `--replace-workflow-config` on every fixture invocation: without it,
Snakemake recursively merges production sample mappings into the test config.
This option is available in the committed Snakemake environment. Existing
production configuration is not edited.

| Config name | Branch exercised |
| --- | --- |
| `rnaseq.yaml` | PE RNA-seq, three samples, correlation and enabled gene body coverage/heatmap |
| `wgbs.yaml` | PE WGBS, Bismark alignment and methylation extraction |
| `wgbs_full.yaml` | Same WGBS reads against complete TAIR10, with separate results |
| `chipseq.yaml` | PE ChIP-seq, matched input subtraction and correlation |
| `chipseq_se.yaml` | SE code path using just R1 of the same real ChIP libraries |
| `cutrun.yaml` | Actual PE CUT&RUN, with a 20 bp minimum to retain its 25 bp reads |
| `atacseq_macs3.yaml` | PE ATAC-seq, two samples each split into two runs, merged read groups, correlation and MACS3 |
| `atacseq_genrich.yaml` | Same ATAC inputs using legacy sample-level R1/R2, with Genrich |

The SE variant exercises software handling of single reads; it is not a separate
biological SE experiment. RNA-seq BED12 is derived from the matching real GTF.
The MACS3 variant partitions each real ATAC sample into alternating synchronized
pairs under `fastqs/atacseq/split_runs/`. Each original pair appears in exactly one
partition, with its sequence, quality and header unchanged. These are software
run fixtures from one experimental run, not independent sequencing runs. Both
partitions share library/sample metadata and have distinct RG IDs/platform units.
Preparation records partition counts and SHA-256 checksums in provenance.
Execution verification checks merged RG headers and each group's record count
against its run BAM, and rejects missing or extra contributions. The Genrich
variant retains coverage of the legacy single-run manifest.

After the MACS3 fixture finishes, run the focused discovery/empty-peak checks:

```bash
pixi run --locked python test_data/review_regressions.py --atac-config test_data/configs/atacseq_macs3.yaml
```

This executes the production quantification and reporting rules with synthetic
peak edge cases and the real fixture's filtered BAMs/QC files, including paths
with spaces. It checks all-empty peaks, one empty sample, and insufficient
consensus support. With an empty consensus, the count matrix has zero rows,
featureCounts processes zero fragments, and FRiP is `NA`. CI runs these checks
after MACS3 verification. Omitting `--atac-config` runs discovery checks only.
CI exercises chromosome-5 WGBS with one scheduler core to cover implicit
single-thread Bismark execution; full-genome WGBS remains at two cores.
Snakemake lint recommendations are collected once per workflow, not per fixture
variant. They remain nonblocking because the existing Pixi/layout recommendations
are not a clean lint baseline.
RNA-seq exercises two kallisto bootstraps with a fixed seed; Picard heaps are
limited to 1 GB, and ATAC MACS3 uses a yeast genome size. Configs inherit other current tool options
from `config/config.yaml`; regenerate them after changing defaults:

```bash
pixi run --locked python test_data/prepare.py --configs-only
```

`--configs-only` does not create missing split FASTQs. Prepare the MACS3 fixture
normally once before executing its generated config.

Set `HYDRA_CONFIG` to the same fixture config passed with `--configfile` so
Snakemake subprocesses also use the fixture instead of a production local config.
Inspect the DAG first; choose one variant per invocation:

```bash
HYDRA_CONFIG=test_data/configs/wgbs.yaml XDG_CACHE_HOME=/tmp/hydra-cache pixi run --locked snakemake -n --cores 2 --replace-workflow-config --configfile test_data/configs/wgbs.yaml
HYDRA_CONFIG=test_data/configs/atacseq_genrich.yaml XDG_CACHE_HOME=/tmp/hydra-cache pixi run --locked snakemake -n --cores 2 --replace-workflow-config --configfile test_data/configs/atacseq_genrich.yaml
```

For a real smoke run, use a single job at a time and two scheduler cores:

```bash
HYDRA_CONFIG=test_data/configs/wgbs.yaml XDG_CACHE_HOME=/tmp/hydra-cache pixi run --locked snakemake --cores 2 --jobs 1 --replace-workflow-config --configfile test_data/configs/wgbs.yaml --printshellcmds --latency-wait 60
```

These options limit scheduled concurrency, not every tool's physical memory or
subprocess count. In particular, Bismark starts multiple aligner processes; do
not infer a hard OS CPU/RAM cap from `--cores`. No execution-time promise is made.
Keep runs sequential. `validation.json` records preparation and DAG checks;
The execution verifier records actual checks, artifact hashes, and cleanup.
Dry-run success alone does not confirm tool execution.

After Snakemake exits successfully, verify the final report, BAM integrity, mapped
read counts, and peak record structure, record hashes, then delete that run:

```bash
pixi run --locked python test_data/finish_run.py wgbs --cores 2
```

CI retains results for artifact collection and writes fresh evidence separately:

```bash
pixi run --locked python test_data/finish_run.py rnaseq --cores 2 --keep-outputs --evidence test_data/work/ci/rnaseq/execution.json
```

Verification also checks each selected assay's terminal outputs: RNA-seq abundance
and enabled gene body coverage, WGBS methylKit tables, ChIP/CUT&RUN bigWigs, and
ATAC bigWigs, peak files, consensus counts and QC summary. Empty peak sets are
allowed. `--keep-outputs` skips deletion only after every verification passes.

Use the variant name and actual scheduler core count. This helper refuses cleanup
if required checks fail. It deletes the variant work directory, including staged WGBS index files, while
retaining original reference FASTAs and FASTQs.

Generated FASTQs, references, configs, and results are locally ignored by Git;
the catalog, preparer, and provenance records remain reviewable. The preparer
refuses to overwrite existing sampled FASTQs; move an old fixture set aside if
you want to regenerate it.

## Checks performed

All 150,000 retained pairs passed FASTQ structure, synchronization, count, and
checksum checks. A sampling check on real reads confirmed that identical seeds
give identical outputs and a changed seed changes the selected subset.

All eight variant DAGs construct successfully. All eight complete execution runs
passed: RNA-seq (including three-sample gene body coverage), WGBS chromosome 5
and full TAIR10, ChIP PE and SE, actual CUT&RUN, and ATAC MACS3 and Genrich.
ChIP SE and ATAC Genrich ran with one core; the others used two cores. Every
run used one scheduled job at a time. Execution records are in
`execution.json`; each successful run was checked before its outputs were deleted.
The runs exposed three defects, now fixed: shared SE wildcard constraints,
ChIP/CUT&RUN duplicate-marking streaming, and missing ATAC read groups for Picard.
ChIP/CUT&RUN and ATAC filtering pipe directly into Sambamba sorting with an
allocation derived from effective job threads. One-core runs process the stages
sequentially using temporary files. Snakemake lint still reports existing layout,
path, and per-rule environment recommendations; the repository uses Pixi.

These small subsets test execution and file interfaces. Their coverage and peak
counts are unsuitable for biological conclusions.

After merging remote commit `4459588`, all eight fixture DAGs passed again and
the run-aware ATAC MACS3 workflow completed, including consensus featureCounts,
FRiP, read-group checks, and MultiQC. See `merge_validation.json` and the last
entry in `execution.json`. Its outputs were verified and deleted.

## Configurable 16S amplicons

The fifth Hydra branch has an independent smoke helper:

```bash
pixi run --locked python test_data/amplicon_smoke.py
```

It uses two 1,500-pair samples and a small taxonomy training set bundled with
pinned DADA2 1.38.0, so no fixture downloads are required. It validates PE merging
and taxonomy with separate sequencing batches, uncompressed SE discovery with
one scheduler core, a TSV manifest with explicit R2-only analysis, and Cutadapt
primer removal. The primer variant adds engineered 5' prefixes to real reads;
a separate small contract check adds 3' read-through and requires both mates'
5' primers. Those modifications are software tests, not evidence for choosing
primers in a biological dataset. Mismatched mate IDs and missing primers are
rejected; insufficient PE overlap must fail without a fallback.

The helper checks ASV/count/sequence correspondence, read retention, taxonomy
status, distinct raw/prepared FastQC entries in MultiQC, and an up-to-date repeat
run. Outputs and current-run validation records are ignored under
`test_data/work/amplicon_smoke/`. Full configuration guidance is in
[docs/amplicon.md](../docs/amplicon.md). The original-pipeline fixture preparer and
the amplicon helpers maintain separate provenance records.

The smoke helper additionally checks archive-style paired headers and rebuilds
after deleting `errors/` and `filtered/`, preserving scientific TSV/FASTA outputs.

For real independently downloaded 16S reads, run:

```bash
pixi run --locked python test_data/amplicon_public.py
HYDRA_CONFIG=test_data/configs/amplicon_public.yaml pixi run --locked snakemake --cores 2
pixi run --locked python test_data/amplicon_public.py --verify
```

This samples 20,000 paired reads from ENA ERR777695 (593,868 source pairs, seed
20261011) with verified original MD5s and deterministic compressed output. The
originals are temporary and automatically removed; sampled reads, source/output
checksums, quality profiles, and results are retained in the ignored public-fixture
work directory. The helper downloads and verifies the
[RDP 19 DADA2 training reference](https://doi.org/10.5281/zenodo.14168771)
to exercise taxonomy and generates a complete isolated configuration.

The fixture uses DI V4 target primers F515A `GTGBCAGCMGCCGCGGTAA` and 805R
`GACTACHVGGGTATCTAATCC` from Table S1 of the
[study supplement](https://doi.org/10.1093/nar/gku1341). Table S3 labels M35's
primers `515 & 805RA`; the deposited R1 starts match the degenerate DI F515A
sequence. The fixture retains 200/180 bases after primer removal to avoid the
lower-quality R2 tail while retaining V4 overlap. These choices are specific
to this accession; inspect the generated quality profiles before adapting them.
