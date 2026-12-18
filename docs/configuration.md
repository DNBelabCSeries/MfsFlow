# Configuration Reference

This document provides a complete reference for all configuration options in MfsFlow. New runs are configured through the command line; MfsFlow then writes a YAML snapshot that is reused by resume mode.

## Table of Contents

1. [Configuration Methods](#configuration-methods)
2. [Project Configuration](#project-configuration)
3. [Sample Configuration](#sample-configuration)
4. [Sequence Files Configuration](#sequence-files-configuration)
5. [Reference Configuration](#reference-configuration)
6. [Filtering Options](#filtering-options)
7. [Barcode Options](#barcode-options)
8. [Counting Options](#counting-options)
9. [Performance Options](#performance-options)
10. [Output Options](#output-options)
11. [Example Configurations](#example-configurations)

## Configuration Methods

### Method 1: Command-Line Arguments

```bash
mfsflow \
  --fastqs /path/to/fastqs \
  --genomeDir /path/to/reference \
  --sample SAMPLE_NAME \
  --plate 1 \
  --outdir /path/to/output \
  --threads 20
```

### Method 2: Generated YAML Configuration (for resume)

The CLI builds and writes `XPRESS_PROCESSING/config/run_config.yaml` from the
command-line options before starting the pipeline. Resume mode loads this file
directly and does not rebuild FASTQ groups or barcode tables:

```bash
mfsflow --resume --outdir /path/to/output --stage Mapping
```

See `mfsflow/yaml/example_config.yaml` (in source repo) for the available
configuration fields.

## Project Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `project` | string | (required) | Project name, used for naming output files |

### Command-Line Equivalent
- Set via `--sample` (used as project name)

### Example
```yaml
project: "Sample01"
```

## Sample Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `sample.sample_type` | string | "discover" | Generated internal field. Users select a barcode mode with the CLI options below; normally do not set this directly |
| `sample.sample_id` | string/int | "discover" | Generated internal field for built-in plate/manual modes; unused for automatic discovery and custom barcode tables |
| `barcodes.barcode_file` | string | "" | Path to custom barcode file (for `--expectBarcode` mode) |

### How to Select the Mode
- Omit `--plate`, `--manual`, and `--expectBarcode` to let the pipeline identify the built-in plate/manual barcode set automatically.
- Use `--plate 1` for a built-in automatic plate barcode list.
- Use `--manual "20,21,22"` for built-in manual barcode IDs.
- Use `--expectBarcode /path/to/barcodes.tsv` for a custom barcode table.

The corresponding `sample_type` value is written automatically into
`run_config.yaml` for reproducibility; it is an implementation field, not a
separate command-line option.

### Custom Barcode File Format (`--expectBarcode`)

When using `--expectBarcode`, you need to provide a TSV file with custom barcode sequences.

**Format**: TSV (tab-separated)

**Columns**:
| Column | Name | Description |
|--------|------|-------------|
| 1 | `wellID` | Well ID (e.g., A1, B2) |
| 2 | `umi_barcode` | UMI barcode sequence(s), multiple separated by commas |
| 3 | `internal_barcode` | Internal barcode sequence(s), multiple separated by commas |

**Example 1: With header row (recommended)**
```tsv
wellID	umi_barcode	internal_barcode
A1	ACGTACGTACGTACGTACGT	TGCAACGTACGTACGTACGT
A2	TGCATGCATGCATGCATGCA	ACGTTGCATGCATGCATGCA
```

**Example 2: Without header row**
```tsv
A1	ACGTACGTACGTACGTACGT	TGCAACGTACGTACGTACGT
A2	TGCATGCATGCATGCATGCA	ACGTTGCATGCATGCATGCA
```

**Example 3: Multiple barcodes per well (comma-separated)**
```tsv
wellID	umi_barcode	internal_barcode
A1	ACGTACGTACGTACGTACGT,TGCAACGTACGTACGTACGT	TGCAACGTACGTACGTACGT,ACGTTGCATGCATGCATGCA
A2	TGCATGCATGCATGCATGCA	ACGTTGCATGCATGCATGCA
```

**Notes**:
- Use **tab** as delimiter (not spaces or commas)
- Barcode sequences are case-insensitive (automatically converted to uppercase)
- Multiple barcodes in one column are separated by commas
- Header row is optional (if present, it will be automatically skipped)
- File extension can be `.tsv`, `.txt`, or any text format
- If every `wellID` follows unique 384-well plate coordinates (e.g., `A1–P24` or `P1A1–P1P24`), `<project>_custom_barcode_report.html` automatically renders the 384-well plate heatmap and Plate Overview instead of the sample-summary layout

**Creating the file**:
```bash
# Create using echo (note the -e flag and \t for tab)
echo -e "wellID\tumi_barcode\tinternal_barcode" > custom_barcodes.tsv
echo -e "A1\tACGTACGTACGTACGTACGT\tTGCAACGTACGTACGTACGT" >> custom_barcodes.tsv
echo -e "A2\tTGCATGCATGCATGCATGCA\tACGTTGCATGCATGCATGCA" >> custom_barcodes.tsv

# Verify the file
cat custom_barcodes.tsv
```

### Example
```yaml
sample:
  sample_type: auto  # discover, auto, manual, or custom
  sample_id: 1       # auto plate ID or "20,21,22" for manual; unused for custom
```

## Sequence Files Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `sequence_files.file1.name` | string | (required) | Path to first FASTQ file (R1) |
| `sequence_files.file1.base_definition` | list | [] | Base definition for file1 (e.g., `["cDNA(11-100)", "UMI(1-10)"]`) |
| `sequence_files.file2.name` | string | (required) | Path to second FASTQ file (R2) |
| `sequence_files.file2.base_definition` | list | [] | Base definition for file2 (e.g., `["cDNA(1-100)", "BC(101-120)"]`) |

### Command-Line Equivalent
- Set via `--fastqs` (directory containing FASTQ files)

### Base Definition Vocabulary
- `BC(n)`: Barcode of length n
- `UMI(n)`: UMI of length n
- `cDNA(n)`: cDNA of length n
- Ranges can be specified: `cDNA(11-100)`

### Example
```yaml
sequence_files:
  file1:
    name: /path/to/Sample01_R1.fq.gz
    base_definition:
      - "cDNA(11-100)"
      - "UMI(1-10)"
  file2:
    name: /path/to/Sample01_R2.fq.gz
    base_definition:
      - "cDNA(1-100)"
      - "BC(101-120)"
```

**Note**: Base definitions are typically auto-detected from read lengths. Manual specification is rarely needed.

## Reference Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `reference.STAR_index` | string | (required) | Path to STAR genome index directory |
| `reference.GTF_file` | string | (required) | Path to gene annotation file (`.gtf` or `.gtf.gz`) |
| `reference.additional_files` | string | null | Additional reference files (optional) |
| `reference.additional_STAR_params` | string | "--clip3pAdapterSeq CTGTCTCTTATACACATCT" | Additional STAR parameters |

### Command-Line Equivalent
- Set via `--genomeDir` (expects `star/` and `genes/genes.gtf` or `genes/genes.gtf.gz`)

### Example
```yaml
reference:
  STAR_index: /path/to/reference/star
  GTF_file: /path/to/reference/genes/genes.gtf
  additional_files: null
  additional_STAR_params: "--clip3pAdapterSeq CTGTCTCTTATACACATCT"
```

### Reference Database Layout

`--genomeDir` should point to a reference root directory with this layout:

```text
/path/to/reference/
├── star/              # STAR genome index directory
└── genes/
    └── genes.gtf      # Or genes.gtf.gz; gene annotation used for feature counting
```

The pipeline then resolves:

```yaml
reference:
  STAR_index: /path/to/reference/star
  GTF_file: /path/to/reference/genes/genes.gtf
```

Compatible reference databases include:

- DNBelab C Series references generated by `dnbc4tools`, as long as they contain a STAR index and a compatible GTF.
- 10x Genomics Cell Ranger references, as long as the STAR index directory and GTF are exposed in the expected paths or copied/symlinked to the layout above.
- Custom references built with STAR from a genome FASTA and GTF.

For Cell Ranger-style references, the annotation is usually under `genes/genes.gtf`
or `genes/genes.gtf.gz`; both are supported.
If the STAR index is stored in a different subdirectory, create a symlink named `star`
or set `reference.STAR_index` directly in the YAML config.

The report displays the transcriptome name from the reference path. For example,
`/path/to/reference/star` is shown as `reference`. You can override this by adding
one of these optional fields:

```yaml
reference:
  transcriptome_name: GRCh38_GENCODE_v44
```

## Filtering Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `filter_cutoffs.BC_filter.num_bases` | int | 4 | Number of bases under quality cutoff to filter BC |
| `filter_cutoffs.BC_filter.phred` | int | 5 | Phred score cutoff for BC filtering |
| `filter_cutoffs.UMI_filter.num_bases` | int | 3 | Number of bases under quality cutoff to filter UMI |
| `filter_cutoffs.UMI_filter.phred` | int | 5 | Phred score cutoff for UMI filtering |

### Example
```yaml
filter_cutoffs:
  BC_filter:
    num_bases: 4
    phred: 5
  UMI_filter:
    num_bases: 3
    phred: 5
```

### Recommendations
- **Stringent filtering**: `num_bases: 2`, `phred: 10`
- **Relaxed filtering**: `num_bases: 5`, `phred: 3`
- **Default**: Suitable for most MGI data

## Barcode Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `barcodes.barcode_num` | int | null | Number of top barcodes to use (null = auto-detect) |
| `barcodes.automatic` | bool | false | Enable automatic barcode selection |
| `barcodes.BarcodeBinning` | int | 1 | Hamming distance for barcode binning |
| `barcodes.discovery_min_winner_ratio` | number | null | Optional minimum matched-read ratio over the best eligible candidate of another barcode type in discovery mode. The discovery TSV records the ratio when available. |
| `barcodes.nReadsperCell` | int | 1 | Minimum reads per cell barcode |

### Example
```yaml
barcodes:
  barcode_num: null      # Auto-detect
  automatic: no          # Manual barcode selection
  BarcodeBinning: 1     # Hamming distance 1
  nReadsperCell: 1      # At least 1 read per cell
```

### BarcodeBinning Explanation
- `0`: No binning (exact match only)
- `1`: Bin barcodes within Hamming distance 1
- `2`: Bin barcodes within Hamming distance 2

**Recommendation**: Use `1` for most datasets. Use `0` only if you have perfect barcode sequences.

## Well QC Options

These options control the report's `Active wells` metric only. They do not
remove wells from the expression matrix or alter downstream counting. A well
must pass every enabled criterion. In PE mode, `min_reads` is measured in read
pairs. Set a value to `null` to disable that criterion.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `well_qc.min_reads` | int | 1000 | Minimum counted reads/read pairs per well |
| `well_qc.min_mapping_ratio` | float | 0.30 | Minimum MappingRatio, from 0 to 1 |
| `well_qc.min_genes` | int | 100 | Minimum exon plus intron detected genes |
| `well_qc.min_umis` | int | 100 | Minimum exon plus intron detected UMIs |

### Mode-specific defaults

The default thresholds above apply to **plate/auto** runs (including
`discover`), where the wells are a fixed plate layout that normally contains
empty wells. For **manual** and **custom** runs the wells are the user's own
explicit selection, so the thresholds are **disabled by default** — every
listed well counts as Active unless you configure `well_qc` explicitly. Any
explicitly configured `well_qc` value always overrides the mode-specific
default.

### Example
```yaml
well_qc:
  min_reads: 1000
  min_mapping_ratio: 0.30
  min_genes: 100
  min_umis: 100
```

`Expected wells` is the number of rows in `expect_id_barcode.tsv`, including
wells with no usable reads. `Active wells` is the subset that passes all
enabled thresholds. A missing metric fails its enabled criterion.

If **no** well passes the enabled thresholds, the report falls back to computing
the median cards across *all* wells (instead of Active wells) and shows a
warning banner, so a failed QC never looks like an empty run.

### Automatic Barcode Detection
If `barcode_num` is null and `automatic` is false, the pipeline will:
1. Count barcode frequencies
2. Identify knee point in cumulative fraction plot
3. Select barcodes above knee point

## Counting Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `counting_opts.introns` | bool | true | Count intronic reads (yes/no) |
| `counting_opts.strand` | int | 1 | Strand specificity: 0=unstranded, 1=positively stranded, 2=negatively stranded |
| `counting_opts.internal_strand` | int | 0 | Strand specificity for internal reads (override) |
| `counting_opts.Ham_Dist` | int | 1 | Hamming distance for UMI collapsing |
| `counting_opts.twoPass` | bool | false | Perform STAR two-pass mapping |
| `counting_opts.gene_body_max_reads` | int | 12000000 | Target mapped fragments for PE input, or reads for SE input, per read source. PE coverage uses the primary R1 record, matching zUMIs, and stable-hash sampling avoids coordinate-order bias. Use 0 to include all reads. The denominator is summary-based and can still include supplementary alignments (FLAG 0x800) that `--primary` does not filter; this affects sampling depth (curve smoothness), not bias direction. |
| `counting_opts.gene_body_sample_seed` | int | 42 | Seed for deterministic gene body coverage sampling |

### Example
```yaml
counting_opts:
  introns: yes
  strand: 1
  internal_strand: 0
  Ham_Dist: 1
  twoPass: no
```

### Strand Specificity
- `0`: Unstranded (e.g., Smart-seq2)
- `1`: Positively stranded (read matches gene strand)
- `2`: Negatively stranded (read is opposite to gene strand)

**MGI data**: Typically use `strand: 1`.

### Hamming Distance for UMI Collapsing
- `0`: No collapsing (exact UMI match only)
- `1`: Collapse UMIs within Hamming distance 1
- `2`: Collapse UMIs within Hamming distance 2

**Recommendation**: Use `1` for most datasets.

## Performance Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `performance_opts.stream_bc_correction` | bool | false | Stream barcode correction during Mapping instead of parallel pre-correction during Filtering |
| `performance_opts.direct_fixed_barcode_bam` | bool | true | For fixed samplesheet barcodes, use a compatible Rust accelerator to write corrected UMI and Internal BAMs directly. Discovery, Mapping-time correction, and dropping unassigned reads use the existing path. |
| `performance_opts.embedded_barcode_two_pass` | bool | false | For paired-end embedded barcodes and a known whitelist, first collect barcode and Q30 statistics without raw BAM, then reread FASTQs and write corrected BAMs using the existing bin map. Requires Rust streaming and barcode binning. Discovery, Mapping-time correction, and dropping unassigned reads continue through the standard path. |
| `performance_opts.drop_unassigned_bc` | bool | false | If enabled, drop reads without a matched well before STAR and retain their count in Unused BC statistics |
| `performance_opts.parallel_counting_postprocess` | bool | true | Process independent Internal/UMI featureCounts BAMs concurrently on platforms with `fork`; disable to reduce temporary BAM disk usage |
| `performance_opts.fused_counting_dge` | bool | true | Use Rust count-dge by default for hybrid counting when a compatible accelerator is available. Set false to run the original featureCounts and DGE stages. Two-pass and unsupported environments retain featureCounts. |
| `performance_opts.tmp_root` | string | null | Temporary root directory (e.g., `/local/scratch`) |
| `performance_opts.tool_cache` | string | null | Writable cache for bundled tools when the installed package is read-only |
| `performance_opts.min_free_gb` | number | 5 | Minimum free disk space required before execution |
| `performance_opts.disk_space_multiplier` | number | 4.0 | Estimated workspace requirement relative to FASTQ size |
| `performance_opts.max_dge_workers` | int | null | Optional upper bound for Python counting and UMI clustering workers and the Rust DGE worker pool. This limits concurrency rather than total memory usage. |
| `performance_opts.bam_sort_threads` | int | null | Overrides the number of additional final BAM sort threads in fused Counting. The automatic budget reserves threads for BAM tag preparation. |
| `performance_opts.bam_sort_memory_mb` | int | null | Approximate memory per sorting thread in MiB for the final BAM in fused Counting. Null initially budgets half of the detected job memory limit across sort threads, or uses the samtools default when the job limit is unknown. |
| `performance_opts.samtools_view_threads` | int | null | Extra BGZF workers for STAR's SAM input conversion. An explicit value shares `num_threads` with STAR. Zero disables extra BGZF workers. |
| `performance_opts.star_genome_load` | string | NoSharedMemory | Set to `LoadAndKeep` to reuse an index in shared memory on the same Linux node. Requires a STAR index with embedded splice junctions and single-pass mapping without additional reference sequences or junctions. STAR keeps this allocation until removed with `STAR --genomeDir INDEX --genomeLoad Remove`. |
| `performance_opts.mapping_timeout_sec` | number | null | Optional timeout for each corrector-to-STAR mapping stream; null disables it |
| `num_threads` | int | 30 | Number of threads to use |

### Command-Line Equivalent
- `--threads 20` → `num_threads: 20`
- `--tmpRoot /local/scratch` → `performance_opts.tmp_root: /local/scratch`
- `--embedded-barcode-two-pass` → `performance_opts.embedded_barcode_two_pass: true`
- `--samtools-view-threads 6` → `performance_opts.samtools_view_threads: 6`
- `--star-genome-load LoadAndKeep` → `performance_opts.star_genome_load: LoadAndKeep`
- `--bam-sort-threads 8 --bam-sort-memory-mb 1024` sets the final BAM sort to eight extra workers and approximately 1 GiB of memory per sorting thread.
- `--no_bam` (or `--no-bam`) → `make_sorted_bam: false` and `make_ub_bam: false` (skips writing the final gene-tagged/UB-corrected BAM and coordinate sort while still producing all expression matrices, H5AD, stats, and HTML report).

Automatic BAM sort memory uses the lowest limit available from Linux cgroups or the Slurm job allocation. The pipeline divides half of that limit by the actual sort worker count, with one worker used for the calculation when `samtools sort -@ 0` is selected. For example, a 64 GiB job with `-@ 15` starts with `-m 2184M`. Set `--bam-sort-memory-mb` to override the calculation. Immediately before sorting, the accelerator caps the automatic buffer at 75% of the smaller of available host memory and job memory minus its current RSS. Manual overrides take precedence. This estimate cannot account for every other process in a shared job. The pipeline log and report show the chosen value.

Fused Counting requests chromosome-bucketed sorting for multi-contig references when the combined STAR BAM size reaches 256 MiB. Set `MFSFLOW_BUCKET_SORT=0` to use piped sorting or `MFSFLOW_BUCKET_SORT=1` to request buckets even for smaller inputs. Both automatic and requested buckets require disk-backed scratch and enough estimated space. If the check fails, the accelerator pipes records to `samtools sort`. Each nonempty bucket, including unplaced records, is sorted separately before concatenation and indexing.

The accelerator estimates one tagged BAM at 1.5 times the combined STAR BAM size. Bucket sorting budgets up to three such copies in scratch for the raw buckets, the largest sorted bucket and sort spill. Piped sorting estimates one scratch copy. Allow another copy for the final BAM on a separate output device. On a shared device the peak estimate is three copies for buckets or two for piped sorting. Actual compression, quotas and concurrent jobs can change the space required.

`MFSFLOW_MATE_CACHE_RECORDS` defaults to 65536 per input. Beyond that many pending mates, new distant mates use BGZF offsets into the original seekable STAR BAM. Names and offsets still consume memory. Frequent seeks can slow down highly disordered input.

Set `MFSFLOW_PROFILE_BAM_WRITEBACK=1` to record read, tag, write and channel wait times. Concurrent durations overlap. Use wall time for elapsed time.

`logs/pipeline_resources.tsv` records average CPU cores alongside CPU seconds. The `scope` column distinguishes a whole stage from a command. Both measure the pipeline process tree over their respective time windows. Nested windows share one sampler and overlap, so do not add their totals. On Linux, `stage_tree_rss_mb` samples summed resident memory at section boundaries and every 0.5 seconds. Short peaks can be missed and shared pages can be counted twice. `rss_peak_mb` retains the historical lifetime high-water metric. Read and write bytes come from Linux process I/O counters including reaped children. Cached and network filesystem traffic may not appear. Missing metrics are blank. Resuming a run with the old header keeps its columns and adds the sampled metrics to details.

### Example
```yaml
performance_opts:
  stream_bc_correction: false
  direct_fixed_barcode_bam: true
  embedded_barcode_two_pass: false
  drop_unassigned_bc: false
  parallel_counting_postprocess: true
  fused_counting_dge: true
  samtools_view_threads: null
  star_genome_load: NoSharedMemory
  tmp_root: null          # or "/local/scratch"
  tool_cache: null        # or "/path/to/writable/mfsflow-tool-cache"
  max_dge_workers: null   # or a positive integer such as 8
  bam_sort_threads: null  # or a positive integer
  bam_sort_memory_mb: null # or MiB per sort thread, e.g. 1024
  mapping_timeout_sec: null # Optional timeout per mapping stream
num_threads: 30
```

### Rust Accelerator Fallback Switches (Advanced)
By default, MfsFlow uses the bundled Rust `mfs-accel` binary when available. For
debugging or parity checks against the Python/`featureCounts` implementation,
these optional boolean flags under `performance_opts` (all defaulting to `true`)
can be set to `false` in `run_config.yaml`:

- `use_rust_filtering`: Use `mfs-accel fqfilter` / `correct-bc` instead of the Python fallback
- `use_rust_streaming_filter`: Use `mfs-accel fqfilter-stream` to bypass `seqkit split2`
- `use_rust_fc_postprocess`: Use `mfs-accel fc-postprocess` (and allow `count-dge`)
- `use_rust_dge`: Use `mfs-accel dge` (and allow `count-dge`)

### Barcode Correction Mode
The default (`false`) corrects chunks in parallel during Filtering, then feeds
the corrected BAM chunks directly to STAR. This usually gives STAR a steadier
input stream and better CPU utilisation, at the cost of additional temporary
BAM files.

Enable streaming (`true`) only when temporary disk space is constrained. It
avoids corrected intermediate BAMs, but its single Python producer can limit
STAR throughput on high-core hosts.

### Choosing a temporary directory
Prefer a writable node-local SSD. For example, set `--tmpRoot /local/scratch` when that directory is available. A memory-backed directory such as `/dev/shm` uses job memory and has a separate capacity limit. Other stages can still place large files there.

When scratch is memory-backed or too small for estimated piped spill, the final BAM sort redirects spill to the output directory if it is on a separate disk-backed device with room for both spill and output. Otherwise, check the logged warnings. Estimated memory-backed storage is deducted from the job limit when tuning automatic sort buffers. Explicit sort memory overrides still take precedence. This check cannot prevent all out-of-memory or disk-full failures.

## Output Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `out_dir` | string | (required) | Output directory path |
| `make_stats` | bool | true | Generate stats files and plots |
| `make_h5ad` | bool | true | Generate .h5ad file |
| `make_sorted_bam` | bool | true | Generate sorted BAM file |
| `make_ub_bam` | bool | false | Generate UB-corrected BAM file |
| `which_Stage` | string | "Filtering" | Start from this stage |

### Runtime Preflight and Stage State

Before execution, MfsFlow validates required Python packages, external tools,
available disk space, GTF readability, STAR index completeness, and artifacts
required by the selected resume stage.

Disk checks can be tuned in `performance_opts`:

```yaml
performance_opts:
  min_free_gb: 5
  disk_space_multiplier: 4.0
```

Each successful stage writes an artifact manifest and success marker under:

```text
XPRESS_PROCESSING/logs/stages/<Stage>.manifest.json
XPRESS_PROCESSING/logs/stages/<Stage>.success
```

Starting from `Mapping`, `Counting`, or `Summarising` fails early when required
upstream artifacts are missing or empty.

### Command-Line Equivalent
- `--outdir /path/to/output` → `out_dir: /path/to/output`
- `--resume --stage Mapping` → reuse the saved config with `which_Stage: "Mapping"`

### Example
```yaml
out_dir: /path/to/output
make_stats: yes
make_h5ad: yes
make_sorted_bam: yes
make_ub_bam: no
which_Stage: Filtering
```

### Stage Selection
Available stages:
- `Filtering`: Start from beginning (default)
- `Mapping`: Skip filtering, start from mapping
- `Counting`: Skip filtering and mapping, start from counting
- `Summarising`: Skip to summarising stage

**Use case**: Resume failed runs from the last successful stage.

## Tool Paths

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `toolkit_directory` | string | "." | Path to MfsFlow toolkit directory |
| `read_layout` | string | "PE" | Read layout: "PE" (paired-end) or "SE" (single-end) |

### Example
```yaml
toolkit_directory: /path/to/MfsFlow
read_layout: PE
```

## Complete Example Configuration

See `mfsflow/yaml/example_config.yaml` (in source repo) for a complete example.

### Minimal Configuration (Auto Mode)
```yaml
project: "Sample01"
sample:
  sample_type: auto
  sample_id: 1
reference:
  STAR_index: /path/to/reference/star
  GTF_file: /path/to/reference/genes/genes.gtf
out_dir: /path/to/output
num_threads: 20
```

### Full Configuration (Manual Mode)
```yaml
project: "Sample01"
sample:
  sample_type: manual
  sample_id: "20,21,22,23,24"
reference:
  STAR_index: /path/to/reference/star
  GTF_file: /path/to/reference/genes/genes.gtf
  additional_STAR_params: "--clip3pAdapterSeq CTGTCTCTTATACACATCT"
out_dir: /path/to/output
num_threads: 30
filter_cutoffs:
  BC_filter:
    num_bases: 4
    phred: 5
  UMI_filter:
    num_bases: 3
    phred: 5
barcodes:
  barcode_num: null
  automatic: no
  BarcodeBinning: 1
  nReadsperCell: 1
well_qc:
  min_reads: 1000
  min_mapping_ratio: 0.30
  min_genes: 100
  min_umis: 100
counting_opts:
  introns: yes
  strand: 1
  internal_strand: 0
  Ham_Dist: 1
  twoPass: no
performance_opts:
  stream_bc_correction: false
  direct_fixed_barcode_bam: true
  drop_unassigned_bc: false
  parallel_counting_postprocess: true
  fused_counting_dge: true
  tmp_root: null
  bam_sort_threads: null
  bam_sort_memory_mb: null
make_stats: yes
make_h5ad: yes
make_sorted_bam: yes
make_ub_bam: no
which_Stage: Filtering
toolkit_directory: /path/to/MfsFlow
read_layout: PE
```

## Next Steps

After configuring:
1. Run the pipeline (see [User Guide](user_guide.md))
2. Check output files (see [Output Files](output.md))
3. Interpret results (see [User Guide - Interpreting Reports](user_guide.md#interpreting-reports))
