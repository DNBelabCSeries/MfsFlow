# MfsFlow Analysis Workflow

本文档描述当前 MfsFlow 的实际分析链路。流程图中的 `R1/R2 pair` 在 PE 模式下表示一个测序片段，后续 read 统计按 fragment 代表记录计数，不把 R1 和 R2 简单相加。

## Overall Flow

```mermaid
flowchart TD
    A[CLI input<br/>FASTQ + reference + sample options] --> B[Build run configuration]
    B --> C[Create output layout<br/>config / logs / barcodes / intermediate / expression / stats / outs]
    C --> D[Create expected barcode tables<br/>manual / auto / custom / discover]
    D --> E[Write run_config.yaml]
    E --> F[Preflight checks]

    F --> F1[Python dependencies]
    F --> F2[External tools + executable permission + version probe]
    F --> F3[STAR index and GTF integrity]
    F --> F4[Disk space and resume input validation]
    F1 --> G{Start stage}
    F2 --> G
    F3 --> G
    F4 --> G

    G -->|Filtering| H
    G -->|Mapping resume| J
    G -->|Counting resume| L
    G -->|Summarising resume| N

    subgraph FILTERING[Filtering: FASTQ to tagged BAM chunks]
        H[Determine barcode source and FASTQ groups] --> H1{Rust streaming available?}
        H1 -->|Yes| H4[Rust FASTQ filtering]
        H1 -->|Fallback| H2[Parallel FASTQ chunks or direct grouped batches]
        H2 --> H4B[FASTQ filtering]
        H4 --> H5[Extract BC / UMI / cDNA<br/>check pattern and quality]
        H4B --> H5
        H5 --> H6{Eligible fixed samplesheet barcodes?}
        H6 -->|Yes| H15[Correct and write UMI/Internal BAM chunks directly]
        H6 -->|No| H7[Write raw tagged BAM<br/>merge barcode statistics and discover barcodes if needed]
        H7 --> H14{stream_bc_correction}
        H14 -->|false, default| H15
        H14 -->|true| H16[Keep raw chunks for Mapping-time correction]
    end
    H15 --> S1[Validate Filtering artifacts<br/>write manifest + success marker]
    H16 --> S1
    S1 --> J

    subgraph MAPPING[Mapping: tagged BAM to STAR aligned BAM]
        J[Prepare GTF and detect read length] --> J1[Build UMI producer]
        J --> J2[Build Internal producer]
        J1 --> J3{Input already corrected?}
        J2 --> J4{Input already corrected?}
        J3 -->|yes| J5[samtools cat BAM chunks]
        J3 -->|raw| J6[stream_corrector.py]
        J4 -->|yes| J7[samtools cat BAM chunks]
        J4 -->|raw| J8[stream_corrector.py]
        J5 --> J9[STAR UMI mapping]
        J6 --> J9
        J7 --> J10[STAR Internal mapping]
        J8 --> J10
        J9 --> J11[Unsorted UMI Aligned.out.bam]
        J10 --> J12[Unsorted Internal Aligned.out.bam]
    end
    J11 --> S2[Validate Mapping artifacts<br/>write manifest + success marker]
    J12 --> S2
    S2 --> L

    subgraph COUNTING[Counting: aligned BAM to matrices and tagged outputs]
        L[Prepare GTF and SAF] --> L1{Compatible fused hybrid path?}
        L1 -->|Default when supported| L2[Rust count-dge Pass 1<br/>read STAR BAMs and assign fragments]
        L2 --> L3[Aggregate reads and cluster UMIs by well and gene]
        L3 --> L4[Write MEX and Counting QC summaries]
        L3 -->|UB BAM requested| L5[Reread STAR BAMs in Pass 2<br/>write tags and sort if requested]
        L1 -->|Fallback| L6[featureCounts + DGE<br/>matrix-only path when eligible]
        L4 -->|make_h5ad| L7[Export H5AD]
    end
    L4 --> S3[Validate Counting outputs<br/>record actual backend in stage manifest]
    L5 --> S3
    L6 --> S3
    L7 --> S3
    S3 --> N

    subgraph SUMMARISING[Summarising: statistics and QC artifacts]
        N[Load read stats, per-well matrix summary, Q30 and coverage] --> N1[Generate per-well and global stats]
        N1 --> N2[Generate saturation and gene-body coverage]
        N2 --> N3[Write stats TSV / PDFs / QC JSON]
    end
    N3 --> S4[Validate Summarising artifacts<br/>write manifest + success marker]
    S4 --> R[Generate HTML report]

    R --> R1[Select auto or manual template<br/>custom uses auto for 384-well IDs]
    R1 --> R2[Embed QC, configured parameters and actual Counting backend]
    R2 --> R3[Export deliverables, run manifest and diagnostics to outs/]

    P[Failure at any stage] --> Q[Generate partial HTML report<br/>from completed artifacts, then return failure]
```

## Step-by-step Description

### 1. CLI and configuration

The command-line entry point parses the project name, FASTQ location, reference, thread count, barcode mode, and optional resume stage.

Configuration building then:

- detects SE/PE layout and whether the barcode is embedded in the read or supplied by a samplesheet;
- loads samplesheet FASTQ groups when applicable;
- creates the output directory tree;
- creates expected barcode tables for manual, auto, custom, or discover mode;
- writes the persisted `config/run_config.yaml` used by every later subprocess.

Important barcode paths:

- **Embedded barcode**: BC is extracted from the configured read bases, then detected/corrected against the expected table.
- **Samplesheet barcode**: BC is injected from each samplesheet row; it is not extracted from R1/R2.
- **Samplesheet + discover**: discovery is delayed until `BCstats.txt` exists, so manual/auto selection uses real read counts rather than the number of samplesheet rows.

### 2. Preflight

Before running an analysis stage, MfsFlow checks:

1. required Python packages for the selected starting stage;
2. executable availability and runtime probes for `samtools`, `pigz`, `STAR`, `featureCounts`, and optionally `seqkit`;
3. STAR index files and GTF readability;
4. available disk space on the output and temporary-file filesystems;
5. manifests and artifacts required by a resumed stage.

The preflight also persists any resolved executable fallback, such as the pigz compatibility path.

### 3. Filtering

Filtering converts FASTQ records into tagged BAM chunks.

Rust filtering or its Python fallback processes synchronized R1/R2 records. For each PE pair it:

- extracts BC, UMI, and cDNA according to the base definition;
- checks sequence patterns;
- applies BC and UMI quality thresholds;
- writes barcode and UMI tags to BAM;
- records one pair-level count in `BCstats.txt` for accepted records;
- records Q30 base statistics.

Eligible fixed samplesheet barcodes can be corrected during Rust filtering and written directly to UMI/Internal BAM chunks. Other modes write raw tagged chunks, merge barcode/Q30 statistics, perform discovery when required, and either:

- corrects barcode tags immediately and produces separate UMI/Internal BAM chunks; or
- keeps raw tagged chunks for streaming correction during Mapping.

Main temporary outputs are under `intermediate/tmp_merge/`.

### 4. Mapping

Mapping runs separately for UMI reads and Internal reads. It prepares the final GTF, determines the target read length, and feeds STAR through one of two producers:

- `samtools cat` for already corrected BAM chunks;
- `stream_corrector.py` for raw chunks when streaming correction is enabled.

STAR runs sequentially for the UMI and Internal branches. Its normal output is an unsorted BAM, because STAR is configured with `--outSAMtype BAM Unsorted`.

Main outputs:

- `<project>.filtered.tagged.umi.Aligned.out.bam`
- `<project>.filtered.tagged.internal.Aligned.out.bam`

### 5. Counting and DGE

The default `hybrid` strategy uses Rust `mfs-accel count-dge` when the
compatible accelerator is available and fused Counting is enabled.

- **Pass 1** reads the STAR BAMs directly, assigns paired fragments to exons
  first and attempts intron assignment where eligible. It aggregates counts
  and QC, then clusters UMIs by well and gene and writes sparse MEX matrices.
- **Pass 2** runs when a UB BAM is requested. It rereads the STAR BAMs, writes
  the assignment and corrected UMI tags, and streams records to `samtools sort`
  when a sorted BAM is requested. This path writes the final BAM and its
  index without featureCounts or GeneTagged intermediate BAMs. Sorting may
  use spill files under `performance_opts.tmp_root`.
- H5AD export is controlled separately by `make_h5ad`.

An incompatible or disabled accelerator, or the `two_pass` counting
strategy, uses featureCounts and DGE. The fallback can run in matrix-only mode
when eligible. The Counting manifest records the backend that completed the job.

### 6. Summarising

The statistics stage reads the Counting QC outputs and reuses the per-well matrix summary when available. It produces:

- per-well read and mapping statistics;
- gene/UMI counts and QC summaries;
- saturation tables and plots;
- gene-body coverage data and plots;
- feature distribution statistics;
- summary TSV/JSON/PDF artifacts used by the report.

### 7. HTML report

The CLI generates the report after the pipeline stages complete. The report selects the manual or auto template (`--expectBarcode` outputs `<project>_custom_barcode_report.html`, and automatically switches to the 384-well plate `auto` template when all custom `wellID`s follow unique 384-well coordinates such as `A1–P24` or `P1A1–P1P24`) and embeds data for:

- overview metrics;
- plate/well maps;
- active and non-active well status;
- per-well QC distributions;
- per-well sortable statistics;
- sequencing quality, saturation, gene-body coverage, and feature distributions;
- requested settings, the backend recorded in the successful Counting manifest,
  and effective final BAM sort settings for fused runs that produced a sorted BAM.

`outs/run_manifest.json` includes the same Counting execution metadata.
`outs/diagnostics/stages/` contains the stage manifests. Set
`MFSFLOW_PROFILE_BAM_WRITEBACK=1` to include Pass 2 timings in
`outs/diagnostics/logs/pipeline.log`. Older runs without execution metadata
display “Not recorded” for the backend.

If a stage fails, the same report path is attempted with `_analysis_failed=true`, so completed artifacts can still be inspected. The original pipeline exception is then returned to the caller.

## Resume and Validation

After Filtering, Mapping, Counting, and Summarising, the pipeline writes:

- `logs/stages/<Stage>.manifest.json`: artifact list, sizes, timestamps, and configuration digest;
- `logs/stages/<Stage>.success`: success marker.

Before a later-stage resume, MfsFlow validates the corresponding earlier manifests. If an artifact is missing, modified, unreadable, or inconsistent with the saved configuration, resume is rejected instead of silently using partial data.

## Main Output Locations

| Location | Purpose |
| --- | --- |
| `XPRESS_PROCESSING/config/` | persisted YAML and expected barcode tables |
| `XPRESS_PROCESSING/logs/` | pipeline log, timing log, stage manifests and success markers |
| `XPRESS_PROCESSING/barcodes/` | barcode discovery, detection, and matching results |
| `XPRESS_PROCESSING/intermediate/` | temporary BAM/FASTQ and DGE stores |
| `XPRESS_PROCESSING/expression/` | MEX matrices and optional H5AD |
| `XPRESS_PROCESSING/stats/` | TSV, JSON, saturation, coverage, and feature statistics |
| sibling `outs/` | final HTML report and selected deliverables |

