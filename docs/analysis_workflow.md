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
        H[Determine barcode source and FASTQ groups] --> H1{Input layout}
        H1 -->|Normal FASTQ or few large files| H2[SeqKit split into FASTQ chunks]
        H1 -->|Samplesheet + many small FASTQ files| H3[Weighted direct batches<br/>skip physical split]
        H2 --> H4[fqfilter.py in parallel]
        H3 --> H4
        H4 --> H5[Extract BC / UMI / cDNA<br/>check pattern and quality]
        H5 --> H6[Write raw tagged BAM<br/>BCstats and Q30 statistics]
        H6 --> H7[Merge BCstats and Q30 statistics]
        H7 --> H8{Barcode mode}
        H8 -->|Samplesheet + discover| H9[Use BCstats read counts<br/>choose manual or auto barcode set]
        H8 -->|Samplesheet + manual/auto| H10[Use samplesheet barcode mapping]
        H8 -->|Embedded barcode + discover| H11[Barcode discovery and detection]
        H8 -->|Embedded barcode + fixed mode| H12[Barcode detection / expected table]
        H9 --> H13[Barcode correction]
        H10 --> H13
        H11 --> H13
        H12 --> H13
        H13 --> H14{stream_bc_correction}
        H14 -->|false, default| H15[correct_BCtag.py<br/>write UMI and Internal BAM chunks]
        H14 -->|true| H16[Keep raw tagged BAM chunks<br/>correct during Mapping]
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
        L[Prepare feature annotation and SAF] --> L1[featureCounts on UMI BAM]
        L --> L2[featureCounts on Internal BAM]
        L1 --> L3[Exon / assignment tags / summary]
        L2 --> L3
        L3 --> L4[Python FC-BAM post-processing<br/>gene tags, read stats, coverage]
        L4 --> L5[Build GeneTagged BAM<br/>usually still unsorted]
        L5 --> L6{Coordinate index available?}
        L6 -->|yes| L7[Use indexed BAM]
        L6 -->|SO:unsorted or no index| L8[samtools sort temporary BAM<br/>build temporary index]
        L7 --> L9[DGE pass 1 by chromosome chunks]
        L8 --> L9
        L9 --> L10[Persist count bundles in SQLite temp store]
        L10 --> L11[Bounded parallel UMI clustering<br/>correction and saturation counts]
        L11 --> L12[Write MEX matrices<br/>exon / intron / exon+intron]
        L12 --> L13{Optional outputs}
        L13 -->|make_h5ad| L14[Export H5AD]
        L13 -->|make_sorted_bam or make_ub_bam| L15[Write UB-corrected BAM<br/>and index when requested]
    end
    L14 --> S3[Validate Counting artifacts<br/>matrix structure and manifest + success marker]
    L15 --> S3
    L12 --> S3
    S3 --> N

    subgraph SUMMARISING[Summarising: statistics and QC artifacts]
        N[Load read stats, matrices, Q30 and coverage] --> N1[Generate per-well and global stats]
        N1 --> N2[Generate saturation and gene-body coverage]
        N2 --> N3[Write stats TSV / PDFs / QC JSON]
    end
    N3 --> S4[Validate Summarising artifacts<br/>write manifest + success marker]
    S4 --> R[Generate HTML report]

    R --> R1[Select auto or manual template]
    R1 --> R2[Embed summary, plate maps, QC plots and per-well tables]
    R2 --> R3[Move deliverables to outs/]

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

`fqfilter.py` processes synchronized R1/R2 records. For each PE pair it:

- extracts BC, UMI, and cDNA according to the base definition;
- checks sequence patterns;
- applies BC and UMI quality thresholds;
- writes barcode and UMI tags to BAM;
- records one pair-level count in `BCstats.txt` for accepted records;
- records Q30 base statistics.

The stage then merges barcode/Q30 statistics, performs barcode discovery when required, and either:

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

Counting has two logical parts.

**Feature assignment and statistics**

- builds SAF annotation from the final GTF;
- runs featureCounts on UMI and Internal BAMs;
- assigns Exon, Intron, Intergenic, Ambiguity, and Unmapped categories;
- keeps read-level tags such as `CB`, `UR/UB`, `GX`, and `RE`;
- accumulates pair-aware per-well read statistics and gene-body coverage;
- writes the combined GeneTagged BAM.

**DGE matrix generation**

- detects whether the GeneTagged BAM is already indexed;
- if it is `SO:unsorted`, sorts a temporary coordinate-sorted copy and indexes it;
- performs chromosome/chunk-based pass-1 counting;
- stores large intermediate count bundles in a temporary SQLite store;
- clusters UMIs with bounded worker scheduling;
- writes exon, intron, and exon+intron matrices in 10x-compatible MEX format;
- optionally exports H5AD and UB-corrected BAM outputs.

### 6. Summarising

The statistics stage reads the durable outputs from Counting and produces:

- per-well read and mapping statistics;
- gene/UMI counts and QC summaries;
- saturation tables and plots;
- gene-body coverage data and plots;
- feature distribution statistics;
- summary TSV/JSON/PDF artifacts used by the report.

### 7. HTML report

The CLI generates the report after the pipeline stages complete. The report selects the manual or auto template and embeds data for:

- overview metrics;
- plate/well maps;
- active and non-active well status;
- per-well QC distributions;
- per-well sortable statistics;
- sequencing quality, saturation, gene-body coverage, and feature distributions;
- configuration and output summaries.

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

