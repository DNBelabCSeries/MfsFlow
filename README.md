# MfsFlow

**MfsFlow** is a comprehensive and flexible pipeline designed for processing high-sensitivity full-length transcriptome data. It is optimized for MGI sequencing chemistry and provides an end-to-end workflow from raw FASTQ data to gene expression quantification.

## 🌟 Features

- **End-to-End Pipeline**: Complete workflow including filtering, mapping, counting, and statistical analysis
- **Dual & Custom Plate Reports**: Automatic 384-well plate and manual report layouts (plate-formatted `--expectBarcode` tables automatically render with the 384-well plate heatmap)
- **Flexible Barcode Modes**: Support for plate-based, manual, custom, and discovery barcode modes
- **Rust-Accelerated Processing**: Streaming FASTQ filtering (`mfs-accel fqfilter-stream`), in-stream/parallel barcode correction, and fused Counting + DGE (`mfs-accel count-dge`)
- **Detailed Reporting**: Comprehensive HTML reports with interactive plots and QC metrics
- **MEX & H5AD Output**: Standard MEX format and AnnData (H5AD) for seamless downstream analysis

## 📋 Prerequisites

Ensure you have the following installed on your system:

### System Requirements
- **Python 3.8+**
- **Linux** environment (recommended and supported for production; macOS requires compatible external bioinformatics tools)

### Bundled Tools
MfsFlow comes with bundled bioinformatics tools in the `mfsflow/software/` directory:
- **STAR**: For genome alignment
- **Samtools**: For BAM file manipulation
- **Pigz**: For parallel gzip compression
- **Seqkit**: For FASTQ manipulation
- **FeatureCounts** (from Subread): Fallback read counting
- **mfs-accel**: Statically linked Linux x86_64 Rust accelerator bundled under `mfsflow/software/mfs-accel` (accelerates Filtering, Counting, and DGE by default)

The pipeline automatically resolves these tools from the `mfsflow/software/` directory on Linux systems. No manual installation required.
On macOS, install compatible native versions of these tools separately and make
them available on `PATH`.

At startup MfsFlow runs a real compression probe for `pigz`, not only a version
check. If the bundled binary cannot load the host's zlib, it falls back to a
working system `pigz` or the packaged compatibility implementation. The latter
is slower and is used only as a last resort.

### Python Dependencies
Install via pip:
```bash
pip install -r requirements.txt
```

Required Python packages:
- PyYAML>=5.1
- pysam>=0.21
- numpy>=1.20
- pandas>=1.3
- scipy>=1.7
- matplotlib>=3.5
- anndata>=0.8
- h5py>=3.1
- Pillow>=9.0

**Note**: All packages use open version ranges for maximum compatibility. If you encounter dependency conflicts, you can adjust versions as needed.

## 🚀 Installation

### 1. Clone the Repository
```bash
git clone https://github.com/DNBelabCSeries/MfsFlow.git
cd MfsFlow
```

### 2. Install Python Dependencies
```bash
pip install -r requirements.txt
```

### 3. Install in Development Mode (Optional)
```bash
pip install .
```

This will install the `mfsflow` command-line tool.

### 4. Set Up External Tools
On **Linux**, the bundled tools under `mfsflow/software/` are prepended to `PATH` automatically — no manual installation is needed.

Reference databases can be built with STAR directly, or prepared from compatible
DNBelab C Series (`dnbc4tools`) and Cell Ranger references. The expected layout is
`<genomeDir>/star` for the STAR index and `<genomeDir>/genes/genes.gtf` or
`<genomeDir>/genes/genes.gtf.gz` for the GTF.

## 📚 Quick Start

### Basic Usage

Run the analysis pipeline with the installed `mfsflow` CLI:

```bash
mfsflow \
  --fastqs /path/to/fastq_dir \
  --genomeDir /path/to/reference \
  --sample SAMPLE_NAME \
  --outdir /path/to/output \
  --threads 20
```

Or use the legacy compatibility launcher from a source checkout:

```bash
python3 run_analysis_pipeline.py \
  --fastqs /path/to/fastq_dir \
  --genomeDir /path/to/reference \
  --sample SAMPLE_NAME \
  --outdir /path/to/output \
  --threads 20
```

### Input Modes

The pipeline supports two input modes based on read structure:

1. **R2 is 20bp longer than R1**: The last 20bp of R2 are treated as the read barcode
2. **R1 and R2 have the same length**: Provide `--samplesheet`; barcode is assigned per FASTQ pair

#### Samplesheet Format (Equal-Length R1/R2)

```csv
read1,read2,barcode
A_R1.fq.gz,A_R2.fq.gz,ACGTACGTACGTACGTACGT
B_R1.fq.gz,B_R2.fq.gz,TGCATGCATGCATGCATGCA
```

### Barcode Modes

Choose one of the following barcode selection modes:

```bash
# Plate mode (automatic barcode list)
--plate 1

# Manual mode (specify barcode IDs)
--manual 20,21,22,23,24

# Custom barcode file
--expectBarcode barcodes.tsv

# No mode specified → barcode discovery (default)
# Automatically infers plate/manual barcode set from observed reads
```

**Note**: When `--manual`, `--plate`, or `--expectBarcode` is specified, barcode detection is strict — if none of the expected barcodes are observed, the run stops. When no mode is specified, the pipeline automatically runs barcode discovery: it compares observed read barcodes against the bundled manual/plate barcode lists with exact/Hamming-1 matching, writes a discovery report, then continues with the inferred barcode set.

## 📖 Documentation

Comprehensive documentation is available in the `docs/` directory:

- [**User Guide**](docs/user_guide.md): Detailed usage instructions and workflow explanation
- [**Installation Guide**](docs/installation.md): Step-by-step installation instructions
- [**Configuration Reference**](docs/configuration.md): Complete configuration options
- [**Output Files**](docs/output.md): Description of all output files
- [**Result Usage**](docs/output.md#expression-files): How to read H5AD and MEX outputs
- [**Troubleshooting**](docs/troubleshooting.md): Common issues and solutions
- [**Architecture**](docs/architecture.md): Technical architecture and design

## 📁 Output Structure

Results are saved under your specified `out_dir`:

```
output_directory/
├── XPRESS_PROCESSING/
│   ├── config/              # Generated run configuration and expected barcode tables
│   ├── logs/               # Pipeline logs
│   ├── barcodes/           # Kept barcodes, barcode binning, and discovery report
│   ├── expression/         # MEX matrices and <project>.h5ad
│   ├── stats/              # QC tables, Q30 statistics, and plots
│   ├── intermediate/       # Temporary BAM and split FASTQ working files
│   └── *.bam              # Final UB-corrected sorted BAM
└── outs/                   # Final reports and customer-facing outputs
    ├── <project>_auto_plate_report.html      # Automatic plate report
    ├── <project>_manual_report.html          # Manual report
    ├── <project>_custom_barcode_report.html  # Custom barcode report (auto-uses 384-well plate layout when wellIDs match A1–P24 / P1A1–P1P24)
    ├── expression/         # H5AD and MEX matrices
    ├── stats/              # QC tables and plots
    ├── bam/                # Final UB-corrected BAM and index
    ├── config/             # Run config and expected barcode table
    ├── diagnostics/        # Logs, stage manifests, and barcode diagnostics
    └── run_manifest.json   # Successful export completion record
```

### Final Deliverables (`outs/`)

| Directory / File | Description | Downstream Usage |
| :--- | :--- | :--- |
| `expression/<project>.h5ad` | Standard AnnData object (`X` defaults to `inex_umi`; `layers` include `exon_umi`, `intron_umi`, `inex_umi`, `exon_read`, `intron_read`, `inex_read`) and cell/gene metadata | Scanpy (`sc.read_h5ad`), Seurat (via `anndata` / `SeuratDisk`) |
| `expression/<project>.*.{umi,read}/` | 6 10x-compatible MEX sparse matrices (`exon`/`intron`/`inex` × `umi`/`read`, each with `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`) | Seurat (`Read10X`), Cell Ranger tools |
| `bam/*.bam` & `*.bai` | Final coordinate-sorted, indexed BAM with `CB`, `UB`, `GX`, `GN`, `RE`, `SR` tags (plus `XS`, `XT`, `XN` exon assignment tags) | IGV visualization, isoform reconstruction, custom pileups |
| `<project>_*_report.html` | Standalone interactive HTML report (`auto_plate_report`, `manual_report`, or `custom_barcode_report`) with plate/sample layouts, QC metrics, and saturation curves | Browser inspection, project delivery |
| `stats/` | TSV tables, JSON summaries, and PDF charts covering Q30 scores, cell yield, mapping rates, gene-body coverage, and sequencing saturation | Downstream QC and meta-analysis |
| `run_manifest.json` | Execution summary, Counting backend metadata, artifact manifest, and SHA-256 checksums (for files up to 64 MiB) | Provenance and data integrity audits |


MfsFlow supports resuming interrupted runs from intermediate stages. After a run
finishes, final deliverables are exported into `outs/` while the working artifacts
remain in `XPRESS_PROCESSING/` for validation and recovery.

Before each run, MfsFlow checks Python dependencies, required external tools,
disk space, reference integrity, and resume-stage inputs. Successful stages
write artifact manifests and `.success` markers under
`XPRESS_PROCESSING/logs/stages/`.

## 🔧 Advanced Usage

### Resume from a Specific Stage

```bash
mfsflow \
  --outdir /path/to/output \
  --resume \
  --stage Mapping
```

Resume always reuses the saved inputs, barcode table, reference, and analytical
parameters from `XPRESS_PROCESSING/config/run_config.yaml`. `--threads` and
`--tmpRoot` may be supplied to change execution resources only.

Available stages: `Filtering`, `Mapping`, `Counting`, `Summarising`

### Use Temporary Directory in Memory

```bash
mfsflow \
  --fastqs /path/to/fastq_dir \
  --genomeDir /path/to/reference \
  --sample SAMPLE_NAME \
  --plate 1 \
  --outdir /path/to/output \
  --threads 20 \
  --tmpRoot /local/scratch
```


## 📊 Reference Genome Preparation

### Build STAR Index

Download the genome sequence (FASTA) and gene annotation (GTF) files from [GENCODE](https://www.gencodegenes.org).

```bash
mkdir -p /path/to/reference/star /path/to/reference/genes
cp /path/to/genes.gtf /path/to/reference/genes/genes.gtf

STAR --runMode genomeGenerate \
     --genomeDir /path/to/reference/star \
     --genomeFastaFiles /path/to/genome.fa \
     --sjdbGTFfile /path/to/reference/genes/genes.gtf \
     --runThreadN 20
```

Use `--genomeDir /path/to/reference` for analysis. The pipeline accepts `genes/genes.gtf` or `genes/genes.gtf.gz` alongside the `star/` index. See [compatible reference layouts](docs/configuration.md#reference-database-layout).

## 🤝 Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## 📄 License

The MfsFlow Python package is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

The bundled standalone `mfs-accel` executable (which includes exon assignment code derived from Subread `featureCounts`) is distributed under the GNU General Public License v3.0 or later (`GPL-3.0-or-later`). Full source code is located in [`crates/mfs-accel/`](crates/mfs-accel), and the license text is provided in [`crates/mfs-accel/COPYING`](crates/mfs-accel/COPYING) and [`mfsflow/software/mfs-accel.COPYING`](mfsflow/software/mfs-accel.COPYING).

## 📧 Contact

For questions, bug reports, or feature requests, please open an issue on GitHub.

---

**Version**: 1.0.0  
**Last Updated**: 2026-12-08
