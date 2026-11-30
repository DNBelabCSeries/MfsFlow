# mfs-accel

High-performance Rust accelerator CLI for MfsFlow hot-path stages.

## Subcommands

- `fc-postprocess`: Native replacement for `mfsflow/scripts/run_featurecounts.py`'s
  `process_bam_and_calculate_stats` (exon/intron tag resolution, 100kb-binned
  intron assignment, deterministic `blake2b` gene-body coverage projection,
  and per-well `read_stats.json` generation).
- `fqfilter`: Native replacement for `mfsflow/scripts/fqfilter.py` (supports
  plain and `.gz` FASTQ inputs, mate sync checks, Smart-seq3 pattern/Hamming
  matching, Q30/BCstats aggregation, and `level 1` raw tagged BAM output).
- `fqfilter-stream`: Parallel streaming replacement for `split_fastq` + `fqfilter.py`
  (reads original `.fq.gz` pairs directly and writes sharded `.raw.tagged.bam` files).
- `correct-bc`: Native replacement for `mfsflow/scripts/correct_BCtag.py`
  (barcode correction, UMI/internal sequence adjustment, `--drop-unassigned`
  filtering, and `unused_bc_stats.json` accounting).
- `dge`: Parallel replacement for `mfsflow/scripts/dge_analysis.py` (indexed BAM
  pass-1 counting, Hamming UMI clustering, MEX + saturation/QC JSON export, and
  parallel `UB`-corrected BAM output).

## Build & Test

```bash
cargo test --locked --manifest-path crates/mfs-accel/Cargo.toml
cargo build --release --locked --manifest-path crates/mfs-accel/Cargo.toml
```
