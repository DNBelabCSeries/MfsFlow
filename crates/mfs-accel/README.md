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

## Experimental featureCounts compatibility

`count-dge` includes Rust code derived from Subread's featureCounts
`readSummary.c`. The port targets the options used by MfsFlow and is tested
against its bundled featureCounts v2.1.1. Subread authorship and the upstream
revision are recorded in `src/feature_counts.rs`. The derived accelerator
build is distributed under GPL-3.0-or-later. See [COPYING](COPYING).

When generating a final UB BAM, the current Python runner uses the first BAM
pass to count eligible mapped reads and calculates sampled gene-body coverage
during the second pass. Older accelerator binaries and runs without a final
BAM use the precomputed sampling fraction.

For a paired-end comparison, prepare both outputs from the same STAR BAMs,
reference, whitelist, and options. For a sample, include both mates of each
selected read name. Compare decoded primary tags, all alignment identities,
and matrix entries with:

```sh
python crates/mfs-accel/tests/compare_count_dge.py baseline.bam fused.bam \
  --baseline-expression baseline/expression --candidate-expression fused/expression
```

For a single branch, compare the primary exon calls with `--tags XS XT XN`
against the original featureCounts BAM before intron assignment.
For runs with coverage sampling, compare the sampling fractions and coverage
arrays in `stats/<project>.read_stats.json` separately. The two paths can use
different sampling denominators. To include secondary and supplementary
records in the tag comparison, use `--all-assignment-tags`.

Set `MFSFLOW_PROFILE_BAM_WRITEBACK=1` when running fused Counting to log Pass 2
read and pairing time, tag preparation and coverage time, and BAM write time
for each source. With sorting enabled, BAM write time includes waiting for
the sort pipe. The separate sort-drain time covers the wait after input closes.
