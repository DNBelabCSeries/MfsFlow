use std::fs::File;
use std::io::{BufWriter, Write};

use anyhow::{Context, Result};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::Header;
use rustc_hash::FxHashMap;

use super::bam_output::bgzf_workers_per_file;
use super::{
    fixed_barcode_corrector, new_fastq_chunk_pool, process_mate_chunk_slice, recycle_mate_group,
    stream_group_chunks, write_flat_batch, BamOutput, BamWriteScratch, FqfilterArgs, FqfilterSpec,
    Q30Counters, DEFAULT_CHUNK_RECORDS,
};

pub fn run(args: FqfilterArgs) -> Result<()> {
    let spec_text = std::fs::read_to_string(&args.spec)
        .with_context(|| format!("Failed to read fqfilter spec {}", args.spec.display()))?;
    let spec: FqfilterSpec = serde_json::from_str(&spec_text)
        .with_context(|| format!("Failed to parse fqfilter spec {}", args.spec.display()))?;

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"HD")
            .push_tag(b"VN", "1.6")
            .push_tag(b"SO", "unsorted"),
    );
    let cl = if spec.command_line.is_empty() {
        "mfs-accel fqfilter"
    } else {
        spec.command_line.as_str()
    };
    header.push_record(
        HeaderRecord::new(b"PG")
            .push_tag(b"ID", "MfsFlow-fqfilter")
            .push_tag(b"PN", "MfsFlow-fqfilter")
            .push_tag(b"VN", "3.0")
            .push_tag(b"CL", cl),
    );

    let split = spec.fixed_barcode_split.as_ref();
    let corrector = fixed_barcode_corrector(args.split_fixed_barcodes, split, &spec.groups, 1)?;
    let max_mates = spec.groups.iter().map(|g| g.files.len()).max().unwrap_or(0);
    let background_threads = spec.threads.saturating_sub(1);
    let parallel_mates = max_mates > 1 && background_threads >= max_mates;
    let compression_budget = background_threads - if parallel_mates { max_mates } else { 0 };
    let mut writer = BamOutput::open(
        &spec.out_bam,
        split.map(|split| split.out_internal_bams[0].as_path()),
        &header,
        corrector.as_ref(),
        bgzf_workers_per_file(compression_budget, 1 + usize::from(split.is_some())),
    )?;

    let mut bc_stats: FxHashMap<Vec<u8>, u64> = FxHashMap::default();
    let mut q30_counters = Q30Counters::default();
    let mut bam_scratch = BamWriteScratch::default();
    let mut total = 0usize;
    let fastq_chunk_pool = new_fastq_chunk_pool();

    for group in &spec.groups {
        if spec.read_limit > 0 && total >= spec.read_limit {
            break;
        }
        let remaining = (spec.read_limit > 0).then(|| spec.read_limit - total);
        let n = stream_group_chunks(
            &group.files,
            group.fixed_bc.as_deref(),
            DEFAULT_CHUNK_RECORDS,
            parallel_mates,
            remaining,
            &fastq_chunk_pool,
            |chunk| {
                let out = process_mate_chunk_slice(
                    &chunk,
                    0..chunk.len(),
                    &spec.base_definitions,
                    &spec.patterns,
                    spec.bc_filter,
                    spec.umi_filter,
                    true,
                )?;
                for (bc, count) in out.bc_stats {
                    *bc_stats.entry(bc).or_insert(0) += count;
                }
                q30_counters.merge(&out.q30_counters);
                if !out.batch.is_empty() {
                    write_flat_batch(&mut writer, &mut bam_scratch, &out.batch)?;
                }
                recycle_mate_group(&fastq_chunk_pool, chunk);
                Ok(true)
            },
        )?;
        total += n;
    }

    drop(writer);

    {
        let mut f = BufWriter::new(File::create(&spec.out_bc_stats)?);
        for (bc, count) in &bc_stats {
            writeln!(f, "{}\t{}", String::from_utf8_lossy(bc), count)?;
        }
        f.flush()?;
    }

    let q30_stats = q30_counters.to_btree_map();
    {
        let mut f = BufWriter::new(File::create(&spec.out_q30_stats)?);
        writeln!(f, "metric\ttotal_bases\tq30_bases")?;
        for (metric, (total_bases, q30_bases)) in &q30_stats {
            writeln!(f, "{metric}\t{total_bases}\t{q30_bases}")?;
        }
        f.flush()?;
    }

    Ok(())
}
