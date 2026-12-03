use std::fs::File;
use std::io::{BufRead, BufWriter, Write};

use anyhow::{Context, Result};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::Header;
use rustc_hash::FxHashMap;

use super::{
    add_q30_slot, bc_stats_inc, check_qual, extract_seq, fixed_barcode_corrector, hamming_within,
    open_fastq_reader, read_mate_group_records, write_bam_record, BamOutput, BamWriteScratch,
    BarcodeTags, FqfilterArgs, FqfilterSpec, Q30Counters,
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
    let mut writer = BamOutput::open(
        &spec.out_bam,
        split.map(|split| split.out_internal_bams[0].as_path()),
        &header,
        corrector.as_ref(),
        if args.split_fixed_barcodes {
            0
        } else {
            spec.threads.max(1)
        },
    )?;

    let mut bc_stats: FxHashMap<Vec<u8>, u64> = FxHashMap::default();
    let mut q30_counters = Q30Counters::default();
    let mut total: usize = 0;
    let mut plus_buf = Vec::with_capacity(256);
    let mut bam_scratch = BamWriteScratch::default();

    let mut final_bc = Vec::new();
    let mut final_bc_q = Vec::new();
    let mut final_umi = Vec::new();
    let mut final_umi_q = Vec::new();

    'groups: for group in &spec.groups {
        if spec.read_limit > 0 && total >= spec.read_limit {
            break;
        }
        if group.files.is_empty() {
            continue;
        }

        let mut readers: Vec<Box<dyn BufRead>> = Vec::with_capacity(group.files.len());
        let mut labels: Vec<String> = Vec::with_capacity(group.files.len());
        for path in &group.files {
            readers.push(open_fastq_reader(path)?);
            labels.push(path.display().to_string());
        }

        let mut record_number = 0usize;
        loop {
            if spec.read_limit > 0 && total >= spec.read_limit {
                break 'groups;
            }
            record_number += 1;
            let Some(records) =
                read_mate_group_records(&mut readers, &labels, record_number, &mut plus_buf)?
            else {
                break;
            };

            total += 1;

            final_bc.clear();
            final_bc_q.clear();
            final_umi.clear();
            final_umi_q.clear();
            let mut final_cdna1 = Vec::new();
            let mut final_cdna1_q = Vec::new();
            let mut final_cdna2 = Vec::new();
            let mut final_cdna2_q = Vec::new();

            let mut go_ahead = true;
            let mut layout_pe = false;

            for (i, rec) in records.iter().enumerate() {
                let mate_q30 = q30_counters.mate_mut(i);
                add_q30_slot(&mut mate_q30.all, &rec.qual);

                let mut ss3_no_pattern = false;
                if let Some(Some(pat)) = spec.patterns.get(i) {
                    let pat_bytes = pat.seq.as_bytes();
                    if pat_bytes == b"ATTGCGCAATG" {
                        let prefix = if rec.seq.len() >= pat_bytes.len() {
                            &rec.seq[..pat_bytes.len()]
                        } else {
                            &rec.seq[..]
                        };
                        if !hamming_within(prefix, pat_bytes, pat.max_mm) {
                            ss3_no_pattern = true;
                        }
                    } else if !rec.seq.starts_with(pat_bytes) {
                        go_ahead = false;
                    }
                }

                let def = spec
                    .base_definitions
                    .get(i)
                    .context("Missing base_definition for read mate")?;
                let extracted = extract_seq(&rec.seq, &rec.qual, def, ss3_no_pattern);

                add_q30_slot(&mut mate_q30.bc, &extracted.bc_qual);
                add_q30_slot(&mut mate_q30.umi, &extracted.umi_qual);
                add_q30_slot(&mut mate_q30.cdna, &extracted.cdna_qual);

                final_bc.extend_from_slice(&extracted.bc_seq);
                final_bc_q.extend_from_slice(&extracted.bc_qual);
                final_umi.extend_from_slice(&extracted.umi_seq);
                final_umi_q.extend_from_slice(&extracted.umi_qual);

                if i == 0 {
                    final_cdna1 = extracted.cdna_seq;
                    final_cdna1_q = extracted.cdna_qual;
                } else {
                    final_cdna2 = extracted.cdna_seq;
                    final_cdna2_q = extracted.cdna_qual;
                    layout_pe = true;
                }
            }

            if !go_ahead {
                continue;
            }

            if let Some(ref fixed) = group.fixed_bc {
                if !fixed.is_empty() {
                    final_bc.clear();
                    final_bc.extend_from_slice(fixed.as_bytes());
                    final_bc_q.resize(final_bc.len(), b'I');
                    final_bc_q.fill(b'I');
                }
            }

            if !check_qual(&final_bc_q, spec.bc_filter[0], spec.bc_filter[1]) {
                continue;
            }
            if !check_qual(&final_umi_q, spec.umi_filter[0], spec.umi_filter[1]) {
                continue;
            }

            bc_stats_inc(&mut bc_stats, &final_bc);

            let raw_rid = records[0]
                .header
                .split(|&b| b == b' ' || b == b'\t')
                .next()
                .unwrap_or(&records[0].header);
            let qname = raw_rid.strip_prefix(b"@").unwrap_or(raw_rid);

            let bc_str = String::from_utf8_lossy(&final_bc);
            let bc_q_str = String::from_utf8_lossy(&final_bc_q);
            let umi_str = String::from_utf8_lossy(&final_umi);
            let umi_q_str = String::from_utf8_lossy(&final_umi_q);
            let tags = BarcodeTags {
                bc: &bc_str,
                umi: &umi_str,
                bc_q: &bc_q_str,
                umi_q: &umi_q_str,
            };

            if !layout_pe {
                write_bam_record(
                    &mut writer,
                    &mut bam_scratch,
                    qname,
                    4,
                    &final_cdna1,
                    &final_cdna1_q,
                    &tags,
                )?;
            } else {
                write_bam_record(
                    &mut writer,
                    &mut bam_scratch,
                    qname,
                    77,
                    &final_cdna1,
                    &final_cdna1_q,
                    &tags,
                )?;
                write_bam_record(
                    &mut writer,
                    &mut bam_scratch,
                    qname,
                    141,
                    &final_cdna2,
                    &final_cdna2_q,
                    &tags,
                )?;
            }
        }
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
