use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::Args;
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{CompressionLevel, Header, Record, Writer};
use serde::Deserialize;

#[derive(Args, Debug, Clone)]
pub struct FqfilterArgs {
    /// JSON spec describing input FASTQ groups, definitions, cutoffs, and output paths
    #[arg(long)]
    pub spec: PathBuf,
}

#[derive(Args, Debug, Clone)]
pub struct FqfilterStreamArgs {
    /// JSON spec describing input FASTQ groups, definitions, cutoffs, and sharded BAM outputs
    #[arg(long)]
    pub spec: PathBuf,
}

#[derive(Debug, Deserialize)]
struct FqfilterStreamSpec {
    groups: Vec<ReadGroupSpec>,
    base_definitions: Vec<BaseDefinitionSpec>,
    patterns: Vec<Option<PatternSpec>>,
    bc_filter: [usize; 2],
    umi_filter: [usize; 2],
    out_bams: Vec<PathBuf>,
    out_bc_stats: PathBuf,
    out_q30_stats: PathBuf,
    #[serde(default)]
    read_limit: usize,
    #[serde(default = "default_threads")]
    threads: usize,
    #[serde(default)]
    command_line: String,
}

#[derive(Debug, Deserialize)]
struct FqfilterSpec {
    groups: Vec<ReadGroupSpec>,
    base_definitions: Vec<BaseDefinitionSpec>,
    patterns: Vec<Option<PatternSpec>>,
    bc_filter: [usize; 2],
    umi_filter: [usize; 2],
    out_bam: PathBuf,
    out_bc_stats: PathBuf,
    out_q30_stats: PathBuf,
    #[serde(default)]
    read_limit: usize,
    #[serde(default = "default_threads")]
    threads: usize,
    #[serde(default)]
    command_line: String,
}

fn default_threads() -> usize {
    1
}

#[derive(Debug, Deserialize)]
struct ReadGroupSpec {
    files: Vec<PathBuf>,
    fixed_bc: Option<String>,
}

#[derive(Debug, Deserialize, Default)]
struct BaseDefinitionSpec {
    #[serde(rename = "BC", default)]
    bc: Vec<[usize; 2]>,
    #[serde(rename = "UMI", default)]
    umi: Vec<[usize; 2]>,
    #[serde(rename = "cDNA", default)]
    cdna: Vec<[usize; 2]>,
}

#[derive(Debug, Deserialize)]
struct PatternSpec {
    seq: String,
    max_mm: usize,
}

struct FastqRecord {
    header: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

fn open_fastq_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let file =
        File::open(path).with_context(|| format!("Failed to open FASTQ {}", path.display()))?;
    if path.extension().and_then(|s| s.to_str()) == Some("gz") {
        Ok(Box::new(BufReader::with_capacity(
            1024 * 1024,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1024 * 1024, file)))
    }
}

fn read_fastq_record(
    reader: &mut dyn BufRead,
    source: &str,
    record_number: usize,
) -> Result<Option<FastqRecord>> {
    let mut header = Vec::new();
    let n = reader.read_until(b'\n', &mut header)?;
    if n == 0 {
        return Ok(None);
    }

    let mut seq = Vec::new();
    let mut plus = Vec::new();
    let mut qual = Vec::new();
    let n_seq = reader.read_until(b'\n', &mut seq)?;
    let n_plus = reader.read_until(b'\n', &mut plus)?;
    let n_qual = reader.read_until(b'\n', &mut qual)?;
    if n_seq == 0 || n_plus == 0 || n_qual == 0 {
        bail!("Incomplete FASTQ record {record_number} in {source}");
    }

    trim_line_end(&mut header);
    trim_line_end(&mut seq);
    trim_line_end(&mut plus);
    trim_line_end(&mut qual);

    if !header.starts_with(b"@") {
        bail!("Invalid FASTQ header at record {record_number} in {source}");
    }
    if !plus.starts_with(b"+") {
        bail!("Invalid FASTQ separator at record {record_number} in {source}");
    }
    if seq.is_empty() {
        bail!("Empty FASTQ sequence at record {record_number} in {source}");
    }
    if seq.len() != qual.len() {
        let name = String::from_utf8_lossy(&header);
        bail!(
            "SEQ/QUAL length mismatch for {name} in {source}: {} vs {}",
            seq.len(),
            qual.len()
        );
    }

    Ok(Some(FastqRecord { header, seq, qual }))
}

fn trim_line_end(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

fn canonical_fastq_read_id(header: &[u8]) -> &[u8] {
    let first_token = header
        .split(|&b| b == b' ' || b == b'\t')
        .next()
        .unwrap_or(header);
    let stripped_at = first_token.strip_prefix(b"@").unwrap_or(first_token);
    if let Some(s) = stripped_at.strip_suffix(b"/1") {
        s
    } else if let Some(s) = stripped_at.strip_suffix(b"/2") {
        s
    } else {
        stripped_at
    }
}

fn hamming_within(s1: &[u8], s2: &[u8], limit: usize) -> bool {
    if s1.len() != s2.len() {
        return s1.len() <= limit;
    }
    let mut dist = 0usize;
    for (&a, &b) in s1.iter().zip(s2.iter()) {
        if a != b {
            dist += 1;
            if dist > limit {
                return false;
            }
        }
    }
    true
}

fn slice_clamped(bytes: &[u8], start: usize, end: usize) -> &[u8] {
    let s = start.min(bytes.len());
    let e = end.min(bytes.len());
    if s >= e {
        &[]
    } else {
        &bytes[s..e]
    }
}

struct ExtractedRead {
    bc_seq: Vec<u8>,
    bc_qual: Vec<u8>,
    umi_seq: Vec<u8>,
    umi_qual: Vec<u8>,
    cdna_seq: Vec<u8>,
    cdna_qual: Vec<u8>,
}

struct BarcodeTags<'a> {
    bc: &'a str,
    umi: &'a str,
    bc_q: &'a str,
    umi_q: &'a str,
}

fn extract_seq(
    seq: &[u8],
    qual: &[u8],
    def: &BaseDefinitionSpec,
    ss3_no_pattern: bool,
) -> ExtractedRead {
    let mut bc_seq = Vec::new();
    let mut bc_qual = Vec::new();
    for &[start, end] in &def.bc {
        bc_seq.extend_from_slice(slice_clamped(seq, start, end));
        bc_qual.extend_from_slice(slice_clamped(qual, start, end));
    }

    let mut umi_seq = Vec::new();
    let mut umi_qual = Vec::new();
    if !ss3_no_pattern {
        for &[start, end] in &def.umi {
            umi_seq.extend_from_slice(slice_clamped(seq, start, end));
            umi_qual.extend_from_slice(slice_clamped(qual, start, end));
        }
    }

    let (cdna_seq, cdna_qual) = if let Some(&[orig_start, end]) = def.cdna.first() {
        let start = if ss3_no_pattern { 0 } else { orig_start };
        (
            slice_clamped(seq, start, end).to_vec(),
            slice_clamped(qual, start, end).to_vec(),
        )
    } else {
        (Vec::new(), Vec::new())
    };

    ExtractedRead {
        bc_seq,
        bc_qual,
        umi_seq,
        umi_qual,
        cdna_seq,
        cdna_qual,
    }
}

fn add_q30(q30_stats: &mut BTreeMap<String, (u64, u64)>, label: &str, qual: &[u8]) {
    if qual.is_empty() || qual == b"*" {
        return;
    }
    let q30_count = qual.iter().filter(|&&b| b >= 63).count() as u64;
    let entry = q30_stats.entry(label.to_string()).or_insert((0, 0));
    entry.0 += qual.len() as u64;
    entry.1 += q30_count;
}

fn check_qual(qual: &[u8], max_lowq: usize, phred_cutoff: usize) -> bool {
    let limit = (phred_cutoff + 33) as u8;
    let lowq_count = qual.iter().filter(|&&b| b < limit).count();
    lowq_count < max_lowq
}

fn rollup_q30_totals(q30_stats: &mut BTreeMap<String, (u64, u64)>) {
    for category in ["BC", "UMI", "cDNA"] {
        let suffix = format!("_{category}");
        let mut total_bases = 0u64;
        let mut q30_bases = 0u64;
        let mut found = false;
        for (metric, &(m_total, m_q30)) in q30_stats.iter() {
            if metric.starts_with('R') && metric.ends_with(&suffix) {
                total_bases += m_total;
                q30_bases += m_q30;
                found = true;
            }
        }
        if found {
            q30_stats.insert(category.to_string(), (total_bases, q30_bases));
        }
    }
}

fn write_bam_record(
    writer: &mut Writer,
    qname: &[u8],
    flag: u16,
    seq: &[u8],
    qual: &[u8],
    tags: &BarcodeTags<'_>,
) -> Result<()> {
    let mut rec = Record::new();
    let phred_qual: Vec<u8> = qual.iter().map(|&b| b.saturating_sub(33)).collect();
    rec.set(qname, None, seq, &phred_qual);
    rec.set_flags(flag);
    rec.push_aux(b"CR", Aux::String(tags.bc))?;
    rec.push_aux(b"UR", Aux::String(tags.umi))?;
    rec.push_aux(b"CY", Aux::String(tags.bc_q))?;
    rec.push_aux(b"UY", Aux::String(tags.umi_q))?;
    writer.write(&rec)?;
    Ok(())
}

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

    let mut writer = Writer::from_path(&spec.out_bam, &header, rust_htslib::bam::Format::Bam)
        .with_context(|| format!("Failed to open output BAM {}", spec.out_bam.display()))?;
    let _ = writer.set_threads(spec.threads.max(1));
    let _ = writer.set_compression_level(CompressionLevel::Level(1));

    let mut bc_stats: HashMap<Vec<u8>, u64> = HashMap::new();
    let mut q30_stats: BTreeMap<String, (u64, u64)> = BTreeMap::new();
    let mut total: usize = 0;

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
            let mut records: Vec<Option<FastqRecord>> = Vec::with_capacity(readers.len());
            for (reader, label) in readers.iter_mut().zip(labels.iter()) {
                records.push(read_fastq_record(reader.as_mut(), label, record_number)?);
            }

            let any_some = records.iter().any(Option::is_some);
            let all_some = records.iter().all(Option::is_some);
            if !any_some {
                break;
            }
            if !all_some {
                let ended: Vec<&str> = records
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.is_none())
                    .map(|(i, _)| labels[i].as_str())
                    .collect();
                let remaining: Vec<&str> = records
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.is_some())
                    .map(|(i, _)| labels[i].as_str())
                    .collect();
                bail!(
                    "FASTQ mate count mismatch at record {record_number}; ended: {}; still has data: {}",
                    ended.join(", "),
                    remaining.join(", ")
                );
            }

            let records: Vec<FastqRecord> = records.into_iter().map(Option::unwrap).collect();
            if records.len() == 2 {
                let id1 = canonical_fastq_read_id(&records[0].header);
                let id2 = canonical_fastq_read_id(&records[1].header);
                if id1 != id2 {
                    bail!(
                        "FASTQ mate ID mismatch at record {record_number}: {}, {}",
                        String::from_utf8_lossy(id1),
                        String::from_utf8_lossy(id2)
                    );
                }
            } else if records.len() > 2 {
                let first_id = canonical_fastq_read_id(&records[0].header);
                if records
                    .iter()
                    .skip(1)
                    .any(|r| canonical_fastq_read_id(&r.header) != first_id)
                {
                    let all_ids: Vec<String> = records
                        .iter()
                        .map(|r| {
                            String::from_utf8_lossy(canonical_fastq_read_id(&r.header)).into_owned()
                        })
                        .collect();
                    bail!(
                        "FASTQ mate ID mismatch at record {record_number}: {}",
                        all_ids.join(", ")
                    );
                }
            }

            total += 1;

            let mut final_bc = Vec::new();
            let mut final_bc_q = Vec::new();
            let mut final_umi = Vec::new();
            let mut final_umi_q = Vec::new();
            let mut final_cdna1 = Vec::new();
            let mut final_cdna1_q = Vec::new();
            let mut final_cdna2 = Vec::new();
            let mut final_cdna2_q = Vec::new();

            let mut go_ahead = true;
            let mut layout_pe = false;

            for (i, rec) in records.iter().enumerate() {
                let read_label = format!("R{}", i + 1);
                add_q30(&mut q30_stats, &read_label, &rec.qual);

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

                add_q30(
                    &mut q30_stats,
                    &format!("{read_label}_BC"),
                    &extracted.bc_qual,
                );
                add_q30(
                    &mut q30_stats,
                    &format!("{read_label}_UMI"),
                    &extracted.umi_qual,
                );
                add_q30(
                    &mut q30_stats,
                    &format!("{read_label}_cDNA"),
                    &extracted.cdna_qual,
                );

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
                    final_bc = fixed.as_bytes().to_vec();
                    final_bc_q = vec![b'I'; final_bc.len()];
                }
            }

            if !check_qual(&final_bc_q, spec.bc_filter[0], spec.bc_filter[1]) {
                continue;
            }
            if !check_qual(&final_umi_q, spec.umi_filter[0], spec.umi_filter[1]) {
                continue;
            }

            *bc_stats.entry(final_bc.clone()).or_insert(0) += 1;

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
                write_bam_record(&mut writer, qname, 4, &final_cdna1, &final_cdna1_q, &tags)?;
            } else {
                write_bam_record(&mut writer, qname, 77, &final_cdna1, &final_cdna1_q, &tags)?;
                write_bam_record(&mut writer, qname, 141, &final_cdna2, &final_cdna2_q, &tags)?;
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

    rollup_q30_totals(&mut q30_stats);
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

struct PreparedBamPair {
    qname: Vec<u8>,
    layout_pe: bool,
    cdna1: Vec<u8>,
    cdna1_q: Vec<u8>,
    cdna2: Vec<u8>,
    cdna2_q: Vec<u8>,
    bc: String,
    umi: String,
    bc_q: String,
    umi_q: String,
}

struct BatchOutput {
    bc_stats: HashMap<Vec<u8>, u64>,
    q30_stats: BTreeMap<String, (u64, u64)>,
    records: Vec<PreparedBamPair>,
}

fn process_batch(
    batch: &[(Vec<FastqRecord>, Option<String>)],
    base_definitions: &[BaseDefinitionSpec],
    patterns: &[Option<PatternSpec>],
    bc_filter: [usize; 2],
    umi_filter: [usize; 2],
) -> Result<BatchOutput> {
    let mut bc_stats: HashMap<Vec<u8>, u64> = HashMap::new();
    let mut q30_stats: BTreeMap<String, (u64, u64)> = BTreeMap::new();
    let mut prepared = Vec::with_capacity(batch.len());

    for (records, fixed_bc) in batch {
        let mut final_bc = Vec::new();
        let mut final_bc_q = Vec::new();
        let mut final_umi = Vec::new();
        let mut final_umi_q = Vec::new();
        let mut final_cdna1 = Vec::new();
        let mut final_cdna1_q = Vec::new();
        let mut final_cdna2 = Vec::new();
        let mut final_cdna2_q = Vec::new();
        let mut go_ahead = true;
        let mut layout_pe = false;

        for (i, rec) in records.iter().enumerate() {
            let read_label = format!("R{}", i + 1);
            add_q30(&mut q30_stats, &read_label, &rec.qual);

            let mut ss3_no_pattern = false;
            if let Some(Some(pat)) = patterns.get(i) {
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

            let def = base_definitions
                .get(i)
                .context("Missing base_definition for read mate")?;
            let extracted = extract_seq(&rec.seq, &rec.qual, def, ss3_no_pattern);

            add_q30(
                &mut q30_stats,
                &format!("{read_label}_BC"),
                &extracted.bc_qual,
            );
            add_q30(
                &mut q30_stats,
                &format!("{read_label}_UMI"),
                &extracted.umi_qual,
            );
            add_q30(
                &mut q30_stats,
                &format!("{read_label}_cDNA"),
                &extracted.cdna_qual,
            );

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
        if let Some(fixed) = fixed_bc {
            if !fixed.is_empty() {
                final_bc = fixed.as_bytes().to_vec();
                final_bc_q = vec![b'I'; final_bc.len()];
            }
        }
        if !check_qual(&final_bc_q, bc_filter[0], bc_filter[1])
            || !check_qual(&final_umi_q, umi_filter[0], umi_filter[1])
        {
            continue;
        }

        *bc_stats.entry(final_bc.clone()).or_insert(0) += 1;

        let raw_rid = records[0]
            .header
            .split(|&b| b == b' ' || b == b'\t')
            .next()
            .unwrap_or(&records[0].header);
        let qname = raw_rid.strip_prefix(b"@").unwrap_or(raw_rid).to_vec();

        prepared.push(PreparedBamPair {
            qname,
            layout_pe,
            cdna1: final_cdna1,
            cdna1_q: final_cdna1_q,
            cdna2: final_cdna2,
            cdna2_q: final_cdna2_q,
            bc: String::from_utf8_lossy(&final_bc).into_owned(),
            umi: String::from_utf8_lossy(&final_umi).into_owned(),
            bc_q: String::from_utf8_lossy(&final_bc_q).into_owned(),
            umi_q: String::from_utf8_lossy(&final_umi_q).into_owned(),
        });
    }

    Ok(BatchOutput {
        bc_stats,
        q30_stats,
        records: prepared,
    })
}

pub fn run_stream(args: FqfilterStreamArgs) -> Result<()> {
    let spec_text = std::fs::read_to_string(&args.spec).with_context(|| {
        format!(
            "Failed to read fqfilter-stream spec {}",
            args.spec.display()
        )
    })?;
    let spec: FqfilterStreamSpec = serde_json::from_str(&spec_text).with_context(|| {
        format!(
            "Failed to parse fqfilter-stream spec {}",
            args.spec.display()
        )
    })?;

    if spec.out_bams.is_empty() {
        bail!("fqfilter-stream requires at least one output BAM in out_bams");
    }

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"HD")
            .push_tag(b"VN", "1.6")
            .push_tag(b"SO", "unsorted"),
    );
    let cl = if spec.command_line.is_empty() {
        "mfs-accel fqfilter-stream"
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

    let threads = spec.threads.max(1);
    let writer_threads = (threads / spec.out_bams.len()).max(1);
    let mut writers: Vec<Writer> = Vec::with_capacity(spec.out_bams.len());
    for bam_path in &spec.out_bams {
        let mut w = Writer::from_path(bam_path, &header, rust_htslib::bam::Format::Bam)
            .with_context(|| format!("Failed to open output BAM {}", bam_path.display()))?;
        let _ = w.set_threads(writer_threads);
        let _ = w.set_compression_level(CompressionLevel::Level(1));
        writers.push(w);
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("Failed to create rayon thread pool")?;

    let mut bc_stats: HashMap<Vec<u8>, u64> = HashMap::new();
    let mut q30_stats: BTreeMap<String, (u64, u64)> = BTreeMap::new();
    let mut total: usize = 0;
    let mut shard_idx: usize = 0;

    const SUB_BATCH_SIZE: usize = 4096;
    let super_batch_cap = SUB_BATCH_SIZE * threads;
    let mut super_batch: Vec<(Vec<FastqRecord>, Option<String>)> =
        Vec::with_capacity(super_batch_cap);

    let flush_super_batch = |batch: &mut Vec<(Vec<FastqRecord>, Option<String>)>,
                             writers: &mut [Writer],
                             bc_stats: &mut HashMap<Vec<u8>, u64>,
                             q30_stats: &mut BTreeMap<String, (u64, u64)>,
                             shard_idx: &mut usize|
     -> Result<()> {
        if batch.is_empty() {
            return Ok(());
        }
        let outputs: Vec<BatchOutput> = pool.install(|| {
            batch
                .par_chunks(SUB_BATCH_SIZE)
                .map(|sub| {
                    process_batch(
                        sub,
                        &spec.base_definitions,
                        &spec.patterns,
                        spec.bc_filter,
                        spec.umi_filter,
                    )
                })
                .collect::<Result<Vec<BatchOutput>>>()
        })?;
        batch.clear();

        for out in outputs {
            for (bc, cnt) in out.bc_stats {
                *bc_stats.entry(bc).or_insert(0) += cnt;
            }
            for (metric, (m_tot, m_q30)) in out.q30_stats {
                let entry = q30_stats.entry(metric).or_insert((0, 0));
                entry.0 += m_tot;
                entry.1 += m_q30;
            }
            let target_writer = &mut writers[*shard_idx % writers.len()];
            *shard_idx += 1;
            for item in out.records {
                let tags = BarcodeTags {
                    bc: &item.bc,
                    umi: &item.umi,
                    bc_q: &item.bc_q,
                    umi_q: &item.umi_q,
                };
                if !item.layout_pe {
                    write_bam_record(
                        target_writer,
                        &item.qname,
                        4,
                        &item.cdna1,
                        &item.cdna1_q,
                        &tags,
                    )?;
                } else {
                    write_bam_record(
                        target_writer,
                        &item.qname,
                        77,
                        &item.cdna1,
                        &item.cdna1_q,
                        &tags,
                    )?;
                    write_bam_record(
                        target_writer,
                        &item.qname,
                        141,
                        &item.cdna2,
                        &item.cdna2_q,
                        &tags,
                    )?;
                }
            }
        }
        Ok(())
    };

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
            let mut records: Vec<Option<FastqRecord>> = Vec::with_capacity(readers.len());
            for (reader, label) in readers.iter_mut().zip(labels.iter()) {
                records.push(read_fastq_record(reader.as_mut(), label, record_number)?);
            }

            let any_some = records.iter().any(Option::is_some);
            let all_some = records.iter().all(Option::is_some);
            if !any_some {
                break;
            }
            if !all_some {
                let ended: Vec<&str> = records
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.is_none())
                    .map(|(i, _)| labels[i].as_str())
                    .collect();
                let remaining: Vec<&str> = records
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.is_some())
                    .map(|(i, _)| labels[i].as_str())
                    .collect();
                bail!(
                    "FASTQ mate count mismatch at record {record_number}; ended: {}; still has data: {}",
                    ended.join(", "),
                    remaining.join(", ")
                );
            }

            let records: Vec<FastqRecord> = records.into_iter().map(Option::unwrap).collect();
            if records.len() == 2 {
                let id1 = canonical_fastq_read_id(&records[0].header);
                let id2 = canonical_fastq_read_id(&records[1].header);
                if id1 != id2 {
                    bail!(
                        "FASTQ mate ID mismatch at record {record_number}: {}, {}",
                        String::from_utf8_lossy(id1),
                        String::from_utf8_lossy(id2)
                    );
                }
            } else if records.len() > 2 {
                let first_id = canonical_fastq_read_id(&records[0].header);
                if records
                    .iter()
                    .skip(1)
                    .any(|r| canonical_fastq_read_id(&r.header) != first_id)
                {
                    let all_ids: Vec<String> = records
                        .iter()
                        .map(|r| {
                            String::from_utf8_lossy(canonical_fastq_read_id(&r.header)).into_owned()
                        })
                        .collect();
                    bail!(
                        "FASTQ mate ID mismatch at record {record_number}: {}",
                        all_ids.join(", ")
                    );
                }
            }

            total += 1;
            super_batch.push((records, group.fixed_bc.clone()));
            if super_batch.len() >= super_batch_cap {
                flush_super_batch(
                    &mut super_batch,
                    &mut writers,
                    &mut bc_stats,
                    &mut q30_stats,
                    &mut shard_idx,
                )?;
            }
        }
    }

    flush_super_batch(
        &mut super_batch,
        &mut writers,
        &mut bc_stats,
        &mut q30_stats,
        &mut shard_idx,
    )?;
    drop(writers);

    {
        let mut f = BufWriter::new(File::create(&spec.out_bc_stats)?);
        for (bc, count) in &bc_stats {
            writeln!(f, "{}\t{}", String::from_utf8_lossy(bc), count)?;
        }
        f.flush()?;
    }

    rollup_q30_totals(&mut q30_stats);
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

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::{Read as BamRead, Reader};
    use std::fs;

    fn temp_dir(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "mfs_accel_fqfilter_{}_{}",
            name,
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_fqfilter_pe_with_ss3_pattern_and_fixed_bc() {
        let dir = temp_dir("pe");
        let r1 = dir.join("r1.fq");
        let r2 = dir.join("r2.fq");
        let out_bam = dir.join("out.bam");
        let out_bc = dir.join("bc.txt");
        let out_q30 = dir.join("q30.txt");
        let spec_path = dir.join("spec.json");

        // R1: 11bp pattern + 4bp UMI + 5bp cDNA = 20bp
        // R2: 5bp cDNA + 4bp BC = 9bp
        fs::write(
            &r1,
            "@read1/1\nATTGCGCAATGACGTCCCCC\n+\nIIIIIIIIIIIIIIIIIIII\n\
             @read2/1\nTTTTTTTTTTTGGGGAAAAA\n+\nIIIIIIIIIIIIIIIIIIII\n",
        )
        .unwrap();
        fs::write(
            &r2,
            "@read1/2\nTTTTTAAAA\n+\nIIIIIIIII\n\
             @read2/2\nGGGGGCCCC\n+\nIIIIIIIII\n",
        )
        .unwrap();

        let spec = serde_json::json!({
            "groups": [{"files": [r1, r2], "fixed_bc": null}],
            "base_definitions": [
                {"UMI": [[11, 15]], "cDNA": [[15, 20]]},
                {"cDNA": [[0, 5]], "BC": [[5, 9]]}
            ],
            "patterns": [{"seq": "ATTGCGCAATG", "max_mm": 1}, null],
            "bc_filter": [4, 5],
            "umi_filter": [3, 5],
            "out_bam": out_bam,
            "out_bc_stats": out_bc,
            "out_q30_stats": out_q30
        });
        fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

        run(FqfilterArgs { spec: spec_path }).unwrap();

        let mut reader = Reader::from_path(&out_bam).unwrap();
        let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
        assert_eq!(recs.len(), 4);
        // read1 matched pattern -> UMI=ACGT, cDNA1=CCCCC
        assert_eq!(recs[0].seq().as_bytes(), b"CCCCC");
        assert!(matches!(recs[0].aux(b"UR"), Ok(Aux::String("ACGT"))));
        assert!(matches!(recs[0].aux(b"CR"), Ok(Aux::String("AAAA"))));
        // read2 did not match ss3 pattern -> full R1 as cDNA, UMI empty
        assert_eq!(recs[2].seq().as_bytes(), b"TTTTTTTTTTTGGGGAAAAA");
        assert!(matches!(recs[2].aux(b"UR"), Ok(Aux::String(""))));

        let bc_text = fs::read_to_string(&out_bc).unwrap();
        assert!(bc_text.contains("AAAA\t1"));
        assert!(bc_text.contains("CCCC\t1"));

        let q30_text = fs::read_to_string(&out_q30).unwrap();
        assert!(q30_text.contains("BC\t8\t8"));
        assert!(q30_text.contains("UMI\t4\t4"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_fqfilter_rejects_mismatched_mate_ids() {
        let dir = temp_dir("mismatch");
        let r1 = dir.join("r1.fq");
        let r2 = dir.join("r2.fq");
        let spec_path = dir.join("spec.json");

        fs::write(&r1, "@read1/1\nACGT\n+\nIIII\n").unwrap();
        fs::write(&r2, "@other/2\nACGT\n+\nIIII\n").unwrap();

        let spec = serde_json::json!({
            "groups": [{"files": [r1, r2], "fixed_bc": "AAAA"}],
            "base_definitions": [{"cDNA": [[0, 4]]}, {"cDNA": [[0, 4]]}],
            "patterns": [null, null],
            "bc_filter": [1, 5],
            "umi_filter": [1, 5],
            "out_bam": dir.join("out.bam"),
            "out_bc_stats": dir.join("bc.txt"),
            "out_q30_stats": dir.join("q30.txt")
        });
        fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

        let err = run(FqfilterArgs { spec: spec_path }).unwrap_err();
        assert!(err.to_string().contains("FASTQ mate ID mismatch"));

        let _ = fs::remove_dir_all(&dir);
    }
}
