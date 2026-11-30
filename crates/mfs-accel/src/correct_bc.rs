use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::Args;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{CompressionLevel, Header, Read as BamRead, Reader, Record, Writer};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

#[derive(Args, Debug, Clone)]
pub struct CorrectBcArgs {
    /// Input raw tagged BAM file
    #[arg(long)]
    pub input: PathBuf,

    /// Output UMI BAM file
    #[arg(long)]
    pub out_umi: PathBuf,

    /// Output internal BAM file
    #[arg(long)]
    pub out_internal: PathBuf,

    /// Barcode binning map file (or /dev/null)
    #[arg(long)]
    pub binmap: PathBuf,

    /// Expected ID barcode map TSV
    #[arg(long)]
    pub idmap: Option<PathBuf>,

    /// Drop reads without a matched well_id instead of writing them to UMI BAM
    #[arg(long, default_value_t = false)]
    pub drop_unassigned: bool,

    /// Optional JSON path to record dropped Unused BC pair counts
    #[arg(long)]
    pub unused_stats_out: Option<PathBuf>,

    /// BAM reader/writer thread count
    #[arg(long, default_value_t = 1)]
    pub threads: usize,
}

#[derive(Debug, Serialize)]
struct UnusedStats {
    unused_bc_reads: u64,
}

fn load_bc_map(path: &Path) -> FxHashMap<String, String> {
    let mut bc_map = FxHashMap::default();
    let file = match File::open(path) {
        Ok(f) => f,
        Err(_) => return bc_map,
    };
    let reader = BufReader::new(file);
    for line in reader.lines().map_while(Result::ok) {
        if line.contains("falseBC") {
            continue;
        }
        let replaced = line.replace(',', "\t");
        let mut parts = replaced.split('\t');
        let raw = parts.next().unwrap_or("").trim().to_uppercase();
        let _ham = parts.next();
        let fixed = parts.next().unwrap_or("").trim().to_uppercase();
        if !raw.is_empty() && !fixed.is_empty() {
            bc_map.insert(raw, fixed);
        }
    }
    bc_map
}

fn load_id_map(path: &Path) -> Result<(FxHashMap<String, String>, FxHashSet<String>)> {
    let file = File::open(path)
        .with_context(|| format!("Failed to open ID map file {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut id_map = FxHashMap::default();
    let mut internal_bcs = FxHashSet::default();

    for line_res in reader.lines() {
        let line = line_res?;
        if line.starts_with("wellID") {
            continue;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() < 3 {
            continue;
        }
        let well_id = parts[0].to_string();
        for umi_bc in parts[1].split(',') {
            let bc = umi_bc.trim().to_uppercase();
            if !bc.is_empty() {
                id_map.insert(bc, well_id.clone());
            }
        }
        for int_bc in parts[2].split(',') {
            let bc = int_bc.trim().to_uppercase();
            if !bc.is_empty() {
                id_map.insert(bc.clone(), well_id.clone());
                internal_bcs.insert(bc);
            }
        }
    }

    if id_map.is_empty() {
        bail!(
            "ID map file loaded but contained no mappings: {}",
            path.display()
        );
    }
    Ok((id_map, internal_bcs))
}

fn is_pair_representative(record: &Record) -> bool {
    if record.is_secondary() || record.is_supplementary() {
        return false;
    }
    if !record.is_paired() {
        return true;
    }
    record.is_first_in_template()
}

fn aux_str<'a>(record: &'a Record, tag: &[u8; 2]) -> Option<&'a str> {
    match record.aux(tag) {
        Ok(Aux::String(val)) => Some(val),
        _ => None,
    }
}

#[cfg(test)]
fn aux_string(record: &Record, tag: &[u8; 2]) -> Option<String> {
    aux_str(record, tag).map(str::to_string)
}

fn set_string_tag(record: &mut Record, tag: &[u8; 2], value: &str) -> Result<()> {
    let _ = record.remove_aux(tag);
    record
        .push_aux(tag, Aux::String(value))
        .with_context(|| format!("Failed to set tag {:?}", std::str::from_utf8(tag)))?;
    Ok(())
}

enum OwnedAux {
    String(String),
    I32(i32),
    U32(u32),
    F32(f32),
    Char(u8),
}

#[derive(Default)]
struct AdjustScratch {
    qname: Vec<u8>,
    new_seq: Vec<u8>,
    new_qual: Vec<u8>,
    saved_aux: Vec<([u8; 2], OwnedAux)>,
}

/// Update sequence and qualities on an unmapped BAM record while preserving
/// all existing auxiliary tags (since `Record::set` clears aux data).
fn update_seq_qual_preserving_aux(
    record: &mut Record,
    scratch: &mut AdjustScratch,
    new_seq: &[u8],
    new_qual: &[u8],
) -> Result<()> {
    scratch.qname.clear();
    scratch.qname.extend_from_slice(record.qname());
    let flags = record.flags();
    let tid = record.tid();
    let pos = record.pos();
    let mapq = record.mapq();
    let mtid = record.mtid();
    let mpos = record.mpos();
    let insert_size = record.insert_size();
    let cigar_owned = if record.cigar_len() > 0 {
        Some(record.cigar().take())
    } else {
        None
    };

    scratch.saved_aux.clear();
    for (tag_bytes, aux) in record.aux_iter().flatten() {
        if tag_bytes.len() == 2 {
            let tag = [tag_bytes[0], tag_bytes[1]];
            let owned = match aux {
                Aux::String(s) => Some(OwnedAux::String(s.to_string())),
                Aux::I8(v) => Some(OwnedAux::I32(i32::from(v))),
                Aux::U8(v) => Some(OwnedAux::U32(u32::from(v))),
                Aux::I16(v) => Some(OwnedAux::I32(i32::from(v))),
                Aux::U16(v) => Some(OwnedAux::U32(u32::from(v))),
                Aux::I32(v) => Some(OwnedAux::I32(v)),
                Aux::U32(v) => Some(OwnedAux::U32(v)),
                Aux::Float(v) => Some(OwnedAux::F32(v)),
                Aux::Char(v) => Some(OwnedAux::Char(v)),
                _ => None,
            };
            if let Some(val) = owned {
                scratch.saved_aux.push((tag, val));
            }
        }
    }

    record.set(&scratch.qname, cigar_owned.as_ref(), new_seq, new_qual);
    record.set_flags(flags);
    record.set_tid(tid);
    record.set_pos(pos);
    record.set_mapq(mapq);
    record.set_mtid(mtid);
    record.set_mpos(mpos);
    record.set_insert_size(insert_size);

    for (tag, val) in scratch.saved_aux.drain(..) {
        let _ = record.remove_aux(&tag);
        match val {
            OwnedAux::String(s) => record.push_aux(&tag, Aux::String(&s))?,
            OwnedAux::I32(v) => record.push_aux(&tag, Aux::I32(v))?,
            OwnedAux::U32(v) => record.push_aux(&tag, Aux::U32(v))?,
            OwnedAux::F32(v) => record.push_aux(&tag, Aux::Float(v))?,
            OwnedAux::Char(v) => record.push_aux(&tag, Aux::Char(v))?,
        }
    }
    Ok(())
}

fn adjust_read_sequence(
    record: &mut Record,
    is_internal: bool,
    scratch: &mut AdjustScratch,
) -> Result<()> {
    let flag = record.flags();
    if flag == 77 {
        let seq = record.seq().as_bytes();
        if seq.is_empty() {
            return Ok(());
        }
        let qual = record.qual().to_vec();
        if !is_internal {
            if seq.len() > 3 {
                scratch.new_seq.clear();
                scratch.new_seq.extend_from_slice(&seq[3..]);
                scratch.new_qual.clear();
                if qual.len() == seq.len() {
                    scratch.new_qual.extend_from_slice(&qual[3..]);
                } else {
                    scratch.new_qual.resize(scratch.new_seq.len(), 255u8);
                    scratch.new_qual.fill(255u8);
                }
                let seq_owned = std::mem::take(&mut scratch.new_seq);
                let qual_owned = std::mem::take(&mut scratch.new_qual);
                let res = update_seq_qual_preserving_aux(record, scratch, &seq_owned, &qual_owned);
                scratch.new_seq = seq_owned;
                scratch.new_qual = qual_owned;
                res?;
            }
            return Ok(());
        }

        let umi_seq = aux_str(record, b"UR").map(str::to_string);
        let umi_qual = aux_str(record, b"UY").map(str::to_string);
        if let Some(umi) = umi_seq.filter(|u| !u.is_empty()) {
            scratch.new_seq.clear();
            scratch.new_seq.reserve(umi.len() + seq.len());
            scratch.new_seq.extend_from_slice(umi.as_bytes());
            scratch.new_seq.extend_from_slice(&seq);

            scratch.new_qual.clear();
            match umi_qual {
                Some(uq) if uq.len() == umi.len() && !qual.is_empty() => {
                    scratch.new_qual.reserve(scratch.new_seq.len());
                    scratch
                        .new_qual
                        .extend(uq.bytes().map(|b| b.saturating_sub(33)));
                    scratch.new_qual.extend_from_slice(&qual);
                }
                _ => {
                    scratch.new_qual.resize(scratch.new_seq.len(), 255u8);
                    scratch.new_qual.fill(255u8);
                }
            }
            let seq_owned = std::mem::take(&mut scratch.new_seq);
            let qual_owned = std::mem::take(&mut scratch.new_qual);
            let res = update_seq_qual_preserving_aux(record, scratch, &seq_owned, &qual_owned);
            scratch.new_seq = seq_owned;
            scratch.new_qual = qual_owned;
            res?;
            let _ = record.remove_aux(b"UR");
            let _ = record.remove_aux(b"UY");
        }
    } else if flag == 141 && is_internal {
        let _ = record.remove_aux(b"UR");
        let _ = record.remove_aux(b"UY");
    }
    Ok(())
}

pub fn run(args: CorrectBcArgs) -> Result<()> {
    let bc_map = load_bc_map(&args.binmap);
    let (id_map, internal_bcs) = match args.idmap {
        Some(ref path) if !path.as_os_str().is_empty() => load_id_map(path)?,
        _ => (FxHashMap::default(), FxHashSet::default()),
    };

    let mut reader = Reader::from_path(&args.input)
        .with_context(|| format!("Failed to open input BAM {}", args.input.display()))?;
    let io_threads = args.threads.max(1);
    let _ = reader.set_threads(io_threads);

    let header = Header::from_template(reader.header());
    let mut out_umi = Writer::from_path(&args.out_umi, &header, rust_htslib::bam::Format::Bam)
        .with_context(|| format!("Failed to open UMI BAM {}", args.out_umi.display()))?;
    let mut out_int = Writer::from_path(&args.out_internal, &header, rust_htslib::bam::Format::Bam)
        .with_context(|| {
            format!(
                "Failed to open internal BAM {}",
                args.out_internal.display()
            )
        })?;
    let _ = out_umi.set_threads(io_threads);
    let _ = out_int.set_threads(io_threads);
    let _ = out_umi.set_compression_level(CompressionLevel::Level(1));
    let _ = out_int.set_compression_level(CompressionLevel::Level(1));

    let mut unused_bc_reads: u64 = 0;
    let mut record = Record::new();
    let mut raw_bc_buf = String::with_capacity(64);
    let mut scratch = AdjustScratch::default();

    while let Some(res) = reader.read(&mut record) {
        res.context("Error reading BAM record")?;

        let cr_was_lowercase;
        raw_bc_buf.clear();
        match aux_str(&record, b"CR") {
            Some(s) if !s.is_empty() => {
                cr_was_lowercase = s.bytes().any(|b| b.is_ascii_lowercase());
                raw_bc_buf.push_str(s);
                if cr_was_lowercase {
                    raw_bc_buf.make_ascii_uppercase();
                }
            }
            _ => {
                if args.drop_unassigned {
                    if is_pair_representative(&record) {
                        unused_bc_reads += 1;
                    }
                    continue;
                }
                out_umi.write(&record)?;
                continue;
            }
        }

        let corrected_bc: &str = bc_map
            .get(&raw_bc_buf)
            .map(String::as_str)
            .unwrap_or(&raw_bc_buf);
        let is_internal = internal_bcs.contains(corrected_bc);
        let well_id: Option<&str> = if id_map.is_empty() {
            None
        } else {
            id_map.get(corrected_bc).map(String::as_str)
        };

        if args.drop_unassigned && well_id.is_none() {
            if is_pair_representative(&record) {
                unused_bc_reads += 1;
            }
            continue;
        }

        let corrected_owned = if well_id.is_some() {
            Some(corrected_bc.to_string())
        } else {
            None
        };
        let well_owned = well_id.map(str::to_string);

        adjust_read_sequence(&mut record, is_internal, &mut scratch)?;
        if cr_was_lowercase {
            set_string_tag(&mut record, b"CR", &raw_bc_buf)?;
        }
        if let (Some(ref wid), Some(ref cbc)) = (well_owned, corrected_owned) {
            set_string_tag(&mut record, b"CC", cbc)?;
            set_string_tag(&mut record, b"CB", wid)?;
        } else {
            let _ = record.remove_aux(b"CC");
            let _ = record.remove_aux(b"CB");
        }

        if is_internal {
            out_int.write(&record)?;
        } else {
            out_umi.write(&record)?;
        }
    }

    drop(out_umi);
    drop(out_int);

    if let Some(ref stats_path) = args.unused_stats_out {
        if let Some(parent) = stats_path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        let tmp_path = stats_path.with_extension(format!("{}.tmp.json", std::process::id()));
        {
            let file = File::create(&tmp_path)?;
            let mut bw = BufWriter::new(file);
            serde_json::to_writer(&mut bw, &UnusedStats { unused_bc_reads })?;
            bw.flush()?;
        }
        fs::rename(&tmp_path, stats_path)?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "mfs_accel_correct_bc_{}_{}",
            name,
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_correct_bc_umi_internal_and_drop_unassigned() {
        let dir = temp_dir("e2e");
        let in_bam = dir.join("raw.bam");
        let out_umi = dir.join("umi.bam");
        let out_int = dir.join("int.bam");
        let binmap = dir.join("binning.txt");
        let idmap = dir.join("idmap.tsv");
        let stats_out = dir.join("unused.json");

        fs::write(&binmap, "falseBC,hamming,trueBC,n\naaaa,1,CCCC,5\n").unwrap();
        fs::write(
            &idmap,
            "wellID\tumi_barcodes\tinternal_barcodes\nA1\tCCCC\tTTTT\n",
        )
        .unwrap();

        let header = Header::new();
        {
            let mut writer =
                Writer::from_path(&in_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

            // 1. UMI R1 (flag 77): aaaa -> CCCC, trims first 3bp
            let mut r1 = Record::new();
            r1.set(b"q1", None, b"AAACCCCC", &[30, 31, 32, 33, 34, 35, 36, 37]);
            r1.set_flags(77);
            r1.push_aux(b"CR", Aux::String("aaaa")).unwrap();
            r1.push_aux(b"UR", Aux::String("UMI")).unwrap();
            r1.push_aux(b"UY", Aux::String("III")).unwrap();
            writer.write(&r1).unwrap();

            // 2. Internal R1 (flag 77): TTTT, prepends UR + UY and clears UR/UY
            let mut r2 = Record::new();
            r2.set(b"q2", None, b"GGGG", &[20, 21, 22, 23]);
            r2.set_flags(77);
            r2.push_aux(b"CR", Aux::String("tttt")).unwrap();
            r2.push_aux(b"UR", Aux::String("ACG")).unwrap();
            r2.push_aux(b"UY", Aux::String("ABC")).unwrap();
            writer.write(&r2).unwrap();

            // 3. Unassigned PE pair (flag 77 + 141): should be dropped and counted once
            for flag in [77u16, 141u16] {
                let mut ru = Record::new();
                ru.set(b"q3", None, b"ACGT", &[30; 4]);
                ru.set_flags(flag);
                ru.push_aux(b"CR", Aux::String("XXXX")).unwrap();
                writer.write(&ru).unwrap();
            }
        }

        run(CorrectBcArgs {
            input: in_bam,
            out_umi: out_umi.clone(),
            out_internal: out_int.clone(),
            binmap,
            idmap: Some(idmap),
            drop_unassigned: true,
            unused_stats_out: Some(stats_out.clone()),
            threads: 1,
        })
        .unwrap();

        let stats: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&stats_out).unwrap()).unwrap();
        assert_eq!(stats["unused_bc_reads"], 1);

        let mut umi_reader = Reader::from_path(&out_umi).unwrap();
        let umi_recs: Vec<Record> = umi_reader.records().map(|r| r.unwrap()).collect();
        assert_eq!(umi_recs.len(), 1);
        assert_eq!(umi_recs[0].seq().as_bytes(), b"CCCCC");
        assert_eq!(umi_recs[0].qual(), &[33, 34, 35, 36, 37]);
        assert_eq!(aux_string(&umi_recs[0], b"CB").as_deref(), Some("A1"));
        assert_eq!(aux_string(&umi_recs[0], b"CC").as_deref(), Some("CCCC"));

        let mut int_reader = Reader::from_path(&out_int).unwrap();
        let int_recs: Vec<Record> = int_reader.records().map(|r| r.unwrap()).collect();
        assert_eq!(int_recs.len(), 1);
        assert_eq!(int_recs[0].seq().as_bytes(), b"ACGGGGG");
        assert_eq!(int_recs[0].qual(), &[32, 33, 34, 20, 21, 22, 23]);
        assert!(aux_string(&int_recs[0], b"UR").is_none());
        assert_eq!(aux_string(&int_recs[0], b"CB").as_deref(), Some("A1"));

        let _ = fs::remove_dir_all(&dir);
    }
}
