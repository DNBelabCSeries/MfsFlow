use anyhow::{bail, Context, Result};
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File, OpenOptions};
use std::io::{BufReader, BufWriter, Read};
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

use crate::interval::{Interval, IntervalSet};

use super::{AnnotatedIntervalEntry, GeneIsoformMap, IndexKind};

const INDEX_FORMAT_VERSION: u32 = 1;
const BAM_COORDINATE_SYSTEM: &str = "bam-0based-inclusive";

#[derive(Serialize)]
struct IndexDocument<'a> {
    format_version: u32,
    coordinate_system: &'static str,
    entries: &'a BTreeMap<String, BTreeMap<String, String>>,
}

fn temporary_json_path(path: &Path) -> std::path::PathBuf {
    let name = path
        .file_name()
        .and_then(|value| value.to_str())
        .unwrap_or("index.json.gz");
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|value| value.as_nanos())
        .unwrap_or_default();
    path.with_file_name(format!(".{}.tmp-{}-{}", name, std::process::id(), nonce))
}

/// Parse portion string like "[11869,12009] | [12058,12178]" into IntervalSet.
pub fn parse_portion_interval_string(s: &str) -> IntervalSet {
    let mut ivs = Vec::new();
    for part in s.split('|') {
        let part = part.trim();
        let stripped = if part.starts_with('[') && part.ends_with(']') {
            &part[1..part.len() - 1]
        } else {
            continue;
        };
        let mut nums = stripped.split(',');
        if let (Some(s_str), Some(e_str)) = (nums.next(), nums.next()) {
            if let (Ok(start), Ok(end)) = (s_str.trim().parse::<i64>(), e_str.trim().parse::<i64>())
            {
                if start <= end {
                    ivs.push(Interval::new(start, end));
                }
            }
        }
    }
    IntervalSet::from_intervals(ivs)
}

/// Format IntervalSet to portion string representation: "[11869,12009] | [12058,12178]"
pub fn format_interval_set_to_string(iv_set: &IntervalSet) -> String {
    let parts: Vec<String> = iv_set
        .intervals
        .iter()
        .map(|iv| format!("[{},{}]", iv.start, iv.end))
        .collect();
    parts.join(" | ")
}

/// Load an isoform JSON using exon-style legacy coordinate conversion.
///
/// New files written by `dump_isoform_json` carry an explicit BAM coordinate
/// metadata envelope. Legacy files from the Python stitcher are raw GTF-style
/// maps, so this compatibility wrapper treats them as exon intervals.
pub fn load_isoform_json<P: AsRef<Path>>(path: P) -> Result<GeneIsoformMap> {
    load_isoform_json_with_kind(path, IndexKind::Exon)
}

/// Load an isoform or refskip JSON (plain or .gz).
///
/// Legacy Python exon intervals are converted from 1-based inclusive GTF
/// coordinates. Legacy refskip intervals were written from exon-end to the
/// next-exon-start; they are converted to the corresponding BAM N interval.
pub fn load_isoform_json_with_kind<P: AsRef<Path>>(
    path: P,
    kind: IndexKind,
) -> Result<GeneIsoformMap> {
    let path_ref = path.as_ref();
    let file = File::open(path_ref).with_context(|| format!("Failed to open {:?}", path_ref))?;
    let mut reader: Box<dyn Read> = if path_ref.to_string_lossy().ends_with(".gz") {
        Box::new(GzDecoder::new(file))
    } else {
        Box::new(BufReader::new(file))
    };

    let document: serde_json::Value = serde_json::from_reader(&mut reader)
        .with_context(|| format!("Failed to parse JSON from {:?}", path_ref))?;

    let (raw, is_legacy) = if document.get("format_version").is_some() {
        let version = document
            .get("format_version")
            .and_then(serde_json::Value::as_u64)
            .unwrap_or_default();
        let coordinate_system = document
            .get("coordinate_system")
            .and_then(serde_json::Value::as_str)
            .unwrap_or_default();
        if version != INDEX_FORMAT_VERSION as u64 || coordinate_system != BAM_COORDINATE_SYSTEM {
            bail!(
                "Unsupported isoform index format in {:?}: version={}, coordinates={:?}",
                path_ref,
                version,
                coordinate_system
            );
        }
        let entries = document
            .get("entries")
            .cloned()
            .context("Isoform index metadata is missing entries")?;
        let raw: HashMap<String, HashMap<String, String>> = serde_json::from_value(entries)
            .with_context(|| format!("Invalid entries in isoform index {:?}", path_ref))?;
        (raw, false)
    } else {
        let raw: HashMap<String, HashMap<String, String>> = serde_json::from_value(document)
            .with_context(|| format!("Invalid legacy isoform index {:?}", path_ref))?;
        (raw, true)
    };

    let mut result: GeneIsoformMap = HashMap::with_capacity(raw.len());

    for (gene_id, entries) in raw {
        let mut entry_list = Vec::with_capacity(entries.len());
        for (interval_str, tx_str) in entries {
            let iv_set = parse_portion_interval_string(&interval_str);
            let iv_set = if is_legacy {
                convert_legacy_intervals(&iv_set, kind)
            } else {
                iv_set
            };
            if iv_set.is_empty() {
                continue;
            }
            let transcripts: HashSet<String> = tx_str
                .split(',')
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
                .collect();
            entry_list.push(AnnotatedIntervalEntry {
                intervals: iv_set,
                transcripts,
            });
        }
        result.insert(gene_id, entry_list);
    }

    Ok(result)
}

fn convert_legacy_intervals(intervals: &IntervalSet, kind: IndexKind) -> IntervalSet {
    let converted = intervals
        .intervals
        .iter()
        .filter_map(|interval| {
            let (start, end) = match kind {
                IndexKind::Exon => (interval.start - 1, interval.end - 1),
                IndexKind::RefSkip => (interval.start, interval.end - 2),
            };
            (start <= end).then(|| Interval::new(start, end))
        })
        .collect();
    IntervalSet::from_intervals(converted)
}

/// Save an in-memory GeneIsoformMap to compressed JSON (.json.gz).
pub fn dump_isoform_json<P: AsRef<Path>>(map: &GeneIsoformMap, path: P) -> Result<()> {
    let path_ref = path.as_ref();
    if let Some(parent) = path_ref.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .with_context(|| format!("Creating index directory: {:?}", parent))?;
        }
    }

    let mut raw: BTreeMap<String, BTreeMap<String, String>> = BTreeMap::new();
    for (gene_id, entries) in map {
        let mut sub_map = BTreeMap::new();
        for entry in entries {
            let iv_str = format_interval_set_to_string(&entry.intervals);
            let mut tx_list: Vec<String> = entry.transcripts.iter().cloned().collect();
            tx_list.sort();
            sub_map.insert(iv_str, tx_list.join(","));
        }
        raw.insert(gene_id.clone(), sub_map);
    }

    let document = IndexDocument {
        format_version: INDEX_FORMAT_VERSION,
        coordinate_system: BAM_COORDINATE_SYSTEM,
        entries: &raw,
    };

    let temporary = temporary_json_path(path_ref);
    let result = (|| {
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
            .with_context(|| format!("Creating temporary index: {:?}", temporary))?;
        let mut gz = GzEncoder::new(BufWriter::new(file), Compression::default());
        serde_json::to_writer(&mut gz, &document)
            .with_context(|| format!("Writing isoform index: {:?}", path_ref))?;
        gz.finish()
            .with_context(|| format!("Finishing isoform index: {:?}", path_ref))?;
        fs::rename(&temporary, path_ref)
            .with_context(|| format!("Replacing isoform index: {:?}", path_ref))?;
        Ok(())
    })();

    if result.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    result
}
