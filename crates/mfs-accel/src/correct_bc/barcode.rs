use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Record;
use rustc_hash::{FxHashMap, FxHashSet};

use super::sequence::{adjust_read_sequence, AdjustScratch};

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

pub(super) fn aux_str<'a>(record: &'a Record, tag: &[u8; 2]) -> Option<&'a str> {
    match record.aux(tag) {
        Ok(Aux::String(val)) => Some(val),
        _ => None,
    }
}

#[cfg(test)]
pub(super) fn aux_string(record: &Record, tag: &[u8; 2]) -> Option<String> {
    aux_str(record, tag).map(str::to_string)
}

fn set_string_tag(record: &mut Record, tag: &[u8; 2], value: &str) -> Result<()> {
    let _ = record.remove_aux(tag);
    record
        .push_aux(tag, Aux::String(value))
        .with_context(|| format!("Failed to set tag {:?}", std::str::from_utf8(tag)))?;
    Ok(())
}

pub(crate) struct BarcodeCorrector {
    bc_map: FxHashMap<String, String>,
    id_map: FxHashMap<String, String>,
    internal_bcs: FxHashSet<String>,
}

#[derive(Default)]
pub(crate) struct CorrectionScratch {
    raw_bc: String,
    corrected_bc: String,
    adjustment: AdjustScratch,
}

pub(crate) enum BarcodeRoute {
    Umi,
    Internal,
    Drop,
}

impl BarcodeCorrector {
    pub(crate) fn new(binmap: Option<&Path>, idmap: Option<&Path>) -> Result<Self> {
        let bc_map = binmap.map(load_bc_map).unwrap_or_default();
        let (id_map, internal_bcs) = match idmap {
            Some(path) if !path.as_os_str().is_empty() => load_id_map(path)?,
            _ => (FxHashMap::default(), FxHashSet::default()),
        };
        Ok(Self {
            bc_map,
            id_map,
            internal_bcs,
        })
    }

    pub(crate) fn correct(
        &self,
        record: &mut Record,
        scratch: &mut CorrectionScratch,
        drop_unassigned: bool,
    ) -> Result<BarcodeRoute> {
        let Some(raw_bc) = aux_str(record, b"CR").filter(|bc| !bc.is_empty()) else {
            return Ok(if drop_unassigned {
                BarcodeRoute::Drop
            } else {
                BarcodeRoute::Umi
            });
        };
        let was_lowercase = raw_bc.bytes().any(|base| base.is_ascii_lowercase());
        let barcode = if was_lowercase {
            scratch.raw_bc.clear();
            scratch.raw_bc.push_str(raw_bc);
            scratch.raw_bc.make_ascii_uppercase();
            scratch.raw_bc.as_str()
        } else {
            raw_bc
        };
        let corrected = self.bc_map.get(barcode).map_or(barcode, String::as_str);
        let is_internal = self.internal_bcs.contains(corrected);
        let well = self.id_map.get(corrected).map(String::as_str);
        if drop_unassigned && well.is_none() {
            return Ok(BarcodeRoute::Drop);
        }

        if well.is_some() {
            scratch.corrected_bc.clear();
            scratch.corrected_bc.push_str(corrected);
        }
        adjust_read_sequence(record, is_internal, &mut scratch.adjustment)?;
        if was_lowercase {
            set_string_tag(record, b"CR", &scratch.raw_bc)?;
        }
        if let Some(well) = well {
            set_string_tag(record, b"CC", &scratch.corrected_bc)?;
            set_string_tag(record, b"CB", well)?;
        } else {
            let _ = record.remove_aux(b"CC");
            let _ = record.remove_aux(b"CB");
        }
        Ok(if is_internal {
            BarcodeRoute::Internal
        } else {
            BarcodeRoute::Umi
        })
    }
}
