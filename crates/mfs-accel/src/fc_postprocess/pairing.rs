use std::path::Path;

use anyhow::Result;
use rust_htslib::bam::{Read as BamRead, Reader, Record};
use rustc_hash::FxHashMap;

use super::{
    aux_str, best_intron_assignment_from_bins, fill_alignment_blocks_0based,
    merge_half_open_intervals, IntronChromBins,
};

pub(super) type IntronCall = (Option<String>, &'static str);

pub(super) fn eligible_mate(rec: &Record) -> bool {
    rec.is_paired()
        && !(rec.is_unmapped()
            || rec.is_mate_unmapped()
            || rec.is_secondary()
            || rec.is_supplementary())
        && rec.is_first_in_template() != rec.is_last_in_template()
        && matches!(
            aux_str(rec, b"XS"),
            Some("Unassigned_NoFeatures" | "Unassigned_Ambiguity")
        )
        && rec.aux(b"XT").is_err()
}

// Common case: adjacent FC records, two reusable buffers, no extra BAM pass.
pub(super) fn visit_intronic_pairs(
    reader: &mut Reader,
    mut visit: impl FnMut(&mut Record, Option<&mut Record>) -> Result<()>,
) -> Result<()> {
    let mut current = Record::new();
    let mut next = Record::new();
    let mut ready = reader.read(&mut current).transpose()?.is_some();
    while ready {
        if eligible_mate(&current) {
            ready = reader.read(&mut next).transpose()?.is_some();
            if ready
                && eligible_mate(&next)
                && next.qname() == current.qname()
                && next.tid() == current.tid()
                && next.is_first_in_template() != current.is_first_in_template()
                && aux_str(&next, b"RG") == aux_str(&current, b"RG")
            {
                visit(&mut current, Some(&mut next))?;
            } else {
                visit(&mut current, None)?;
                std::mem::swap(&mut current, &mut next);
                continue;
            }
        } else {
            visit(&mut current, None)?;
        }
        ready = reader.read(&mut current).transpose()?.is_some();
    }
    Ok(())
}

type MateKey = (Vec<u8>, Option<String>, i32);

pub(super) fn mate_key(record: &Record) -> MateKey {
    (
        record.qname().to_vec(),
        aux_str(record, b"RG").map(str::to_owned),
        record.tid(),
    )
}

pub(super) fn fragment_call(
    first: &Record,
    second: &Record,
    bins: &[Option<IntronChromBins>],
    strand_mode: i32,
) -> IntronCall {
    let r1 = if first.is_first_in_template() {
        first
    } else {
        second
    };
    let mut call = (None, "Intergenic");
    if let Some(Some(chrom)) = bins.get(r1.tid() as usize) {
        let mut blocks = Vec::new();
        let mut other = Vec::new();
        fill_alignment_blocks_0based(first, &mut blocks);
        fill_alignment_blocks_0based(second, &mut other);
        blocks.append(&mut other);
        let merged = merge_half_open_intervals(blocks);
        call = best_intron_assignment_from_bins(chrom, &merged, strand_mode, r1.is_reverse());
    }
    if call.0.is_none()
        && [first, second]
            .iter()
            .any(|r| aux_str(r, b"XS") == Some("Unassigned_Ambiguity"))
    {
        call.1 = "Ambiguity";
    }
    call
}

pub(super) fn displaced_fragment_calls(
    path: &Path,
    bins: &[Option<IntronChromBins>],
    strand_mode: i32,
) -> Result<FxHashMap<MateKey, IntronCall>> {
    let mut reader = Reader::from_path(path)?;
    let mut pending = FxHashMap::default();
    let mut calls = FxHashMap::default();
    visit_intronic_pairs(&mut reader, |record, adjacent| {
        if adjacent.is_none() && eligible_mate(record) {
            let key = mate_key(record);
            let read2 = record.is_last_in_template();
            if let Some(other) = pending.remove(&(key.clone(), !read2)) {
                calls.insert(key, fragment_call(record, &other, bins, strand_mode));
            } else {
                pending.insert((key, read2), record.clone());
            }
        }
        Ok(())
    })?;
    Ok(calls)
}
