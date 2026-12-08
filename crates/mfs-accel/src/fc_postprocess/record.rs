use anyhow::{Context, Result};
use rust_htslib::bam::record::{Aux, Cigar};
use rust_htslib::bam::Record;

pub(super) fn normalize_read_category(category: &str) -> &'static str {
    match category {
        "Exon" => "Exon",
        "Intron" => "Intron",
        "Intergenic" => "Intergenic",
        "Ambiguity" => "Ambiguity",
        "Unmapped" => "Unmapped",
        _ => "Other_Unassigned",
    }
}

pub(super) fn is_pair_representative(record: &Record) -> bool {
    if record.is_secondary() || record.is_supplementary() {
        return false;
    }
    if !record.is_paired() {
        return true;
    }
    record.is_first_in_template()
}

pub(crate) fn fill_alignment_blocks_0based(record: &Record, blocks: &mut Vec<(i64, i64)>) {
    blocks.clear();
    let mut curr = record.pos();
    if curr < 0 {
        return;
    }
    for op in record.cigar().iter() {
        match *op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let len = i64::from(len);
                if len > 0 {
                    blocks.push((curr, curr + len));
                    curr += len;
                }
            }
            Cigar::Del(len) | Cigar::RefSkip(len) => {
                curr += i64::from(len);
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
}

pub(crate) fn set_string_tag(record: &mut Record, tag: &[u8; 2], value: &str) -> Result<()> {
    let _ = record.remove_aux(tag);
    record
        .push_aux(tag, Aux::String(value))
        .with_context(|| format!("Failed to set BAM tag {:?}", std::str::from_utf8(tag)))?;
    Ok(())
}

fn inspect_xt_value(
    xt_val: &str,
    intron_gene: &mut Option<String>,
) -> Option<(Option<String>, Option<&'static str>, Option<&'static str>)> {
    for raw_token in xt_val.split(',') {
        let token = raw_token.trim();
        if token.is_empty() {
            continue;
        }
        if let Some((prefix, _)) = token.split_once("__INTRON__") {
            if intron_gene.is_none() && !prefix.is_empty() {
                *intron_gene = Some(prefix.to_string());
            }
        } else {
            return Some((Some(token.to_string()), Some("E"), Some("Exon")));
        }
    }
    None
}

pub(super) fn choose_assignment_from_xt(
    record: &Record,
) -> (Option<String>, Option<&'static str>, Option<&'static str>) {
    let mut intron_gene: Option<String> = None;

    match record.aux(b"XT") {
        Err(_) => return (None, None, None),
        Ok(Aux::String(xt_val)) if !xt_val.is_empty() && !xt_val.contains("__INTRON__") => {
            if let Some(found) = inspect_xt_value(xt_val, &mut intron_gene) {
                return found;
            }
        }
        _ => {}
    }

    intron_gene = None;
    for (tag, aux) in record.aux_iter().flatten() {
        if tag != b"XT" {
            continue;
        }
        if let Aux::String(xt_val) = aux {
            if xt_val.is_empty() {
                continue;
            }
            if let Some(found) = inspect_xt_value(xt_val, &mut intron_gene) {
                return found;
            }
        }
    }

    if let Some(gene) = intron_gene {
        return (Some(gene), Some("N"), Some("Intron"));
    }
    (None, None, None)
}

pub(crate) fn aux_str<'a>(record: &'a Record, tag: &[u8; 2]) -> Option<&'a str> {
    match record.aux(tag) {
        Ok(Aux::String(val)) => Some(val),
        _ => None,
    }
}

#[cfg(test)]
pub(super) fn aux_string(record: &Record, tag: &[u8; 2]) -> Option<String> {
    aux_str(record, tag).map(str::to_string)
}
