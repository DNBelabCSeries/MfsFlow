use std::borrow::Cow;
use std::path::Path;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{Read as BamRead, Reader, Record};
use rustc_hash::FxHashMap;

use crate::fc_postprocess::{
    aux_str, best_intron_assignment_from_bins, effective_intron_is_reverse,
    fill_alignment_blocks_0based, merge_half_open_intervals, IntronChromBins,
};

use crate::feature_counts::{assign_exons, chimeric_pair, ExonCall};

pub(super) struct FragAssignResult<'a> {
    pub(super) gene_id: Option<Cow<'a, str>>,
    pub(super) re_tag: Option<&'static str>,
    pub(super) category: &'static str,
    pub(super) exon_status: &'static str,
}

impl FragAssignResult<'_> {
    fn unassigned(
        category: &'static str,
        re_tag: Option<&'static str>,
        exon_status: &'static str,
    ) -> Self {
        Self {
            gene_id: None,
            re_tag,
            category,
            exon_status,
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn assign_fragment<'a>(
    records: &[Record],
    blocks_per_rec: &mut Vec<Vec<(i64, i64)>>,
    exon_by_tid: &'a [Option<IntronChromBins>],
    intron_by_tid: &[Option<IntronChromBins>],
    strand_mode: i32,
    read_layout: &str,
    count_introns: bool,
    fraction_overlap: f64,
    allow_multi_overlap: bool,
) -> FragAssignResult<'a> {
    blocks_per_rec.resize_with(records.len(), Vec::new);
    for (record, blocks) in records.iter().zip(blocks_per_rec.iter_mut()) {
        blocks.clear();
        if !record.is_unmapped() {
            fill_alignment_blocks_0based(record, blocks);
        }
    }
    if records.iter().all(Record::is_unmapped) {
        return FragAssignResult::unassigned("Unmapped", None, "Unassigned_Unmapped");
    }
    if read_layout.eq_ignore_ascii_case("PE") && chimeric_pair(records) {
        return FragAssignResult::unassigned("Other_Unassigned", None, "Unassigned_Chimera");
    }

    let exon = assign_exons(
        records,
        blocks_per_rec,
        exon_by_tid,
        strand_mode,
        fraction_overlap,
        allow_multi_overlap,
    );
    let exon_status = match exon {
        ExonCall::Assigned(gene) => {
            return FragAssignResult {
                gene_id: Some(gene),
                re_tag: Some("E"),
                category: "Exon",
                exon_status: "Assigned",
            }
        }
        ExonCall::OverlappingLength => {
            return FragAssignResult::unassigned(
                "Other_Unassigned",
                None,
                "Unassigned_Overlapping_Length",
            )
        }
        ExonCall::NoFeatures => "Unassigned_NoFeatures",
        ExonCall::Ambiguity => "Unassigned_Ambiguity",
    };

    // The hybrid backfill is MfsFlow's own rule and has no featureCounts
    // fraction threshold or multi-overlap reporting.
    if count_introns {
        let mapped = records.iter().find(|record| !record.is_unmapped()).unwrap();
        if let Some(Some(bins)) = intron_by_tid.get(mapped.tid() as usize) {
            let strand_record = records
                .iter()
                .find(|r| r.is_first_in_template() && !r.is_unmapped())
                .unwrap_or(mapped);
            let reverse = effective_intron_is_reverse(strand_record);
            let blocks =
                merge_half_open_intervals(blocks_per_rec.iter().flatten().copied().collect());
            let (gene, category) =
                best_intron_assignment_from_bins(bins, &blocks, strand_mode, reverse);
            if let Some(gene) = gene {
                return FragAssignResult {
                    gene_id: Some(Cow::Owned(gene)),
                    re_tag: Some("N"),
                    category: "Intron",
                    exon_status,
                };
            }
            if category == "Ambiguity" {
                return FragAssignResult::unassigned(category, None, exon_status);
            }
        }
    }

    if exon_status == "Unassigned_Ambiguity" {
        FragAssignResult::unassigned("Ambiguity", None, exon_status)
    } else {
        FragAssignResult::unassigned("Intergenic", Some("I"), exon_status)
    }
}

// For unusually distant mates, keep a BGZF virtual offset instead of a full BAM
// record. A separate cursor leaves the sequential decompressor undisturbed.
enum PendingMate {
    Resident(Box<Record>),
    Offset(i64),
}

impl PendingMate {
    fn load(self, path: &Path, cursor: &mut Option<Reader>) -> Result<Record> {
        match self {
            Self::Resident(rec) => Ok(*rec),
            Self::Offset(pos) => {
                if cursor.is_none() {
                    *cursor = Some(Reader::from_path(path)?);
                }
                let reader = cursor.as_mut().unwrap();
                reader.seek(pos)?;
                let mut rec = Record::new();
                reader
                    .read(&mut rec)
                    .context("Missing mate at saved BAM offset")??;
                Ok(rec)
            }
        }
    }
}

pub(super) fn for_each_fragment(
    bam_path: &Path,
    io_threads: usize,
    paired_end: bool,
    retain_nonprimary: bool,
    mut on_fragment: impl FnMut(&mut [Record]) -> Result<()>,
) -> Result<usize> {
    let mut reader = Reader::from_path(bam_path)
        .with_context(|| format!("Failed to open STAR BAM {}", bam_path.display()))?;
    if io_threads > 0 {
        reader.set_threads(io_threads)?;
    }

    // Adjacent reads use a single reusable slot. Non-adjacent mates are
    // recovered by name and read group, with one pending record per end.
    type MateKey = (Vec<u8>, Option<String>, bool);
    let cache_limit = std::env::var("MFSFLOW_MATE_CACHE_RECORDS")
        .ok()
        .map(|v| v.parse::<usize>())
        .transpose()
        .context("Invalid MFSFLOW_MATE_CACHE_RECORDS")?
        .unwrap_or(65536);
    let mut cursor = None;
    let mut warned = false;
    let mut pending: FxHashMap<MateKey, (usize, PendingMate)> = FxHashMap::default();
    let mut peak_pending = 0;
    let mut previous: Option<(usize, Record, Option<i64>)> = None;
    let mut record = Record::new();
    let mut spare = Record::new();
    let mut ordinal = 0;
    loop {
        let offset = (paired_end && pending.len() >= cache_limit).then(|| reader.tell());
        let Some(res) = reader.read(&mut record) else {
            break;
        };

        res.context("Error reading STAR BAM record")?;
        if record.is_secondary() || record.is_supplementary() {
            if retain_nonprimary {
                on_fragment(std::slice::from_mut(&mut record))?;
            }
            continue;
        }
        if !paired_end
            || !record.is_paired()
            || record.is_first_in_template() == record.is_last_in_template()
        {
            on_fragment(std::slice::from_mut(&mut record))?;
            continue;
        }
        ordinal += 1;
        if let Some((index, prior, saved)) = previous.take() {
            if prior.qname() == record.qname()
                && aux_str(&prior, b"RG") == aux_str(&record, b"RG")
                && prior.is_first_in_template() != record.is_first_in_template()
            {
                let mut pair = [prior, record];
                on_fragment(&mut pair)?;
                [spare, record] = pair;
                continue;
            }
            let key = (
                prior.qname().to_vec(),
                aux_str(&prior, b"RG").map(str::to_owned),
                prior.is_first_in_template(),
            );
            let mate = if let Some(pos) = saved {
                if !warned {
                    eprintln!("count-dge: mate cache limit {cache_limit} reached for {}, using BAM offsets",bam_path.display());
                    warned = true;
                }
                PendingMate::Offset(pos)
            } else {
                PendingMate::Resident(Box::new(prior))
            };
            if pending.insert(key, (index, mate)).is_some() {
                bail!(
                    "Multiple primary records for the same read end in {}",
                    bam_path.display()
                );
            }
        }

        if !pending.is_empty() {
            let key = (
                record.qname().to_vec(),
                aux_str(&record, b"RG").map(str::to_owned),
                !record.is_first_in_template(),
            );
            if let Some((_, mate)) = pending.remove(&key) {
                let mate = mate.load(bam_path, &mut cursor)?;
                if mate.qname() != key.0
                    || aux_str(&mate, b"RG") != key.1.as_deref()
                    || mate.is_first_in_template() != key.2
                {
                    bail!("BAM mate offset mismatch in {}", bam_path.display());
                }
                let mut pair = [mate, record];
                on_fragment(&mut pair)?;
                [spare, record] = pair;
                continue;
            }
        }
        previous = Some((
            ordinal,
            std::mem::replace(&mut record, std::mem::take(&mut spare)),
            offset,
        ));
        peak_pending = peak_pending.max(pending.len() + 1);
    }

    let mut orphans: Vec<_> = pending.into_values().collect();
    orphans.sort_unstable_by_key(|(ordinal, _)| *ordinal);
    for (_, mate) in orphans {
        let mut record = mate.load(bam_path, &mut cursor)?;
        on_fragment(std::slice::from_mut(&mut record))?;
    }
    if let Some((_, mut record, _)) = previous {
        on_fragment(std::slice::from_mut(&mut record))?;
    }
    Ok(peak_pending)
}

pub(super) fn pick_representative_idx(records: &[Record]) -> Option<usize> {
    records
        .iter()
        .position(|r| !r.is_paired() || r.is_first_in_template())
}

pub(super) fn for_each_fragment_batch(
    bam_path: &Path,
    io_threads: usize,
    paired_end: bool,
    retain_nonprimary: bool,
    batch_size: usize,
    mut on_batch: impl FnMut(&mut [Vec<Record>]) -> Result<()>,
) -> Result<usize> {
    let mut batch = Vec::<Vec<Record>>::with_capacity(batch_size);
    let mut used = 0;
    let peak_pending = for_each_fragment(
        bam_path,
        io_threads,
        paired_end,
        retain_nonprimary,
        |records| {
            if used == batch.len() {
                batch.push(Vec::new());
            }
            let slot = &mut batch[used];
            slot.resize_with(records.len(), Record::new);
            for (dest, record) in slot.iter_mut().zip(records) {
                std::mem::swap(dest, record);
            }
            used += 1;
            if used == batch_size {
                on_batch(&mut batch)?;
                used = 0;
            }
            Ok(())
        },
    )?;
    if used > 0 {
        on_batch(&mut batch[..used])?;
    }
    Ok(peak_pending)
}
