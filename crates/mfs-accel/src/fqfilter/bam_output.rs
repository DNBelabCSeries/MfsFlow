use std::path::Path;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{CompressionLevel, Header, Record, Writer};

use crate::correct_bc::{BarcodeCorrector, BarcodeRoute, CorrectionScratch};

use super::{FixedBarcodeSplit, PreparedBamPair, ReadGroupSpec};

pub(super) fn fixed_barcode_corrector(
    enabled: bool,
    split: Option<&FixedBarcodeSplit>,
    groups: &[ReadGroupSpec],
    shards: usize,
) -> Result<Option<BarcodeCorrector>> {
    match (enabled, split) {
        (false, None) => Ok(None),
        (true, Some(split)) => {
            if split.out_internal_bams.len() != shards {
                bail!("Fixed-barcode split requires one Internal BAM per UMI BAM");
            }
            if groups
                .iter()
                .any(|group| group.fixed_bc.as_deref().unwrap_or("").is_empty())
            {
                bail!("Fixed-barcode split requires a samplesheet barcode for every FASTQ group");
            }
            Ok(Some(BarcodeCorrector::new(None, Some(&split.idmap))?))
        }
        _ => bail!("Fixed-barcode split requires both --split-fixed-barcodes and its output spec"),
    }
}

pub(super) struct BamOutput<'a> {
    umi: Writer,
    internal: Option<Writer>,
    corrector: Option<&'a BarcodeCorrector>,
}

impl<'a> BamOutput<'a> {
    pub(super) fn open(
        umi_path: &Path,
        internal_path: Option<&Path>,
        header: &Header,
        corrector: Option<&'a BarcodeCorrector>,
        extra_threads: usize,
    ) -> Result<Self> {
        let open = |path: &Path| {
            let mut writer = Writer::from_path(path, header, rust_htslib::bam::Format::Bam)
                .with_context(|| format!("Failed to open output BAM {}", path.display()))?;
            if extra_threads > 0 {
                writer.set_threads(extra_threads)?;
            }
            writer.set_compression_level(CompressionLevel::Level(1))?;
            Ok::<_, anyhow::Error>(writer)
        };
        Ok(Self {
            umi: open(umi_path)?,
            internal: internal_path.map(open).transpose()?,
            corrector,
        })
    }

    fn write(&mut self, record: &mut Record, scratch: &mut CorrectionScratch) -> Result<()> {
        if let Some(corrector) = self.corrector {
            if matches!(
                corrector.correct(record, scratch, false)?,
                BarcodeRoute::Internal
            ) {
                return self
                    .internal
                    .as_mut()
                    .context("Missing Internal BAM writer")?
                    .write(record)
                    .map_err(Into::into);
            }
        }
        self.umi.write(record)?;
        Ok(())
    }
}

pub(super) struct BarcodeTags<'a> {
    pub(super) bc: &'a str,
    pub(super) umi: &'a str,
    pub(super) bc_q: &'a str,
    pub(super) umi_q: &'a str,
}

#[derive(Default)]
pub(super) struct BamWriteScratch {
    rec: Record,
    phred_qual: Vec<u8>,
    correction: CorrectionScratch,
}

pub(super) fn write_bam_record(
    writer: &mut BamOutput<'_>,
    scratch: &mut BamWriteScratch,
    qname: &[u8],
    flag: u16,
    seq: &[u8],
    qual: &[u8],
    tags: &BarcodeTags<'_>,
) -> Result<()> {
    scratch.phred_qual.clear();
    scratch
        .phred_qual
        .extend(qual.iter().map(|&b| b.saturating_sub(33)));
    scratch.rec.set(qname, None, seq, &scratch.phred_qual);
    scratch.rec.set_flags(flag);
    for tag in [b"CR", b"UR", b"CY", b"UY"] {
        let _ = scratch.rec.remove_aux(tag);
    }
    if writer.corrector.is_some() {
        for tag in [b"CB", b"CC"] {
            let _ = scratch.rec.remove_aux(tag);
        }
    }
    scratch.rec.push_aux(b"CR", Aux::String(tags.bc))?;
    scratch.rec.push_aux(b"UR", Aux::String(tags.umi))?;
    scratch.rec.push_aux(b"CY", Aux::String(tags.bc_q))?;
    scratch.rec.push_aux(b"UY", Aux::String(tags.umi_q))?;
    writer.write(&mut scratch.rec, &mut scratch.correction)?;
    Ok(())
}

pub(super) fn write_prepared_batch(
    writer: &mut BamOutput<'_>,
    scratch: &mut BamWriteScratch,
    records: Vec<PreparedBamPair>,
) -> Result<()> {
    for item in records {
        let tags = BarcodeTags {
            bc: &item.bc,
            umi: &item.umi,
            bc_q: &item.bc_q,
            umi_q: &item.umi_q,
        };
        write_bam_record(
            writer,
            scratch,
            &item.qname,
            if item.layout_pe { 77 } else { 4 },
            &item.cdna1,
            &item.cdna1_q,
            &tags,
        )?;
        if item.layout_pe {
            write_bam_record(
                writer,
                scratch,
                &item.qname,
                141,
                &item.cdna2,
                &item.cdna2_q,
                &tags,
            )?;
        }
    }
    Ok(())
}
