use anyhow::Result;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Record;

use super::barcode::aux_str;

enum OwnedAux {
    StrRange(usize, usize),
    I32(i32),
    U32(u32),
    F32(f32),
    Char(u8),
}

#[derive(Default)]
pub(super) struct AdjustScratch {
    qname: Vec<u8>,
    orig_seq: Vec<u8>,
    orig_qual: Vec<u8>,
    new_seq: Vec<u8>,
    new_qual: Vec<u8>,
    aux_str_buf: String,
    saved_aux: Vec<([u8; 2], OwnedAux)>,
    umi_buf: String,
    umi_qual_buf: String,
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

    scratch.aux_str_buf.clear();
    scratch.saved_aux.clear();
    for (tag_bytes, aux) in record.aux_iter().flatten() {
        if tag_bytes.len() == 2 {
            let tag = [tag_bytes[0], tag_bytes[1]];
            let owned = match aux {
                Aux::String(s) => {
                    let start = scratch.aux_str_buf.len();
                    scratch.aux_str_buf.push_str(s);
                    Some(OwnedAux::StrRange(start, scratch.aux_str_buf.len()))
                }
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
            OwnedAux::StrRange(s, e) => {
                record.push_aux(&tag, Aux::String(&scratch.aux_str_buf[s..e]))?
            }
            OwnedAux::I32(v) => record.push_aux(&tag, Aux::I32(v))?,
            OwnedAux::U32(v) => record.push_aux(&tag, Aux::U32(v))?,
            OwnedAux::F32(v) => record.push_aux(&tag, Aux::Float(v))?,
            OwnedAux::Char(v) => record.push_aux(&tag, Aux::Char(v))?,
        }
    }
    Ok(())
}

pub(super) fn adjust_read_sequence(
    record: &mut Record,
    is_internal: bool,
    scratch: &mut AdjustScratch,
) -> Result<()> {
    let flag = record.flags();
    if flag == 77 {
        let seq_len = record.seq_len();
        if seq_len == 0 {
            return Ok(());
        }
        scratch.orig_seq.clear();
        scratch.orig_seq.reserve(seq_len);
        let rec_seq = record.seq();
        for i in 0..seq_len {
            scratch.orig_seq.push(rec_seq[i]);
        }
        scratch.orig_qual.clear();
        scratch.orig_qual.extend_from_slice(record.qual());

        if !is_internal {
            if seq_len > 3 {
                scratch.new_seq.clear();
                scratch.new_seq.extend_from_slice(&scratch.orig_seq[3..]);
                scratch.new_qual.clear();
                if scratch.orig_qual.len() == seq_len {
                    scratch.new_qual.extend_from_slice(&scratch.orig_qual[3..]);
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

        scratch.umi_buf.clear();
        if let Some(umi) = aux_str(record, b"UR").filter(|u| !u.is_empty()) {
            scratch.umi_buf.push_str(umi);
        }
        if !scratch.umi_buf.is_empty() {
            scratch.umi_qual_buf.clear();
            if let Some(uq) = aux_str(record, b"UY") {
                scratch.umi_qual_buf.push_str(uq);
            }
            scratch.new_seq.clear();
            scratch
                .new_seq
                .reserve(scratch.umi_buf.len() + scratch.orig_seq.len());
            scratch
                .new_seq
                .extend_from_slice(scratch.umi_buf.as_bytes());
            scratch.new_seq.extend_from_slice(&scratch.orig_seq);

            scratch.new_qual.clear();
            if scratch.umi_qual_buf.len() == scratch.umi_buf.len() && !scratch.orig_qual.is_empty()
            {
                scratch.new_qual.reserve(scratch.new_seq.len());
                scratch
                    .new_qual
                    .extend(scratch.umi_qual_buf.bytes().map(|b| b.saturating_sub(33)));
                scratch.new_qual.extend_from_slice(&scratch.orig_qual);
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
            let _ = record.remove_aux(b"UR");
            let _ = record.remove_aux(b"UY");
        }
    } else if flag == 141 && is_internal {
        let _ = record.remove_aux(b"UR");
        let _ = record.remove_aux(b"UY");
    }
    Ok(())
}
