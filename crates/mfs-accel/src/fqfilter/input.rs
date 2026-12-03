use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;

pub(super) struct FastqRecord {
    pub(super) header: Vec<u8>,
    pub(super) seq: Vec<u8>,
    pub(super) qual: Vec<u8>,
}

pub(super) fn open_fastq_reader(path: &Path) -> Result<Box<dyn BufRead>> {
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
    plus_buf: &mut Vec<u8>,
) -> Result<Option<FastqRecord>> {
    let mut header = Vec::with_capacity(128);
    let n = reader.read_until(b'\n', &mut header)?;
    if n == 0 {
        return Ok(None);
    }

    let mut seq = Vec::with_capacity(256);
    plus_buf.clear();
    let mut qual = Vec::with_capacity(256);
    let n_seq = reader.read_until(b'\n', &mut seq)?;
    let n_plus = reader.read_until(b'\n', plus_buf)?;
    let n_qual = reader.read_until(b'\n', &mut qual)?;
    if n_seq == 0 || n_plus == 0 || n_qual == 0 {
        bail!("Incomplete FASTQ record {record_number} in {source}");
    }

    trim_line_end(&mut header);
    trim_line_end(&mut seq);
    trim_line_end(plus_buf);
    trim_line_end(&mut qual);

    if !header.starts_with(b"@") {
        bail!("Invalid FASTQ header at record {record_number} in {source}");
    }
    if !plus_buf.starts_with(b"+") {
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

pub(super) fn read_mate_group_records(
    readers: &mut [Box<dyn BufRead>],
    labels: &[String],
    record_number: usize,
    plus_buf: &mut Vec<u8>,
) -> Result<Option<Vec<FastqRecord>>> {
    let mut records: Vec<Option<FastqRecord>> = Vec::with_capacity(readers.len());
    for (reader, label) in readers.iter_mut().zip(labels.iter()) {
        records.push(read_fastq_record(
            reader.as_mut(),
            label,
            record_number,
            plus_buf,
        )?);
    }

    let any_some = records.iter().any(Option::is_some);
    let all_some = records.iter().all(Option::is_some);
    if !any_some {
        return Ok(None);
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
                .map(|r| String::from_utf8_lossy(canonical_fastq_read_id(&r.header)).into_owned())
                .collect();
            bail!(
                "FASTQ mate ID mismatch at record {record_number}: {}",
                all_ids.join(", ")
            );
        }
    }

    Ok(Some(records))
}
