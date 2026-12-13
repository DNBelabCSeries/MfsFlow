use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Arc, Mutex};

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;

pub(super) const DEFAULT_CHUNK_RECORDS: usize = 8192;
const MAX_REUSABLE_FASTQ_CHUNKS: usize = 2;
const MAX_REUSABLE_FASTQ_BUFFER_BYTES: usize = 16 * 1024 * 1024;

pub(super) type FastqChunkPool = Arc<Mutex<Vec<FlatFastqChunk>>>;

#[derive(Clone, Copy)]
pub(super) struct FastqSpan {
    pub(super) header: (u32, u32),
    pub(super) seq: (u32, u32),
    pub(super) qual: (u32, u32),
}

pub(super) struct FlatFastqChunk {
    pub(super) buf: Vec<u8>,
    pub(super) spans: Vec<FastqSpan>,
    pub(super) start_record: usize,
}

impl FlatFastqChunk {
    pub(super) fn len(&self) -> usize {
        self.spans.len()
    }

    pub(super) fn header(&self, idx: usize) -> &[u8] {
        let (s, e) = self.spans[idx].header;
        &self.buf[s as usize..e as usize]
    }

    pub(super) fn seq(&self, idx: usize) -> &[u8] {
        let (s, e) = self.spans[idx].seq;
        &self.buf[s as usize..e as usize]
    }

    pub(super) fn qual(&self, idx: usize) -> &[u8] {
        let (s, e) = self.spans[idx].qual;
        &self.buf[s as usize..e as usize]
    }
}

pub(super) struct MateGroupChunk {
    pub(super) mates: Vec<FlatFastqChunk>,
    pub(super) fixed_bc: Option<String>,
}

pub(super) fn new_fastq_chunk_pool() -> FastqChunkPool {
    Arc::new(Mutex::new(Vec::with_capacity(MAX_REUSABLE_FASTQ_CHUNKS)))
}

pub(super) fn recycle_mate_group(pool: &FastqChunkPool, chunk: MateGroupChunk) {
    let mut recycled = pool.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    for mate in chunk.mates {
        if recycled.len() < MAX_REUSABLE_FASTQ_CHUNKS
            && mate.buf.capacity() <= MAX_REUSABLE_FASTQ_BUFFER_BYTES
        {
            recycled.push(mate);
        }
    }
}

impl MateGroupChunk {
    pub(super) fn len(&self) -> usize {
        self.mates.first().map_or(0, FlatFastqChunk::len)
    }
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

#[inline]
fn trim_line_end_in(buf: &mut Vec<u8>, start: usize) {
    while buf.len() > start && matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

fn read_flat_fastq_chunk(
    reader: &mut dyn BufRead,
    source: &str,
    max_records: usize,
    start_record: usize,
    plus_buf: &mut Vec<u8>,
    pool: &FastqChunkPool,
) -> Result<Option<FlatFastqChunk>> {
    let recycled = pool
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
        .pop();
    let (mut buf, mut spans) = recycled.map_or_else(
        || {
            (
                Vec::with_capacity(max_records * 256),
                Vec::with_capacity(max_records),
            )
        },
        |mut chunk| {
            chunk.buf.clear();
            chunk.spans.clear();
            (chunk.buf, chunk.spans)
        },
    );

    for offset in 0..max_records {
        let record_number = start_record + offset;

        let h_start = buf.len();
        let n_header = reader.read_until(b'\n', &mut buf)?;
        if n_header == 0 {
            break;
        }
        trim_line_end_in(&mut buf, h_start);
        let h_end = buf.len();

        let s_start = buf.len();
        let n_seq = reader.read_until(b'\n', &mut buf)?;
        trim_line_end_in(&mut buf, s_start);
        let s_end = buf.len();

        plus_buf.clear();
        let n_plus = reader.read_until(b'\n', plus_buf)?;
        trim_line_end_in(plus_buf, 0);

        let q_start = buf.len();
        let n_qual = reader.read_until(b'\n', &mut buf)?;
        trim_line_end_in(&mut buf, q_start);
        let q_end = buf.len();

        if n_seq == 0 || n_plus == 0 || n_qual == 0 {
            bail!("Incomplete FASTQ record {record_number} in {source}");
        }
        if !buf[h_start..h_end].starts_with(b"@") {
            bail!("Invalid FASTQ header at record {record_number} in {source}");
        }
        if !plus_buf.starts_with(b"+") {
            bail!("Invalid FASTQ separator at record {record_number} in {source}");
        }
        let seq_len = s_end - s_start;
        let qual_len = q_end - q_start;
        if seq_len == 0 {
            bail!("Empty FASTQ sequence at record {record_number} in {source}");
        }
        if seq_len != qual_len {
            let name = String::from_utf8_lossy(&buf[h_start..h_end]);
            bail!("SEQ/QUAL length mismatch for {name} in {source}: {seq_len} vs {qual_len}");
        }

        spans.push(FastqSpan {
            header: (h_start as u32, h_end as u32),
            seq: (s_start as u32, s_end as u32),
            qual: (q_start as u32, q_end as u32),
        });
    }

    if spans.is_empty() {
        Ok(None)
    } else {
        Ok(Some(FlatFastqChunk {
            buf,
            spans,
            start_record,
        }))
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

pub(super) fn validate_mate_ids(mates: &[FlatFastqChunk], idx: usize) -> Result<()> {
    if mates.len() == 2 {
        let id1 = canonical_fastq_read_id(mates[0].header(idx));
        let id2 = canonical_fastq_read_id(mates[1].header(idx));
        if id1 != id2 {
            let record_number = mates[0].start_record + idx;
            bail!(
                "FASTQ mate ID mismatch at record {record_number}: {}, {}",
                String::from_utf8_lossy(id1),
                String::from_utf8_lossy(id2)
            );
        }
    } else if mates.len() > 2 {
        let first_id = canonical_fastq_read_id(mates[0].header(idx));
        if mates
            .iter()
            .skip(1)
            .any(|m| canonical_fastq_read_id(m.header(idx)) != first_id)
        {
            let record_number = mates[0].start_record + idx;
            let all_ids: Vec<String> = mates
                .iter()
                .map(|m| {
                    String::from_utf8_lossy(canonical_fastq_read_id(m.header(idx))).into_owned()
                })
                .collect();
            bail!(
                "FASTQ mate ID mismatch at record {record_number}: {}",
                all_ids.join(", ")
            );
        }
    }
    Ok(())
}

fn align_chunk_pair(
    chunks: Vec<Option<FlatFastqChunk>>,
    labels: &[String],
) -> Result<Option<Vec<FlatFastqChunk>>> {
    let any_some = chunks.iter().any(Option::is_some);
    if !any_some {
        return Ok(None);
    }
    let all_some = chunks.iter().all(Option::is_some);
    if !all_some {
        let record_number = chunks
            .iter()
            .flatten()
            .map(|c| c.start_record + c.len())
            .min()
            .unwrap_or(1);
        let ended: Vec<&str> = chunks
            .iter()
            .enumerate()
            .filter(|(_, r)| r.is_none())
            .map(|(i, _)| labels[i].as_str())
            .collect();
        let remaining: Vec<&str> = chunks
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

    let mut unwrapped: Vec<FlatFastqChunk> = chunks.into_iter().map(Option::unwrap).collect();
    if unwrapped.len() > 1 {
        let min_len = unwrapped.iter().map(FlatFastqChunk::len).min().unwrap_or(0);
        let max_len = unwrapped.iter().map(FlatFastqChunk::len).max().unwrap_or(0);
        if min_len != max_len {
            let record_number = unwrapped[0].start_record + min_len;
            let ended: Vec<&str> = unwrapped
                .iter()
                .enumerate()
                .filter(|(_, c)| c.len() == min_len)
                .map(|(i, _)| labels[i].as_str())
                .collect();
            let remaining: Vec<&str> = unwrapped
                .iter()
                .enumerate()
                .filter(|(_, c)| c.len() > min_len)
                .map(|(i, _)| labels[i].as_str())
                .collect();
            bail!(
                "FASTQ mate count mismatch at record {record_number}; ended: {}; still has data: {}",
                ended.join(", "),
                remaining.join(", ")
            );
        }
    }

    if unwrapped.is_empty() {
        return Ok(None);
    }
    let _ = &mut unwrapped;
    Ok(Some(unwrapped))
}

pub(super) fn stream_group_chunks(
    files: &[PathBuf],
    fixed_bc: Option<&str>,
    chunk_records: usize,
    parallel_mates: bool,
    remaining_limit: Option<usize>,
    pool: &FastqChunkPool,
    mut on_chunk: impl FnMut(MateGroupChunk) -> Result<bool>,
) -> Result<usize> {
    if files.is_empty() || remaining_limit == Some(0) {
        return Ok(0);
    }
    let labels: Vec<String> = files.iter().map(|p| p.display().to_string()).collect();
    let fixed_owned = fixed_bc.map(str::to_owned);
    let mut emitted = 0usize;

    if !parallel_mates || files.len() < 2 {
        let mut readers = files
            .iter()
            .map(|p| open_fastq_reader(p))
            .collect::<Result<Vec<_>>>()?;
        let mut plus_buf = Vec::with_capacity(256);
        let mut start_record = 1usize;
        loop {
            let limit = match remaining_limit {
                Some(rem) if emitted >= rem => break,
                Some(rem) => (rem - emitted).min(chunk_records),
                None => chunk_records,
            };
            let mut raw = Vec::with_capacity(readers.len());
            for (reader, label) in readers.iter_mut().zip(labels.iter()) {
                raw.push(read_flat_fastq_chunk(
                    reader.as_mut(),
                    label,
                    limit,
                    start_record,
                    &mut plus_buf,
                    pool,
                )?);
            }
            let Some(mates) = align_chunk_pair(raw, &labels)? else {
                break;
            };
            let count = mates[0].len();
            start_record += count;
            emitted += count;
            if !on_chunk(MateGroupChunk {
                mates,
                fixed_bc: fixed_owned.clone(),
            })? {
                break;
            }
        }
        return Ok(emitted);
    }

    std::thread::scope(|scope| -> Result<usize> {
        let mut rxs = Vec::with_capacity(files.len());
        let mut handles = Vec::with_capacity(files.len());
        for (path, label) in files.iter().zip(labels.iter()) {
            let (tx, rx) = mpsc::sync_channel::<Result<FlatFastqChunk>>(4);
            rxs.push(rx);
            let path = path.as_path();
            let label = label.as_str();
            let pool = Arc::clone(pool);
            handles.push(scope.spawn(move || {
                let mut reader = match open_fastq_reader(path) {
                    Ok(r) => r,
                    Err(err) => {
                        let _ = tx.send(Err(err));
                        return;
                    }
                };
                let mut plus_buf = Vec::with_capacity(256);
                let mut start_record = 1usize;
                let mut read_total = 0usize;
                loop {
                    let limit = match remaining_limit {
                        Some(rem) if read_total >= rem => break,
                        Some(rem) => (rem - read_total).min(chunk_records),
                        None => chunk_records,
                    };
                    match read_flat_fastq_chunk(
                        reader.as_mut(),
                        label,
                        limit,
                        start_record,
                        &mut plus_buf,
                        &pool,
                    ) {
                        Ok(Some(chunk)) => {
                            let n = chunk.len();
                            start_record += n;
                            read_total += n;
                            if tx.send(Ok(chunk)).is_err() {
                                break;
                            }
                        }
                        Ok(None) => break,
                        Err(err) => {
                            let _ = tx.send(Err(err));
                            break;
                        }
                    }
                }
            }));
        }

        let mut loop_res: Result<()> = Ok(());
        loop {
            let mut raw = Vec::with_capacity(rxs.len());
            for rx in &rxs {
                match rx.recv() {
                    Ok(Ok(chunk)) => raw.push(Some(chunk)),
                    Ok(Err(err)) => {
                        loop_res = Err(err);
                        break;
                    }
                    Err(_) => raw.push(None),
                }
            }
            if loop_res.is_err() {
                break;
            }
            match align_chunk_pair(raw, &labels) {
                Ok(Some(mates)) => {
                    let count = mates[0].len();
                    emitted += count;
                    match on_chunk(MateGroupChunk {
                        mates,
                        fixed_bc: fixed_owned.clone(),
                    }) {
                        Ok(true) => {}
                        Ok(false) => break,
                        Err(err) => {
                            loop_res = Err(err);
                            break;
                        }
                    }
                }
                Ok(None) => break,
                Err(err) => {
                    loop_res = Err(err);
                    break;
                }
            }
        }

        drop(rxs);
        for handle in handles {
            if handle.join().is_err() && loop_res.is_ok() {
                loop_res = Err(anyhow::anyhow!("FASTQ reader thread panicked"));
            }
        }
        loop_res?;
        Ok(emitted)
    })
}
