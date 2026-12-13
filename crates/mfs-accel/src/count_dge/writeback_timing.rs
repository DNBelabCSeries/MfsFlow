use std::time::Duration;

#[derive(Default)]
pub(super) struct WritebackTiming {
    pub(super) read: Duration,
    pub(super) read_wait: Duration,
    pub(super) write_wait: Duration,
    pub(super) prepare: Duration,
    pub(super) write: Duration,
    pub(super) fragments: usize,
    pub(super) records: usize,
}

impl WritebackTiming {
    pub(super) fn report(&self, source: &str, total: Duration) {
        eprintln!(
            "count-dge Pass 2 profile ({source}): fragments={}, records={}, \
             read_and_group={:.3}s, prepare_tags_and_coverage={:.3}s, write_bam={:.3}s, reader_send_wait={:.3}s, tagger_send_wait={:.3}s, wall={:.3}s",
            self.fragments,
            self.records,
            self.read.as_secs_f64(),
            self.prepare.as_secs_f64(),
            self.write.as_secs_f64(), self.read_wait.as_secs_f64(), self.write_wait.as_secs_f64(), total.as_secs_f64(),
        );
    }
}
