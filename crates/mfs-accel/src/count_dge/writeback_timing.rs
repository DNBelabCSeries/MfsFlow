use std::time::Duration;

#[derive(Default)]
pub(super) struct WritebackTiming {
    pub(super) prepare: Duration,
    pub(super) write: Duration,
    pub(super) fragments: usize,
    pub(super) records: usize,
}

impl WritebackTiming {
    pub(super) fn report(&self, source: &str, total: Duration) {
        let read_and_group = total.saturating_sub(self.prepare + self.write);
        eprintln!(
            "count-dge Pass 2 profile ({source}): fragments={}, records={}, \
             read_and_group={:.3}s, prepare_tags_and_coverage={:.3}s, write_bam={:.3}s",
            self.fragments,
            self.records,
            read_and_group.as_secs_f64(),
            self.prepare.as_secs_f64(),
            self.write.as_secs_f64(),
        );
    }
}
