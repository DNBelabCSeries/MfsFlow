//! Isoform annotation and compatible transcript assignment.

use std::collections::{HashMap, HashSet};

use crate::interval::IntervalSet;

mod annotation;
mod assignment;
mod index_io;
#[cfg(test)]
mod tests;

pub use annotation::{
    build_isoform_indices_from_gtf, create_interval_entries_sweep_line, extract_attr,
};
pub use assignment::find_compatible_transcripts;
pub use index_io::{
    dump_isoform_json, format_interval_set_to_string, load_isoform_json,
    load_isoform_json_with_kind, parse_portion_interval_string,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IndexKind {
    Exon,
    RefSkip,
}

/// Parsed interval set with its associated transcripts.
#[derive(Debug, Clone)]
pub struct AnnotatedIntervalEntry {
    pub intervals: IntervalSet,
    pub transcripts: HashSet<String>,
}

pub type GeneIsoformMap = HashMap<String, Vec<AnnotatedIntervalEntry>>;
