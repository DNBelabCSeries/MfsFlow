//! Direct single-cell transcript isoform quantification and matrix export (MEX & TSV).

use std::collections::{BTreeSet, HashMap};

mod export;
#[cfg(test)]
mod tests;

/// Molecule summary information used for isoform quantification
#[derive(Debug, Clone)]
pub struct MoleculeSummary {
    pub cell: String,
    pub gene: String,
    pub umi: String,
    pub transcripts: Option<Vec<String>>,
    pub reads: i32,
}

/// Accumulator for single-cell isoform expression counts
#[derive(Default)]
pub struct IsoformQuantifier {
    // (transcript_id, cell_barcode) -> unique molecule count
    pub unique_counts: HashMap<(String, String), u32>,
    // (transcript_id, cell_barcode) -> fractional molecule count
    pub fractional_counts: HashMap<(String, String), f64>,
    // (transcript_id, cell_barcode) -> total reads
    pub read_counts: HashMap<(String, String), i32>,
    // transcript_id -> gene_id
    pub transcript_to_gene: HashMap<String, String>,
    // All observed cells
    pub cells: BTreeSet<String>,
    // All observed transcripts
    pub transcripts: BTreeSet<String>,
    // Stored molecules (optional for molecules.tsv)
    pub molecules: Vec<MoleculeSummary>,
    collect_matrix: bool,
    collect_counts: bool,
    record_molecules: bool,
}

impl IsoformQuantifier {
    pub fn new() -> Self {
        Self::with_options(true, true, true)
    }

    /// Create a quantifier with only the accumulators required by requested
    /// outputs.  Keeping the legacy `new()` behavior makes the public helper
    /// convenient in tests and downstream callers, while the pipeline can
    /// avoid large maps when it only needs a stitched BAM.
    pub fn with_options(
        collect_matrix: bool,
        collect_counts: bool,
        record_molecules: bool,
    ) -> Self {
        Self {
            unique_counts: HashMap::new(),
            fractional_counts: HashMap::new(),
            read_counts: HashMap::new(),
            transcript_to_gene: HashMap::new(),
            cells: BTreeSet::new(),
            transcripts: BTreeSet::new(),
            molecules: Vec::new(),
            collect_matrix,
            collect_counts,
            record_molecules,
        }
    }

    pub fn add_molecule(&mut self, mol: MoleculeSummary, record_molecule_list: bool) {
        if self.collect_matrix {
            self.cells.insert(mol.cell.clone());
        }

        if let Some(ref tx_list) = mol.transcripts {
            if !tx_list.is_empty() {
                let k = tx_list.len();
                let is_unique = k == 1;
                let frac = 1.0 / (k as f64);

                for tx in tx_list {
                    if self.collect_matrix {
                        self.transcripts.insert(tx.clone());
                    }
                    if self.collect_matrix || self.collect_counts {
                        self.transcript_to_gene
                            .entry(tx.clone())
                            .or_insert_with(|| mol.gene.clone());
                    }

                    if self.collect_matrix || self.collect_counts {
                        let key = (tx.clone(), mol.cell.clone());
                        if is_unique {
                            *self.unique_counts.entry(key.clone()).or_insert(0) += 1;
                        }
                        if self.collect_counts {
                            *self.fractional_counts.entry(key.clone()).or_insert(0.0) += frac;
                            *self.read_counts.entry(key).or_insert(0) += mol.reads;
                        }
                    }
                }
            }
        }

        if record_molecule_list && self.record_molecules {
            self.molecules.push(mol);
        }
    }
}
