use std::fs::{self, File};
use std::path::Path;

use super::*;
use flate2::read::GzDecoder;
use std::io::Read;

fn read_gzip(path: &Path) -> String {
    let file = File::open(path).unwrap();
    let mut decoder = GzDecoder::new(file);
    let mut contents = String::new();
    decoder.read_to_string(&mut contents).unwrap();
    contents
}

#[test]
fn test_isoform_quantification() {
    let mut quant = IsoformQuantifier::new();

    // Molecule 1: CellA, GENE1, unique to T1
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellA".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI1".to_string(),
            transcripts: Some(vec!["T1".to_string()]),
            reads: 10,
        },
        true,
    );

    // Molecule 2: CellA, GENE1, ambiguous between T1 and T2
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellA".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI2".to_string(),
            transcripts: Some(vec!["T1".to_string(), "T2".to_string()]),
            reads: 5,
        },
        true,
    );

    // CellA, T1 unique count should be 1
    assert_eq!(
        quant
            .unique_counts
            .get(&("T1".to_string(), "CellA".to_string())),
        Some(&1)
    );

    // CellA, T2 unique count should be None/0
    assert_eq!(
        quant
            .unique_counts
            .get(&("T2".to_string(), "CellA".to_string())),
        None
    );

    // Fractional counts: T1 gets 1.0 + 0.5 = 1.5
    let t1_frac = quant
        .fractional_counts
        .get(&("T1".to_string(), "CellA".to_string()))
        .unwrap();
    assert!((t1_frac - 1.5).abs() < 1e-6);

    // T2 gets 0.5
    let t2_frac = quant
        .fractional_counts
        .get(&("T2".to_string(), "CellA".to_string()))
        .unwrap();
    assert!((t2_frac - 0.5).abs() < 1e-6);
}

#[test]
fn test_mex_export_contains_only_unique_assignments() {
    let out_dir =
        std::env::temp_dir().join(format!("mfs_stitcher_matrix_test_{}", std::process::id()));
    let _ = fs::remove_dir_all(&out_dir);

    let mut quant = IsoformQuantifier::new();
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellA".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI1".to_string(),
            transcripts: Some(vec!["T1".to_string()]),
            reads: 3,
        },
        false,
    );
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellA".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI2".to_string(),
            transcripts: Some(vec!["T1".to_string(), "T2".to_string()]),
            reads: 2,
        },
        false,
    );
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellB".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI3".to_string(),
            transcripts: Some(vec!["T2".to_string()]),
            reads: 4,
        },
        false,
    );

    quant.export_mex(&out_dir).unwrap();

    let barcodes = read_gzip(&out_dir.join("barcodes.tsv.gz"));
    assert_eq!(barcodes, "CellA\nCellB\n");

    let features = read_gzip(&out_dir.join("features.tsv.gz"));
    assert_eq!(
        features,
        "T1\tGENE1\tGene Expression\nT2\tGENE1\tGene Expression\n"
    );

    let matrix = read_gzip(&out_dir.join("matrix.mtx.gz"));
    assert!(matrix.contains("2 2 2\n"));
    assert!(matrix.contains("1 1 1\n"));
    assert!(matrix.contains("2 2 1\n"));
    assert!(!matrix.contains("2 1 1\n"));

    let _ = fs::remove_dir_all(out_dir);
}

#[test]
fn test_counts_export_preserves_sorted_rows_and_values() {
    let path = std::env::temp_dir().join(format!(
        "mfs_stitcher_counts_test_{}.tsv.gz",
        std::process::id()
    ));
    let _ = fs::remove_file(&path);

    let mut quant = IsoformQuantifier::new();
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellB".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI1".to_string(),
            transcripts: Some(vec!["T2".to_string()]),
            reads: 4,
        },
        false,
    );
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellA".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI2".to_string(),
            transcripts: Some(vec!["T2".to_string()]),
            reads: 2,
        },
        false,
    );
    quant.add_molecule(
        MoleculeSummary {
            cell: "CellA".to_string(),
            gene: "GENE1".to_string(),
            umi: "UMI3".to_string(),
            transcripts: Some(vec!["T1".to_string()]),
            reads: 3,
        },
        false,
    );

    quant.export_counts_tsv(&path).unwrap();
    let contents = read_gzip(&path);
    assert_eq!(
        contents,
        "cell\tgene_id\ttranscript_id\tunique_counts\tfractional_counts\ttotal_reads\n".to_string()
            + "CellA\tGENE1\tT1\t1\t1.000000\t3\n"
            + "CellA\tGENE1\tT2\t1\t1.000000\t2\n"
            + "CellB\tGENE1\tT2\t1\t1.000000\t4\n"
    );

    let _ = fs::remove_file(path);
}
