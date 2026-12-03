use std::fs::{self, File};

use super::regions::gene_cluster_ranges;
use super::*;

#[test]
fn test_gene_clusters_are_non_overlapping_and_ordered() {
    let genes = vec![
        GeneInfo {
            gene_id: "G1".to_string(),
            seqid: "chr1".to_string(),
            start: 10,
            end: 20,
            tid: 0,
        },
        GeneInfo {
            gene_id: "G2".to_string(),
            seqid: "chr1".to_string(),
            start: 21,
            end: 30,
            tid: 0,
        },
        GeneInfo {
            gene_id: "G3".to_string(),
            seqid: "chr1".to_string(),
            start: 100,
            end: 110,
            tid: 0,
        },
    ];

    assert_eq!(gene_cluster_ranges(&genes), vec![(0, 2), (2, 3)]);
    assert!(gene_cluster_ranges(&[]).is_empty());
}

#[test]
fn test_prepare_bam_output_rejects_same_path() {
    let path =
        std::env::temp_dir().join(format!("mfs_stitcher_same_bam_{}.bam", std::process::id()));
    let _ = fs::remove_file(&path);
    File::create(&path).unwrap();

    let error = prepare_bam_output(&path, &path).unwrap_err();
    assert!(error.to_string().contains("must be different"));

    let _ = fs::remove_file(path);
}
