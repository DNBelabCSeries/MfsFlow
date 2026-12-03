use std::path::Path;

use super::*;

#[test]
fn test_cluster_umis_handles_n_and_deterministic_order() {
    let mut counts = FxHashMap::default();
    counts.insert(UmiKey::from_bytes(b"ACGT"), 10);
    counts.insert(UmiKey::from_bytes(b"ACGN"), 2);
    counts.insert(UmiKey::from_bytes(b"TTTT"), 5);
    let mapping = cluster_umis(&counts, 1);
    assert_eq!(mapping[&UmiKey::from_bytes(b"ACGN")].as_slice(), b"ACGT");
    assert_eq!(mapping[&UmiKey::from_bytes(b"TTTT")].as_slice(), b"TTTT");
}

#[test]
fn test_partition_contiguous_references_preserves_order() {
    let tids = vec![(0, 500), (1, 500), (2, 100), (3, 100), (4, 100)];
    let slices = partition_contiguous_tids(&tids, 3);
    let flattened: Vec<u32> = slices.iter().flatten().copied().collect();
    assert_eq!(flattened, vec![0, 1, 2, 3, 4]);
    assert_eq!(slices.len(), 3);
}

#[test]
fn test_build_ub_slice_paths_isolates_concurrent_same_sample_jobs() {
    let tmp_root = std::env::temp_dir().join(format!("mfs_dge_slice_iso_{}", unique_run_token()));
    fs::create_dir_all(&tmp_root).unwrap();

    let out_a = Path::new("/out_a/sample.ub.bam");
    let out_b = Path::new("/out_b/sample.ub.bam");

    let (dir_a, slices_a, token_a) = build_ub_slice_paths(&tmp_root, out_a, 2);
    let (dir_b, slices_b, token_b) = build_ub_slice_paths(&tmp_root, out_b, 2);

    assert_ne!(token_a, token_b);
    assert_ne!(dir_a, dir_b);
    assert_ne!(slices_a, slices_b);

    fs::create_dir_all(&dir_a).unwrap();
    fs::create_dir_all(&dir_b).unwrap();
    for p in slices_a.iter().chain(slices_b.iter()) {
        fs::write(p, b"bam-slice").unwrap();
    }

    // Cleaning up job A must not remove job B's slices.
    fs::remove_dir_all(&dir_a).unwrap();
    for p in &slices_b {
        assert!(p.exists(), "expected {} to remain intact", p.display());
    }

    let _ = fs::remove_dir_all(&tmp_root);
}
