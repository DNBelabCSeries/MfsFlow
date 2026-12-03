use std::fs::{self, File};

use crate::interval::Interval;

use super::*;

#[test]
fn test_parse_portion_string() {
    let s = "[11869,12009] | [12058,12178]";
    let set = parse_portion_interval_string(s);
    assert_eq!(set.intervals.len(), 2);
    assert_eq!(set.intervals[0], Interval::new(11869, 12009));
    assert_eq!(set.intervals[1], Interval::new(12058, 12178));
    assert_eq!(format_interval_set_to_string(&set), s);
}

#[test]
fn test_sweep_line_discretization() {
    // T1: 100..200
    // T2: 150..250
    let mut d = HashMap::new();
    d.insert(
        "T1".to_string(),
        IntervalSet::from_intervals(vec![Interval::new(100, 200)]),
    );
    d.insert(
        "T2".to_string(),
        IntervalSet::from_intervals(vec![Interval::new(150, 250)]),
    );

    let entries = create_interval_entries_sweep_line(&d);
    assert_eq!(entries.len(), 3);

    let t1_only = entries
        .iter()
        .find(|e| e.transcripts.len() == 1 && e.transcripts.contains("T1"))
        .unwrap();
    assert_eq!(t1_only.intervals.intervals, vec![Interval::new(100, 149)]);

    let both = entries.iter().find(|e| e.transcripts.len() == 2).unwrap();
    assert_eq!(both.intervals.intervals, vec![Interval::new(150, 200)]);

    let t2_only = entries
        .iter()
        .find(|e| e.transcripts.len() == 1 && e.transcripts.contains("T2"))
        .unwrap();
    assert_eq!(t2_only.intervals.intervals, vec![Interval::new(201, 250)]);
}

#[test]
fn test_index_roundtrip_preserves_bam_coordinates() {
    let path = std::env::temp_dir().join(format!(
        "mfs_stitcher_index_roundtrip_{}.json.gz",
        std::process::id()
    ));
    let _ = fs::remove_file(&path);

    let mut map = GeneIsoformMap::new();
    let mut transcripts = HashSet::new();
    transcripts.insert("TX1".to_string());
    map.insert(
        "GENE1".to_string(),
        vec![AnnotatedIntervalEntry {
            intervals: IntervalSet::from_intervals(vec![Interval::new(99, 198)]),
            transcripts,
        }],
    );

    dump_isoform_json(&map, &path).unwrap();
    let loaded = load_isoform_json_with_kind(&path, IndexKind::Exon).unwrap();
    assert_eq!(
        loaded["GENE1"][0].intervals.intervals,
        vec![Interval::new(99, 198)]
    );
    assert!(loaded["GENE1"][0].transcripts.contains("TX1"));

    let _ = fs::remove_file(path);
}

#[test]
fn test_legacy_index_coordinates_are_converted_by_kind() {
    let exon_path = std::env::temp_dir().join(format!(
        "mfs_stitcher_legacy_exon_{}.json",
        std::process::id()
    ));
    let refskip_path = std::env::temp_dir().join(format!(
        "mfs_stitcher_legacy_refskip_{}.json",
        std::process::id()
    ));
    let _ = fs::remove_file(&exon_path);
    let _ = fs::remove_file(&refskip_path);

    let raw_exon = serde_json::json!({"GENE1": {"[100,199]": "TX1"}});
    serde_json::to_writer(File::create(&exon_path).unwrap(), &raw_exon).unwrap();
    let exon = load_isoform_json_with_kind(&exon_path, IndexKind::Exon).unwrap();
    assert_eq!(
        exon["GENE1"][0].intervals.intervals,
        vec![Interval::new(99, 198)]
    );

    let raw_refskip = serde_json::json!({"GENE1": {"[199,300]": "TX1"}});
    serde_json::to_writer(File::create(&refskip_path).unwrap(), &raw_refskip).unwrap();
    let refskip = load_isoform_json_with_kind(&refskip_path, IndexKind::RefSkip).unwrap();
    assert_eq!(
        refskip["GENE1"][0].intervals.intervals,
        vec![Interval::new(199, 298)]
    );

    let _ = fs::remove_file(exon_path);
    let _ = fs::remove_file(refskip_path);
}
