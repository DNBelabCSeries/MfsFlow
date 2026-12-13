use std::path::Path;

use super::*;

#[test]
fn test_cluster_umis_handles_n_and_deterministic_order() {
    let mut counts = FxHashMap::default();
    counts.insert(UmiKey::from_bytes(b"ACGT"), 10);
    counts.insert(UmiKey::from_bytes(b"ACGN"), 2);
    counts.insert(UmiKey::from_bytes(b"TTTT"), 5);
    let mapping = cluster_umis(&counts, 1);
    assert_eq!(mapping[&UmiKey::from_bytes(b"ACGN")].to_bytes(), b"ACGT");
    assert_eq!(mapping[&UmiKey::from_bytes(b"TTTT")].to_bytes(), b"TTTT");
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

#[test]
fn test_count_indexed_bam_includes_unplaced_r1_with_mapped_mate() {
    use rayon::ThreadPoolBuilder;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::record::{Aux, Cigar, CigarString};
    use rust_htslib::bam::{index, Header, Record, Writer};
    use std::fs;
    use std::path::PathBuf;

    let dir = std::env::temp_dir().join(format!("mfs_dge_unplaced_{}", unique_run_token()));
    fs::create_dir_all(&dir).unwrap();
    let bam_path = dir.join("sorted.bam");

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"HD")
            .push_tag(b"VN", "1.6")
            .push_tag(b"SO", "coordinate"),
    );
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut writer =
            Writer::from_path(&bam_path, &header, rust_htslib::bam::Format::Bam).unwrap();

        let mut mapped_r1 = Record::new();
        mapped_r1.set(
            b"mapped_exon",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        mapped_r1.set_tid(0);
        mapped_r1.set_pos(10);
        mapped_r1.set_flags(99);
        mapped_r1.push_aux(b"CB", Aux::String("A1")).unwrap();
        mapped_r1.push_aux(b"GX", Aux::String("G1")).unwrap();
        mapped_r1.push_aux(b"RE", Aux::String("E")).unwrap();
        mapped_r1.push_aux(b"UR", Aux::String("ACGT")).unwrap();
        writer.write(&mapped_r1).unwrap();

        let write_unplaced = |writer: &mut Writer, qname: &[u8], flags: u16, re: &str, ur: &str| {
            let mut rec = Record::new();
            rec.set(qname, None, b"ACGTACGTACGTACGTACGT", &[30; 20]);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_flags(flags);
            rec.push_aux(b"CB", Aux::String("A1")).unwrap();
            rec.push_aux(b"GX", Aux::String("G1")).unwrap();
            rec.push_aux(b"RE", Aux::String(re)).unwrap();
            rec.push_aux(b"UR", Aux::String(ur)).unwrap();
            writer.write(&rec).unwrap();
        };

        write_unplaced(&mut writer, b"unplaced_exon", 101, "E", "AACC");
        write_unplaced(&mut writer, b"unplaced_intron", 101, "N", "CGTA");
        write_unplaced(&mut writer, b"both_unmapped", 77, "E", "GGGG");
    }
    index::build(&bam_path, None, index::Type::Bai, 1).unwrap();

    let mut bc_to_idx = FxHashMap::default();
    bc_to_idx.insert("A1".to_string(), 0);
    let mut gene_to_idx = FxHashMap::default();
    gene_to_idx.insert("G1".to_string(), 0);

    let spec = DgeSpec {
        input_bam: bam_path,
        out_dir: dir.clone(),
        project: "proj".to_string(),
        barcodes: vec!["A1".to_string()],
        genes: vec![["G1".to_string(), "Gene1".to_string()]],
        ham_dist: 0,
        count_introns: true,
        collect_global_umis: true,
        read_count_unit: "read_pairs".to_string(),
        out_ub_bam: None::<PathBuf>,
        samtools_exec: "samtools".to_string(),
        tmp_root: None,
        threads: 1,
    };
    let pool = ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let counts = pass1::count_indexed_bam(&spec, &pool, 1, &bc_to_idx, &gene_to_idx).unwrap();

    assert_eq!(counts.read_exon[&0][&0], 2);
    assert_eq!(counts.read_intron[&0][&0], 1);
    assert_eq!(counts.read_inex[&0][&0], 3);

    let bc_data = &counts.per_bc_pass1[&0];
    assert_eq!(bc_data.umi_exon[&0].len(), 2);
    assert!(bc_data.umi_exon[&0].contains_key(&UmiKey::from_bytes(b"ACGT")));
    assert!(bc_data.umi_exon[&0].contains_key(&UmiKey::from_bytes(b"AACC")));
    assert_eq!(bc_data.umi_intron[&0].len(), 1);
    assert!(bc_data.umi_intron[&0].contains_key(&UmiKey::from_bytes(b"CGTA")));
    assert_eq!(bc_data.global_umis.len(), 3);
    assert!(!bc_data
        .global_umis
        .contains_key(&UmiKey::from_bytes(b"GGGG")));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn compact_keys_preserve_length_ties_and_nonstandard_bases() {
    for seq in [
        b"".as_slice(),
        b"A",
        b"AA",
        b"ACGNT",
        b"ACGNTACGNTACGNTACGNTA",
        b"ACGNTACGNTACGNTACGNTAA",
        b"aXG",
    ] {
        assert_eq!(UmiKey::from_bytes(seq).to_bytes(), seq);
    }
    let mut counts = FxHashMap::default();
    for seq in [b"ANT".as_slice(), b"ATT", b"AN", b"ACG"] {
        counts.insert(UmiKey::from_bytes(seq), if seq == b"ACG" { 1 } else { 2 });
    }
    let map = cluster_umis(&counts, 1);
    assert_eq!(map[&UmiKey::from_bytes(b"ATT")].to_bytes(), b"ANT");
    assert_eq!(map[&UmiKey::from_bytes(b"AN")].to_bytes(), b"AN");
    assert_eq!(
        cluster_umis(&counts, 2)[&UmiKey::from_bytes(b"ATT")].to_bytes(),
        b"ANT"
    );
}
