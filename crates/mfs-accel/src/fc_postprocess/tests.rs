use rust_htslib::bam::record::{Aux, Cigar};

use rust_htslib::bam::Record;

use super::record::choose_assignment_from_xt;
use super::*;
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::CigarString;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("mfs_accel_test_{}_{}", name, std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_gene_body_projection_strand_orientation() {
    let dir = temp_dir("cov_strand");
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"plus\"; transcript_id \"plus_t1\"; gene_name \"plus\";\n\
         chr1\tT\texon\t1\t100\t.\t-\t.\tgene_id \"minus\"; transcript_id \"minus_t1\"; gene_name \"minus\";\n",
    )
    .unwrap();

    let (gene_map, models) = load_gtf_data(&gtf, true).unwrap();
    assert_eq!(gene_map.get("plus").map(String::as_str), Some("plus"));

    let plus = models.models.iter().find(|m| m.gene_id == "plus").unwrap();
    let minus = models.models.iter().find(|m| m.gene_id == "minus").unwrap();

    let (ov_p, bins_p) = project_blocks_to_gene_body(plus, &[(1, 11)]);
    let (ov_m, bins_m) = project_blocks_to_gene_body(minus, &[(91, 101)]);
    assert_eq!(ov_p, 10);
    assert_eq!(ov_m, 10);
    assert!(bins_p[..10].iter().all(|&v| (v - 1.0).abs() < 1e-9));
    assert!(bins_m[..10].iter().all(|&v| (v - 1.0).abs() < 1e-9));
    assert!((bins_p[10] - 0.0).abs() < 1e-9);
    assert!((bins_m[10] - 0.0).abs() < 1e-9);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_intron_assignment_and_ambiguity() {
    let dir = temp_dir("intron_saf");
    let saf = dir.join("introns.saf");
    fs::write(
        &saf,
        "GeneID\tChr\tStart\tEnd\tStrand\n\
         geneA__INTRON__\tchr1\t121\t149\t+\n\
         geneA__INTRON__\tchr1\t121\t149\t+\n\
         geneB__INTRON__\tchr1\t200\t230\t-\n",
    )
    .unwrap();

    let index = load_saf_interval_index(&saf).unwrap();
    assert_eq!(
        best_intron_assignment("chr1", &[(124, 130)], 0, false, &index),
        (Some("geneA".to_string()), "Intron")
    );
    assert_eq!(
        best_intron_assignment("chr1", &[(124, 130)], 1, true, &index),
        (None, "Intergenic")
    );
    let _ = fs::remove_dir_all(&dir);
}

fn append_raw_xt_tag(record: &mut Record, val: &str) {
    let mut nul_val = val.as_bytes().to_vec();
    nul_val.push(0);
    let rc = unsafe {
        rust_htslib::htslib::bam_aux_append(
            record.inner_mut(),
            c"XT".as_ptr(),
            b'Z' as std::os::raw::c_char,
            nul_val.len() as std::os::raw::c_int,
            nul_val.as_ptr(),
        )
    };
    assert_eq!(rc, 0);
}

#[test]
fn test_choose_assignment_from_xt_prefers_exon_across_multiple_tags() {
    // Case 1: Intron XT precedes Exon XT -> must choose Exon (G2)
    let mut r1 = Record::new();
    r1.set(
        b"q_multi_1",
        Some(&CigarString(vec![Cigar::Match(10)])),
        b"ACGTACGTAC",
        &[30; 10],
    );
    append_raw_xt_tag(&mut r1, "G1__INTRON__");
    append_raw_xt_tag(&mut r1, "G2");
    assert_eq!(
        choose_assignment_from_xt(&r1),
        (Some("G2".to_string()), Some("E"), Some("Exon"))
    );

    // Case 2: Empty XT precedes Exon XT -> must choose Exon (G2)
    let mut r2 = Record::new();
    r2.set(
        b"q_multi_2",
        Some(&CigarString(vec![Cigar::Match(10)])),
        b"ACGTACGTAC",
        &[30; 10],
    );
    append_raw_xt_tag(&mut r2, "");
    append_raw_xt_tag(&mut r2, "G2");
    assert_eq!(
        choose_assignment_from_xt(&r2),
        (Some("G2".to_string()), Some("E"), Some("Exon"))
    );

    // Case 3: Only Intron XT -> must choose Intron (G1)
    let mut r3 = Record::new();
    r3.set(
        b"q_multi_3",
        Some(&CigarString(vec![Cigar::Match(10)])),
        b"ACGTACGTAC",
        &[30; 10],
    );
    append_raw_xt_tag(&mut r3, "G1__INTRON__");
    assert_eq!(
        choose_assignment_from_xt(&r3),
        (Some("G1".to_string()), Some("N"), Some("Intron"))
    );
}

#[test]
fn test_load_gtf_data_reads_concatenated_multi_member_gz() {
    use flate2::write::GzEncoder;
    use flate2::Compression;

    let dir = temp_dir("multi_gz_gtf");
    let gtf_gz = dir.join("multi.gtf.gz");
    let part1 = "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n";
    let part2 = "chr1\tT\texon\t201\t300\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"GeneTwo\";\n";

    let mut raw_bytes = Vec::new();
    for chunk in [part1, part2] {
        let mut enc = GzEncoder::new(Vec::new(), Compression::default());
        std::io::Write::write_all(&mut enc, chunk.as_bytes()).unwrap();
        raw_bytes.extend_from_slice(&enc.finish().unwrap());
    }
    fs::write(&gtf_gz, raw_bytes).unwrap();

    let (gene_map, models) = load_gtf_data(&gtf_gz, true).unwrap();
    assert_eq!(gene_map.get("G1").map(String::as_str), Some("GeneOne"));
    assert_eq!(gene_map.get("G2").map(String::as_str), Some("GeneTwo"));
    assert_eq!(models.models.len(), 2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_repeated_transcript_id_uses_one_chromosome() {
    let dir = temp_dir("cross_chromosome_gtf");
    let gtf = dir.join("genes.gtf");
    fs::write(
        &gtf,
        concat!(
            "chr2\tT\texon\t200\t319\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
            "chr1\tT\texon\t1\t120\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        ),
    )
    .unwrap();
    let (names, coverage) = load_gtf_data(&gtf, true).unwrap();
    assert_eq!(names.len(), 1);
    assert_eq!(coverage.models.len(), 1);
    assert_eq!(coverage.models[0].length, 120);
    assert_eq!(coverage.models[0].strand, "-");
    assert_eq!(coverage.index.len(), 1);
    assert!(coverage.index.contains_key(&("chr2".to_string(), 0)));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_choose_assignment_from_xt_splits_multi_overlap_lists() {
    let mut r1 = Record::new();
    r1.set(
        b"q_mo_1",
        Some(&CigarString(vec![Cigar::Match(10)])),
        b"ACGTACGTAC",
        &[30; 10],
    );
    append_raw_xt_tag(&mut r1, "G1,G2");
    assert_eq!(
        choose_assignment_from_xt(&r1),
        (Some("G1".to_string()), Some("E"), Some("Exon"))
    );

    let mut r2 = Record::new();
    r2.set(
        b"q_mo_2",
        Some(&CigarString(vec![Cigar::Match(10)])),
        b"ACGTACGTAC",
        &[30; 10],
    );
    append_raw_xt_tag(&mut r2, "G1__INTRON__1,G2__INTRON__2");
    assert_eq!(
        choose_assignment_from_xt(&r2),
        (Some("G1".to_string()), Some("N"), Some("Intron"))
    );

    let mut r3 = Record::new();
    r3.set(
        b"q_mo_3",
        Some(&CigarString(vec![Cigar::Match(10)])),
        b"ACGTACGTAC",
        &[30; 10],
    );
    append_raw_xt_tag(&mut r3, "G1__INTRON__1,G2");
    assert_eq!(
        choose_assignment_from_xt(&r3),
        (Some("G2".to_string()), Some("E"), Some("Exon"))
    );
}

#[test]
fn test_load_gtf_data_respects_attribute_key_boundaries() {
    let dir = temp_dir("gtf_attr_boundaries");
    let gtf = dir.join("attrs.gtf");
    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tref_gene_id \"WRONG_ID\"; gene_id \"REAL_ID\"; ref_gene_name \"WRONG_NAME\"; gene_name_source \"havana\";\n\
         chr1\tT\texon\t200\t300\t.\t+\t.\tnote \"text \\\"; gene_id FAKE;\"; gene_id=G2; ref_gene_name \"WRONG2\"; gene_name \"alpha; beta\";\n",
    )
    .unwrap();

    let (gene_map, _models) = load_gtf_data(&gtf, false).unwrap();
    assert_eq!(gene_map.get("REAL_ID").map(String::as_str), Some("REAL_ID"));
    assert_eq!(gene_map.get("G2").map(String::as_str), Some("alpha; beta"));
    assert!(!gene_map.contains_key("FAKE"));
    assert!(!gene_map.contains_key("WRONG_ID"));

    let _ = fs::remove_dir_all(&dir);
}

mod bam;
