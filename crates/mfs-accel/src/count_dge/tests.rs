use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{Header, Read as BamRead, Reader, Record, Writer};

use crate::fc_postprocess::aux_str;

use super::*;
use flate2::read::GzDecoder;
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::{Cigar, CigarString};
use std::fs::File;
use std::io::Read as _;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "mfs_accel_count_dge_{}_{}",
        name,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_count_dge_pe_end_to_end() {
    let dir = temp_dir("pe_e2e");
    let umi_bam = dir.join("umi.Aligned.out.bam");
    let exon_saf = dir.join("exon.saf");
    let intron_saf = dir.join("intron.saf");
    let gtf = dir.join("genes.gtf");
    let out_bam = dir.join("final.bam");
    let spec_path = dir.join("spec.json");

    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n",
    )
    .unwrap();
    fs::write(
        &exon_saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1\tchr1\t1\t100\t+\n",
    )
    .unwrap();
    fs::write(
        &intron_saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1__INTRON__\tchr1\t120\t300\t+\n",
    )
    .unwrap();

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut writer =
            Writer::from_path(&umi_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

        let add_pair =
            |writer: &mut Writer, qname: &[u8], pos1: i64, pos2: i64, cb: &str, ur: &str| {
                let mut r1 = Record::new();
                r1.set(
                    qname,
                    Some(&CigarString(vec![Cigar::Match(20)])),
                    b"ACGTACGTACGTACGTACGT",
                    &[30; 20],
                );
                r1.set_tid(0);
                r1.set_pos(pos1);
                r1.set_flags(99);
                r1.push_aux(b"CB", Aux::String(cb)).unwrap();
                r1.push_aux(b"UR", Aux::String(ur)).unwrap();
                writer.write(&r1).unwrap();

                let mut r2 = Record::new();
                r2.set(
                    qname,
                    Some(&CigarString(vec![Cigar::Match(20)])),
                    b"ACGTACGTACGTACGTACGT",
                    &[30; 20],
                );
                r2.set_tid(0);
                r2.set_pos(pos2);
                r2.set_flags(147);
                r2.push_aux(b"CB", Aux::String(cb)).unwrap();
                r2.push_aux(b"UR", Aux::String(ur)).unwrap();
                writer.write(&r2).unwrap();
            };

        // Exon pairs 1a & 1b (ACGT, count=2) and Exon pair 2 (ACGN, count=1 -> clusters to ACGT at ham_dist=1)
        add_pair(&mut writer, b"p1a", 10, 40, "A1", "ACGT");
        add_pair(&mut writer, b"p1b", 10, 40, "A1", "ACGT");
        add_pair(&mut writer, b"p2", 10, 40, "A1", "ACGN");
        // Intron pair (TTTT) on '+' strand intron
        add_pair(&mut writer, b"p3", 130, 180, "A1", "TTTT");
        let mut supplementary = Record::new();
        supplementary.set(
            b"p1a",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        supplementary.set_tid(0);
        supplementary.set_pos(125);
        supplementary.set_flags(99 | 0x800);
        writer.write(&supplementary).unwrap();
    }

    let spec = serde_json::json!({
        "inputs": [{"bam": umi_bam, "source_label": "UMI", "strand_mode": 1, "coverage_sample_fraction": 1.0}],
        "exon_saf": exon_saf,
        "intron_saf": intron_saf,
        "gtf": gtf,
        "out_dir": dir,
        "project": "proj",
        "barcodes": ["A1"],
        "genes": [["G1", "GeneOne"]],
        "ham_dist": 1,
        "count_introns": true,
        "collect_global_umis": false,
        "collect_coverage": true,
        "coverage_sample_seed": 42,
        "coverage_target_reads": 100,
        "read_count_unit": "read_pairs",
        "read_layout": "PE",
        "prefiltered_unused_bc_reads": 5,
        "out_bam": out_bam,
        "sort_out_bam": false,
        "threads": 1
    });
    fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

    run(CountDgeArgs { spec: spec_path }).unwrap();

    // Check read_stats.json
    let rs: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(dir.join("stats/proj.read_stats.json")).unwrap())
            .unwrap();
    assert_eq!(rs["read_stats"]["A1"]["Exon"], 3);
    assert_eq!(rs["read_stats"]["A1"]["Intron"], 1);
    assert_eq!(rs["read_stats"]["A1"]["UMI_Reads"], 4);
    assert_eq!(rs["read_stats"]["__NO_CB__"]["Unused BC"], 5);

    // Check cell_matrix_stats.json (2 exon UMIs clustered to 1, 1 intron UMI -> inex=2)
    let cms: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(dir.join("stats/proj.cell_matrix_stats.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(cms["umi"]["exon"]["A1"]["umis"], 1);
    assert_eq!(cms["umi"]["intron"]["A1"]["umis"], 1);
    assert_eq!(cms["umi"]["inex"]["A1"]["umis"], 2);
    assert_eq!(cms["read"]["exon"]["A1"]["umis"], 3);
    assert_eq!(cms["read"]["intron"]["A1"]["umis"], 1);

    // Check exon.umi matrix.mtx.gz contains 1 1 1
    let mut mtx = String::new();
    GzDecoder::new(File::open(dir.join("expression/proj.exon.umi/matrix.mtx.gz")).unwrap())
        .read_to_string(&mut mtx)
        .unwrap();
    assert!(mtx.lines().any(|l| l == "1 1 1"));

    // Check final BAM has GX/RE/GN/SR/UB on all 8 records (including both intron R1 and R2)
    let mut reader = Reader::from_path(&out_bam).unwrap();
    let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(recs.len(), 9);
    let supplementary = recs.iter().find(|r| r.is_supplementary()).unwrap();
    assert!(aux_str(supplementary, b"GX").is_none());
    let recs: Vec<_> = recs.iter().filter(|r| !r.is_supplementary()).collect();
    assert_eq!(aux_str(recs[0], b"GX"), Some("G1"));
    assert_eq!(aux_str(recs[0], b"RE"), Some("E"));
    assert_eq!(aux_str(recs[0], b"GN"), Some("GeneOne"));
    assert_eq!(aux_str(recs[0], b"SR"), Some("UMI"));
    assert_eq!(aux_str(recs[4], b"UB"), Some("ACGT"));
    assert_eq!(aux_str(recs[6], b"GX"), Some("G1"));
    assert_eq!(aux_str(recs[6], b"RE"), Some("N"));
    assert_eq!(aux_str(recs[7], b"GX"), Some("G1"));
    assert_eq!(aux_str(recs[7], b"RE"), Some("N"));

    // Four primary R1s contribute to the sampling denominator. The
    // supplementary record must affect neither the numerator nor denominator.
    let mut baseline = spec.clone();
    baseline["inputs"][0]["coverage_sample_fraction"] = serde_json::json!(0.5);
    baseline["coverage_target_reads"] = serde_json::json!(2);
    let comparison_spec = dir.join("compare.json");
    fs::write(&comparison_spec, serde_json::to_string(&baseline).unwrap()).unwrap();
    run(CountDgeArgs {
        spec: comparison_spec.clone(),
    })
    .unwrap();
    let stats_path = dir.join("stats/proj.read_stats.json");
    let expected = fs::read(&stats_path).unwrap();

    baseline["inputs"][0]["coverage_sample_fraction"] = serde_json::json!(1.0);
    baseline["defer_coverage_sampling"] = serde_json::json!(true);
    fs::write(&comparison_spec, serde_json::to_string(&baseline).unwrap()).unwrap();
    run(CountDgeArgs {
        spec: comparison_spec,
    })
    .unwrap();
    assert_eq!(fs::read(stats_path).unwrap(), expected);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_count_dge_multi_overlap_counts_first_gene() {
    let dir = temp_dir("multi_overlap");
    let umi_bam = dir.join("umi.Aligned.out.bam");
    let exon_saf = dir.join("exon.saf");
    let gtf = dir.join("genes.gtf");
    let out_bam = dir.join("final.bam");
    let spec_path = dir.join("spec.json");

    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n\
         chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"GeneTwo\";\n",
    )
    .unwrap();
    fs::write(
        &exon_saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1\tchr1\t1\t100\t+\nG2\tchr1\t1\t100\t+\n",
    )
    .unwrap();

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut writer =
            Writer::from_path(&umi_bam, &header, rust_htslib::bam::Format::Bam).unwrap();
        let mut r1 = Record::new();
        r1.set(
            b"p1",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r1.set_tid(0);
        r1.set_pos(10);
        r1.set_flags(99);
        r1.push_aux(b"CB", Aux::String("A1")).unwrap();
        r1.push_aux(b"UR", Aux::String("ACGT")).unwrap();
        writer.write(&r1).unwrap();

        let mut r2 = Record::new();
        r2.set(
            b"p1",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r2.set_tid(0);
        r2.set_pos(40);
        r2.set_flags(147);
        r2.push_aux(b"CB", Aux::String("A1")).unwrap();
        r2.push_aux(b"UR", Aux::String("ACGT")).unwrap();
        writer.write(&r2).unwrap();
    }

    let spec = serde_json::json!({
        "inputs": [{"bam": umi_bam, "source_label": "UMI", "strand_mode": 1, "coverage_sample_fraction": 1.0}],
        "exon_saf": exon_saf,
        "intron_saf": null,
        "gtf": gtf,
        "out_dir": dir,
        "project": "proj",
        "barcodes": ["A1"],
        "genes": [["G1", "GeneOne"], ["G2", "GeneTwo"]],
        "ham_dist": 1,
        "count_introns": false,
        "collect_global_umis": false,
        "collect_coverage": false,
        "coverage_sample_seed": 42,
        "coverage_target_reads": 100,
        "read_count_unit": "read_pairs",
        "read_layout": "PE",
        "allow_multi_overlap": true,
        "out_bam": out_bam,
        "sort_out_bam": false,
        "threads": 1
    });
    fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

    run(CountDgeArgs { spec: spec_path }).unwrap();

    let rs: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(dir.join("stats/proj.read_stats.json")).unwrap())
            .unwrap();
    assert_eq!(rs["read_stats"]["A1"]["Exon"], 1);

    let cms: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(dir.join("stats/proj.cell_matrix_stats.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(cms["umi"]["exon"]["A1"]["umis"], 1);
    assert_eq!(cms["read"]["exon"]["A1"]["umis"], 1);

    let mut mtx = String::new();
    GzDecoder::new(File::open(dir.join("expression/proj.exon.umi/matrix.mtx.gz")).unwrap())
        .read_to_string(&mut mtx)
        .unwrap();
    assert!(mtx.lines().any(|l| l == "1 1 1"));

    let mut reader = Reader::from_path(&out_bam).unwrap();
    let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(recs.len(), 2);
    for rec in &recs {
        assert_eq!(aux_str(rec, b"XT"), Some("G1,G2"));
        assert!(matches!(rec.aux(b"XN"), Ok(Aux::I32(2))));
        assert_eq!(aux_str(rec, b"GX"), Some("G1"));
        assert_eq!(aux_str(rec, b"GN"), Some("GeneOne"));
        assert_eq!(aux_str(rec, b"RE"), Some("E"));
        assert_eq!(aux_str(rec, b"UB"), Some("ACGT"));
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_count_dge_ignores_empty_ur_for_umi_counts() {
    let dir = temp_dir("empty_ur");
    let umi_bam = dir.join("umi.Aligned.out.bam");
    let exon_saf = dir.join("exon.saf");
    let gtf = dir.join("genes.gtf");
    let spec_path = dir.join("spec.json");

    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n",
    )
    .unwrap();
    fs::write(
        &exon_saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1\tchr1\t1\t100\t+\n",
    )
    .unwrap();

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut writer =
            Writer::from_path(&umi_bam, &header, rust_htslib::bam::Format::Bam).unwrap();
        let mut r1 = Record::new();
        r1.set(
            b"p_empty_ur",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r1.set_tid(0);
        r1.set_pos(10);
        r1.set_flags(99);
        r1.push_aux(b"CB", Aux::String("A1")).unwrap();
        r1.push_aux(b"UR", Aux::String("")).unwrap();
        writer.write(&r1).unwrap();

        let mut r2 = Record::new();
        r2.set(
            b"p_empty_ur",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r2.set_tid(0);
        r2.set_pos(40);
        r2.set_flags(147);
        r2.push_aux(b"CB", Aux::String("A1")).unwrap();
        r2.push_aux(b"UR", Aux::String("")).unwrap();
        writer.write(&r2).unwrap();
    }

    let spec = serde_json::json!({
        "inputs": [{"bam": umi_bam, "source_label": "UMI", "strand_mode": 1, "coverage_sample_fraction": 1.0}],
        "exon_saf": exon_saf,
        "intron_saf": null,
        "gtf": gtf,
        "out_dir": dir,
        "project": "proj",
        "barcodes": ["A1"],
        "genes": [["G1", "GeneOne"]],
        "ham_dist": 1,
        "count_introns": false,
        "collect_global_umis": true,
        "collect_coverage": false,
        "coverage_sample_seed": 42,
        "coverage_target_reads": 100,
        "read_count_unit": "read_pairs",
        "read_layout": "PE",
        "out_bam": null,
        "sort_out_bam": false,
        "threads": 1
    });
    fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

    run(CountDgeArgs { spec: spec_path }).unwrap();

    let cms: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(dir.join("stats/proj.cell_matrix_stats.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(cms["read"]["exon"]["A1"]["umis"], 1);
    assert!(cms["umi"]["exon"].get("A1").is_none());

    let sat: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(dir.join("stats/proj.saturation_dist.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(sat, serde_json::json!({}));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_count_dge_counts_r2_only_mapped_exon_and_intron() {
    let dir = temp_dir("r2_only_mapped");
    let umi_bam = dir.join("umi.Aligned.out.bam");
    let exon_saf = dir.join("exon.saf");
    let intron_saf = dir.join("intron.saf");
    let gtf = dir.join("genes.gtf");
    let out_bam = dir.join("final.bam");
    let spec_path = dir.join("spec.json");

    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n",
    )
    .unwrap();
    fs::write(
        &exon_saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1\tchr1\t1\t100\t+\n",
    )
    .unwrap();
    fs::write(
        &intron_saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1__INTRON__\tchr1\t120\t300\t+\n",
    )
    .unwrap();

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut writer =
            Writer::from_path(&umi_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

        let add_r2_only = |writer: &mut Writer, qname: &[u8], pos: i64, ur: &str| {
            let mut r1 = Record::new();
            r1.set(qname, None, b"ACGTACGTACGTACGTACGT", &[30; 20]);
            r1.set_tid(0);
            r1.set_pos(pos);
            r1.set_flags(101); // 0x1 | 0x4 | 0x20 | 0x40
            r1.push_aux(b"CB", Aux::String("A1")).unwrap();
            r1.push_aux(b"UR", Aux::String(ur)).unwrap();
            writer.write(&r1).unwrap();

            let mut r2 = Record::new();
            r2.set(
                qname,
                Some(&CigarString(vec![Cigar::Match(20)])),
                b"ACGTACGTACGTACGTACGT",
                &[30; 20],
            );
            r2.set_tid(0);
            r2.set_pos(pos);
            r2.set_flags(153); // 0x1 | 0x8 | 0x10 | 0x80
            r2.push_aux(b"CB", Aux::String("A1")).unwrap();
            r2.push_aux(b"UR", Aux::String(ur)).unwrap();
            writer.write(&r2).unwrap();
        };

        add_r2_only(&mut writer, b"r2_exon", 20, "AAAA");
        add_r2_only(&mut writer, b"r2_intron", 140, "CCCC");

        for (flags, ur) in [(77, "GGGG"), (141, "GGGG")] {
            let mut rec = Record::new();
            rec.set(b"both_unmapped", None, b"ACGTACGTACGTACGTACGT", &[30; 20]);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_flags(flags);
            rec.push_aux(b"CB", Aux::String("A1")).unwrap();
            rec.push_aux(b"UR", Aux::String(ur)).unwrap();
            writer.write(&rec).unwrap();
        }
    }

    let spec = serde_json::json!({
        "inputs": [{"bam": umi_bam, "source_label": "UMI", "strand_mode": 1, "coverage_sample_fraction": 1.0}],
        "exon_saf": exon_saf,
        "intron_saf": intron_saf,
        "gtf": gtf,
        "out_dir": dir,
        "project": "proj",
        "barcodes": ["A1"],
        "genes": [["G1", "GeneOne"]],
        "ham_dist": 1,
        "count_introns": true,
        "collect_global_umis": false,
        "collect_coverage": true,
        "coverage_sample_seed": 42,
        "coverage_target_reads": 100,
        "read_count_unit": "read_pairs",
        "read_layout": "PE",
        "out_bam": out_bam,
        "sort_out_bam": false,
        "threads": 1
    });
    fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

    run(CountDgeArgs { spec: spec_path }).unwrap();

    let rs: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(dir.join("stats/proj.read_stats.json")).unwrap())
            .unwrap();
    assert_eq!(rs["read_stats"]["A1"]["Exon"], 1);
    assert_eq!(rs["read_stats"]["A1"]["Intron"], 1);
    assert_eq!(rs["read_stats"]["A1"]["Unmapped"], 1);
    assert_eq!(rs["read_stats"]["A1"]["UMI_Reads"], 3);

    let cms: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(dir.join("stats/proj.cell_matrix_stats.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(cms["read"]["exon"]["A1"]["umis"], 1);
    assert_eq!(cms["read"]["intron"]["A1"]["umis"], 1);
    assert_eq!(cms["read"]["inex"]["A1"]["umis"], 2);
    assert_eq!(cms["umi"]["exon"]["A1"]["umis"], 1);
    assert_eq!(cms["umi"]["intron"]["A1"]["umis"], 1);
    assert_eq!(cms["umi"]["inex"]["A1"]["umis"], 2);

    assert_eq!(rs["coverage_umi_reads"], 0);

    let mut reader = Reader::from_path(&out_bam).unwrap();
    let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(recs.len(), 6);
    for rec in &recs[0..2] {
        assert_eq!(aux_str(rec, b"GX"), Some("G1"));
        assert_eq!(aux_str(rec, b"RE"), Some("E"));
        assert_eq!(aux_str(rec, b"GN"), Some("GeneOne"));
        assert_eq!(aux_str(rec, b"UB"), Some("AAAA"));
    }
    for rec in &recs[2..4] {
        assert_eq!(aux_str(rec, b"GX"), Some("G1"));
        assert_eq!(aux_str(rec, b"RE"), Some("N"));
        assert_eq!(aux_str(rec, b"GN"), Some("GeneOne"));
        assert_eq!(aux_str(rec, b"UB"), Some("CCCC"));
    }
    for rec in &recs[4..6] {
        assert_eq!(aux_str(rec, b"XS"), Some("Unassigned_Unmapped"));
        assert_eq!(aux_str(rec, b"GX"), None);
        assert_eq!(aux_str(rec, b"RE"), None);
        assert_eq!(aux_str(rec, b"UB"), None);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bucketed_bam_writer_routes_contigs_and_unmapped_in_order() {
    use super::bam_output::{build_tid_to_bucket, BucketedBamWriter};
    use super::writeback::BamRecordSink;

    let dir = temp_dir("bucketed_bam_writer");
    let mut header = Header::new();
    for (name, len) in [("chr1", 1000), ("chr2", 1000), ("chr3", 1000)] {
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", name)
                .push_tag(b"LN", len),
        );
    }
    let (tid_to_bucket, num_mapped) = build_tid_to_bucket(&header);
    assert_eq!(tid_to_bucket.len(), 3);
    assert!((1..=24).contains(&num_mapped));
    assert!(tid_to_bucket.windows(2).all(|w| w[0] <= w[1]));

    let mut writer = BucketedBamWriter::new(dir.clone(), header, tid_to_bucket.clone(), num_mapped);
    for (qname, tid, pos, flags) in [
        (b"r_chr3".as_slice(), 2i32, 10i64, 99u16),
        (b"r_unplaced".as_slice(), -1i32, -1i64, 77u16),
        (b"r_chr1".as_slice(), 0i32, 20i64, 99u16),
    ] {
        let mut rec = Record::new();
        let cigar = (tid >= 0).then(|| CigarString(vec![Cigar::Match(20)]));
        rec.set(qname, cigar.as_ref(), b"ACGTACGTACGTACGTACGT", &[30; 20]);
        rec.set_tid(tid);
        rec.set_pos(pos);
        rec.set_flags(flags);
        writer.write_record(&rec).unwrap();
    }

    let buckets = writer.finish();
    // chr2 had no records so it must not create a file.
    assert_eq!(buckets.len(), 3);
    assert_eq!(buckets[0].0, tid_to_bucket[0]);
    assert_eq!(buckets[1].0, tid_to_bucket[2]);
    assert_eq!(buckets[2].0, num_mapped);
    for (_idx, path, count) in &buckets {
        assert_eq!(*count, 1);
        assert!(path.is_file());
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn distant_mates_and_orphans_are_emitted_in_order() {
    let dir = temp_dir("distant");
    let path = dir.join("distant.bam");
    let mut h = Header::new();
    h.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    let mut w = Writer::from_path(&path, &h, rust_htslib::bam::Format::Bam).unwrap();
    for (name, flag) in [
        ("a", 77u16),
        ("b", 77),
        ("c", 77),
        ("a", 141),
        ("d", 77),
        ("b", 141),
    ] {
        let mut rec = Record::new();
        rec.set(name.as_bytes(), None, b"ACGT", &[30; 4]);
        rec.set_flags(flag);
        rec.set_tid(-1);
        rec.set_pos(-1);
        w.write(&rec).unwrap();
    }
    drop(w);
    let mut seen = Vec::new();
    fragment::for_each_fragment(&path, 2, true, false, |records| {
        seen.push((records[0].qname()[0], records.len()));
        Ok(())
    })
    .unwrap();
    assert_eq!(seen, vec![(b'a', 2), (b'b', 2), (b'c', 1), (b'd', 1)]);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn test_count_dge_clears_stale_gene_tags_on_unassigned_reads() {
    let dir = temp_dir("stale_tags");
    let umi_bam = dir.join("umi.Aligned.out.bam");
    let exon_saf = dir.join("exon.saf");
    let gtf = dir.join("genes.gtf");
    let out_bam = dir.join("final.bam");
    let spec_path = dir.join("spec.json");

    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n",
    )
    .unwrap();
    fs::write(
        &exon_saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1\tchr1\t1\t100\t+\n",
    )
    .unwrap();

    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut writer =
            Writer::from_path(&umi_bam, &header, rust_htslib::bam::Format::Bam).unwrap();
        let write_pair = |writer: &mut Writer, qname: &[u8], pos: i64, stale: bool| {
            for (flags, p) in [(99u16, pos), (147u16, pos + 20)] {
                let mut rec = Record::new();
                rec.set(
                    qname,
                    Some(&CigarString(vec![Cigar::Match(20)])),
                    b"ACGTACGTACGTACGTACGT",
                    &[30; 20],
                );
                rec.set_tid(0);
                rec.set_pos(p);
                rec.set_flags(flags);
                rec.push_aux(b"CB", Aux::String("A1")).unwrap();
                rec.push_aux(b"UR", Aux::String("ACGT")).unwrap();
                if stale {
                    rec.push_aux(b"GX", Aux::String("G1")).unwrap();
                    rec.push_aux(b"GN", Aux::String("GeneOne")).unwrap();
                    rec.push_aux(b"XT", Aux::String("G1")).unwrap();
                    rec.push_aux(b"XN", Aux::I32(1)).unwrap();
                    rec.push_aux(b"RE", Aux::String("E")).unwrap();
                    rec.push_aux(b"UB", Aux::String("ACGT")).unwrap();
                }
                writer.write(&rec).unwrap();
            }
        };
        write_pair(&mut writer, b"exon_ok", 10, false);
        write_pair(&mut writer, b"intergenic_stale", 500, true);
    }

    let spec = serde_json::json!({
        "inputs": [{"bam": umi_bam, "source_label": "UMI", "strand_mode": 1, "coverage_sample_fraction": 1.0}],
        "exon_saf": exon_saf,
        "intron_saf": null,
        "gtf": gtf,
        "out_dir": dir,
        "project": "proj",
        "barcodes": ["A1"],
        "genes": [["G1", "GeneOne"]],
        "ham_dist": 1,
        "count_introns": false,
        "collect_global_umis": false,
        "collect_coverage": false,
        "coverage_sample_seed": 42,
        "coverage_target_reads": 100,
        "read_count_unit": "read_pairs",
        "read_layout": "PE",
        "out_bam": out_bam,
        "sort_out_bam": false,
        "threads": 1
    });
    fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

    run(CountDgeArgs { spec: spec_path }).unwrap();

    let cms: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(dir.join("stats/proj.cell_matrix_stats.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(cms["read"]["exon"]["A1"]["umis"], 1);

    let mut reader = Reader::from_path(&out_bam).unwrap();
    let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(recs.len(), 4);
    for rec in &recs[0..2] {
        assert_eq!(aux_str(rec, b"GX"), Some("G1"));
        assert_eq!(aux_str(rec, b"RE"), Some("E"));
        assert_eq!(aux_str(rec, b"UB"), Some("ACGT"));
    }
    for rec in &recs[2..4] {
        assert_eq!(aux_str(rec, b"XS"), Some("Unassigned_NoFeatures"));
        assert_eq!(aux_str(rec, b"RE"), Some("I"));
        assert_eq!(aux_str(rec, b"GX"), None);
        assert_eq!(aux_str(rec, b"GN"), None);
        assert_eq!(aux_str(rec, b"XT"), None);
        assert!(rec.aux(b"XN").is_err());
        assert_eq!(aux_str(rec, b"UB"), None);
    }

    let _ = fs::remove_dir_all(&dir);
}
