use super::*;

#[test]
fn test_fc_postprocess_bam_end_to_end() {
    let dir = temp_dir("e2e");
    let gtf = dir.join("genes.gtf");
    let saf = dir.join("introns.saf");
    let in_bam = dir.join("in.bam");
    let out_bam = dir.join("out.bam");
    let stats_out = dir.join("stats.json");

    fs::write(
        &gtf,
        "chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GeneOne\";\n",
    )
    .unwrap();
    fs::write(
        &saf,
        "GeneID\tChr\tStart\tEnd\tStrand\n\
         G1__INTRON__\tchr1\t150\t250\t+\n",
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
            Writer::from_path(&in_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

        // 1. Exon read with CB
        let mut r1 = Record::new();
        r1.set(
            b"q1",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r1.set_tid(0);
        r1.set_pos(0);
        r1.set_flags(99);
        r1.push_aux(b"XT", Aux::String("G1")).unwrap();
        r1.push_aux(b"CB", Aux::String("A1")).unwrap();
        writer.write(&r1).unwrap();

        // 2. Intron read (Unassigned_NoFeatures) with CB
        let mut r2 = Record::new();
        r2.set(
            b"q2",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r2.set_tid(0);
        r2.set_pos(160);
        r2.set_flags(99);
        r2.push_aux(b"XS", Aux::String("Unassigned_NoFeatures"))
            .unwrap();
        r2.push_aux(b"CB", Aux::String("A1")).unwrap();
        writer.write(&r2).unwrap();

        // 3. Unused BC read (no CB)
        let mut r3 = Record::new();
        r3.set(
            b"q3",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r3.set_tid(0);
        r3.set_pos(0);
        r3.set_flags(99);
        r3.push_aux(b"XT", Aux::String("G1")).unwrap();
        writer.write(&r3).unwrap();
    }

    run(FcPostprocessArgs {
        input: in_bam,
        output: out_bam.clone(),
        stats_out: stats_out.clone(),
        source_label: "UMI".to_string(),
        strand_mode: 1,
        intron_saf: Some(saf),
        gtf: Some(gtf),
        collect_coverage: true,
        coverage_sample_fraction: 1.0,
        coverage_sample_seed: 42,
        threads: 2,
    })
    .unwrap();

    let stats_text = fs::read_to_string(&stats_out).unwrap();
    let parsed: serde_json::Value = serde_json::from_str(&stats_text).unwrap();
    assert_eq!(parsed["read_stats"]["A1"]["Exon"], 1);
    assert_eq!(parsed["read_stats"]["A1"]["Intron"], 1);
    assert_eq!(parsed["read_stats"]["A1"]["UMI_Reads"], 2);
    assert_eq!(parsed["read_stats"]["__NO_CB__"]["Unused BC"], 1);

    let mut reader = Reader::from_path(&out_bam).unwrap();
    let mut recs = Vec::new();
    for r in reader.records() {
        recs.push(r.unwrap());
    }
    assert_eq!(recs.len(), 3);
    assert_eq!(aux_string(&recs[0], b"GX").as_deref(), Some("G1"));
    assert_eq!(aux_string(&recs[0], b"RE").as_deref(), Some("E"));
    assert_eq!(aux_string(&recs[0], b"GN").as_deref(), Some("GeneOne"));
    assert_eq!(aux_string(&recs[0], b"SR").as_deref(), Some("UMI"));
    assert_eq!(aux_string(&recs[1], b"GX").as_deref(), Some("G1"));
    assert_eq!(aux_string(&recs[1], b"RE").as_deref(), Some("N"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_pe_stranded_intron_assigns_both_r1_and_r2() {
    let dir = temp_dir("pe_intron_strand");
    let saf = dir.join("introns.saf");
    let in_bam = dir.join("in.bam");
    let out_bam = dir.join("out.bam");
    let stats_out = dir.join("stats.json");

    fs::write(
        &saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1__INTRON__\tchr1\t100\t300\t+\nG2__INTRON__\tchr1\t501\t600\t+\n",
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
            Writer::from_path(&in_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

        // R1 forward (flag 99) and R2 reverse (flag 147) on a '+' strand intron
        let mut r1 = Record::new();
        r1.set(
            b"pair1",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r1.set_tid(0);
        r1.set_pos(120);
        r1.set_flags(99);
        r1.push_aux(b"XS", Aux::String("Unassigned_NoFeatures"))
            .unwrap();
        r1.push_aux(b"CB", Aux::String("A1")).unwrap();

        let mut r2 = Record::new();
        r2.set(
            b"pair1",
            Some(&CigarString(vec![Cigar::Match(20)])),
            b"ACGTACGTACGTACGTACGT",
            &[30; 20],
        );
        r2.set_tid(0);
        r2.set_pos(180);
        r2.set_flags(147);
        r2.push_aux(b"XS", Aux::String("Unassigned_NoFeatures"))
            .unwrap();
        r2.push_aux(b"CB", Aux::String("A1")).unwrap();
        // Interleave two templates, only one mate of each overlaps G1.
        let mut second_r1 = r1.clone();
        second_r1.set_qname(b"pair2");
        let mut second_r2 = r2.clone();
        second_r2.set_qname(b"pair2");
        second_r2.set_pos(610);
        r1.set_pos(10);
        for record in [&r1, &second_r1, &r2, &second_r2] {
            writer.write(record).unwrap();
        }
        r1.set_qname(b"tie");
        r2.set_qname(b"tie");
        r1.set_pos(180);
        r2.set_pos(520);
        writer.write(&r2).unwrap();
        writer.write(&r1).unwrap();
    }

    run(FcPostprocessArgs {
        input: in_bam,
        output: out_bam.clone(),
        stats_out: stats_out.clone(),
        source_label: "UMI".to_string(),
        strand_mode: 1,
        intron_saf: Some(saf),
        gtf: None,
        collect_coverage: false,
        coverage_sample_fraction: 1.0,
        coverage_sample_seed: 42,
        threads: 1,
    })
    .unwrap();

    let mut reader = Reader::from_path(&out_bam).unwrap();
    let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(recs.len(), 6);
    assert_eq!(recs[1].qname(), b"pair2");
    assert_eq!(recs[2].qname(), b"pair1");
    for rec in &recs[..4] {
        assert_eq!(aux_string(rec, b"GX").as_deref(), Some("G1"));
        assert_eq!(aux_string(rec, b"RE").as_deref(), Some("N"));
    }

    for rec in &recs[4..] {
        assert!(rec.aux(b"GX").is_err());
    }

    let parsed: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&stats_out).unwrap()).unwrap();
    assert_eq!(parsed["read_stats"]["A1"]["Intron"], 2);
    assert_eq!(parsed["read_stats"]["A1"]["UMI_Reads"], 3);

    assert_eq!(parsed["read_stats"]["A1"]["Ambiguity"], 1);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_pe_r1_unmapped_r2_mapped_intron_assigns_both_mates() {
    let dir = temp_dir("pe_r2_only_intron");
    let saf = dir.join("introns.saf");
    let in_bam = dir.join("in.bam");
    let out_bam = dir.join("out.bam");
    let stats_out = dir.join("stats.json");

    fs::write(
        &saf,
        "GeneID\tChr\tStart\tEnd\tStrand\nG1__INTRON__\tchr1\t100\t300\t+\n",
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
            Writer::from_path(&in_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

        let write_r2_only_pair =
            |writer: &mut Writer, qname: &[u8], r1_flags: u16, r2_flags: u16| {
                let mut r1 = Record::new();
                r1.set(qname, None, b"ACGTACGTACGTACGTACGT", &[30; 20]);
                r1.set_tid(0);
                r1.set_pos(140);
                r1.set_flags(r1_flags);
                r1.push_aux(b"XS", Aux::String("Unassigned_NoFeatures"))
                    .unwrap();
                r1.push_aux(b"CB", Aux::String("A1")).unwrap();
                writer.write(&r1).unwrap();

                let mut r2 = Record::new();
                r2.set(
                    qname,
                    Some(&CigarString(vec![Cigar::Match(20)])),
                    b"ACGTACGTACGTACGTACGT",
                    &[30; 20],
                );
                r2.set_tid(0);
                r2.set_pos(140);
                r2.set_flags(r2_flags);
                r2.push_aux(b"XS", Aux::String("Unassigned_NoFeatures"))
                    .unwrap();
                r2.push_aux(b"CB", Aux::String("A1")).unwrap();
                writer.write(&r2).unwrap();
            };

        // R2 reverse (0x10) flips to '+' fragment strand -> matches G1__INTRON__ (+).
        write_r2_only_pair(&mut writer, b"r2_intron", 101, 153);
        // R2 forward flips to '-' fragment strand -> Intergenic.
        write_r2_only_pair(&mut writer, b"r2_wrong_strand", 69, 137);
    }

    run(FcPostprocessArgs {
        input: in_bam,
        output: out_bam.clone(),
        stats_out: stats_out.clone(),
        source_label: "UMI".to_string(),
        strand_mode: 1,
        intron_saf: Some(saf),
        gtf: None,
        collect_coverage: false,
        coverage_sample_fraction: 1.0,
        coverage_sample_seed: 42,
        threads: 1,
    })
    .unwrap();

    let mut reader = Reader::from_path(&out_bam).unwrap();
    let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(recs.len(), 4);
    for rec in &recs[0..2] {
        assert_eq!(aux_string(rec, b"GX").as_deref(), Some("G1"));
        assert_eq!(aux_string(rec, b"RE").as_deref(), Some("N"));
    }
    for rec in &recs[2..4] {
        assert!(rec.aux(b"GX").is_err());
        assert_eq!(aux_string(rec, b"RE").as_deref(), Some("I"));
    }

    let parsed: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&stats_out).unwrap()).unwrap();
    assert_eq!(parsed["read_stats"]["A1"]["Intron"], 1);
    assert_eq!(parsed["read_stats"]["A1"]["Intergenic"], 1);
    assert_eq!(parsed["read_stats"]["A1"]["UMI_Reads"], 2);
    let _ = fs::remove_dir_all(&dir);
}
