use super::*;

#[test]
fn test_paired_end_dedup_and_filtering() {
    let tmp = std::env::temp_dir().join(format!("mfs_stitcher_pe_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).expect("create tempdir");
    let in_bam_path = tmp.join("input_pe.bam");
    let out_bam_path = tmp.join("stitched_pe.bam");
    let gtf_path = tmp.join("annotation_pe.gtf");

    let mut header = Header::new();
    let mut sq1 = rust_htslib::bam::header::HeaderRecord::new(b"SQ");
    sq1.push_tag(b"SN", "chr1");
    sq1.push_tag(b"LN", "10000");
    header.push_record(&sq1);

    {
        let mut writer = bam::Writer::from_path(&in_bam_path, &header, bam::Format::Bam)
            .expect("open bam writer");

        // 1. Valid PE pair: QNAME "frag1", R1 and R2
        let mut r1 = bam::Record::new();
        r1.set(
            b"frag1",
            Some(&CigarString(vec![Cigar::Match(50)])),
            &[b'A'; 50],
            &[30u8; 50],
        );
        r1.set_tid(0);
        r1.set_pos(1000);
        r1.set_flags(0x43); // Paired (0x1), Proper pair (0x2), First in template (0x40)
        r1.push_aux(b"CB", Aux::String("CellPE")).unwrap();
        r1.push_aux(b"UB", Aux::String("UMI_VALID")).unwrap();
        r1.push_aux(b"GE", Aux::String("GENE_PE")).unwrap();
        writer.write(&r1).unwrap();

        let mut r2 = bam::Record::new();
        r2.set(
            b"frag1",
            Some(&CigarString(vec![Cigar::Match(50)])),
            &[b'A'; 50],
            &[30u8; 50],
        );
        r2.set_tid(0);
        r2.set_pos(1020);
        r2.set_flags(0x83); // Paired (0x1), Proper pair (0x2), Second in template (0x80)
        r2.push_aux(b"CB", Aux::String("CellPE")).unwrap();
        r2.push_aux(b"UB", Aux::String("UMI_VALID")).unwrap();
        r2.push_aux(b"GE", Aux::String("GENE_PE")).unwrap();
        writer.write(&r2).unwrap();

        // 2. Mate unmapped read: should be filtered in PE mode
        let mut r_mate_unmapped = bam::Record::new();
        r_mate_unmapped.set(
            b"frag_bad1",
            Some(&CigarString(vec![Cigar::Match(50)])),
            &[b'C'; 50],
            &[30u8; 50],
        );
        r_mate_unmapped.set_tid(0);
        r_mate_unmapped.set_pos(1100);
        r_mate_unmapped.set_flags(0x49); // Paired (0x1), Mate unmapped (0x8), First (0x40)
        r_mate_unmapped
            .push_aux(b"CB", Aux::String("CellPE"))
            .unwrap();
        r_mate_unmapped
            .push_aux(b"UB", Aux::String("UMI_UNMAPPED_MATE"))
            .unwrap();
        r_mate_unmapped
            .push_aux(b"GE", Aux::String("GENE_PE"))
            .unwrap();
        writer.write(&r_mate_unmapped).unwrap();

        // 3. Improper pair: should be filtered in PE mode
        let mut r_improper = bam::Record::new();
        r_improper.set(
            b"frag_bad2",
            Some(&CigarString(vec![Cigar::Match(50)])),
            &[b'G'; 50],
            &[30u8; 50],
        );
        r_improper.set_tid(0);
        r_improper.set_pos(1200);
        r_improper.set_flags(0x41); // Paired (0x1), First (0x40), NOT proper pair
        r_improper.push_aux(b"CB", Aux::String("CellPE")).unwrap();
        r_improper
            .push_aux(b"UB", Aux::String("UMI_IMPROPER"))
            .unwrap();
        r_improper.push_aux(b"GE", Aux::String("GENE_PE")).unwrap();
        writer.write(&r_improper).unwrap();
    }

    bam::index::build(&in_bam_path, None, bam::index::Type::Bai, 1).expect("build bai index");

    {
        let mut gtf_file = File::create(&gtf_path).unwrap();
        writeln!(
            gtf_file,
            "chr1\tensembl\tgene\t900\t2000\t.\t+\t.\tgene_id \"GENE_PE\"; gene_name \"GENE_PE\";\n\
             chr1\tensembl\ttranscript\t900\t2000\t.\t+\t.\tgene_id \"GENE_PE\"; transcript_id \"TX_PE\";\n\
             chr1\tensembl\texon\t900\t2000\t.\t+\t.\tgene_id \"GENE_PE\"; transcript_id \"TX_PE\";"
        )
        .unwrap();
    }

    let config = PipelineConfig {
        input_bam: in_bam_path,
        output_bam: out_bam_path.clone(),
        gtf_file: gtf_path,
        isoform_file: None,
        junction_file: None,
        dump_index: None,
        matrix_out: None,
        counts_tsv: None,
        molecules_tsv: None,
        threads: 2,
        single_end: false, // PE mode!
        skip_iso: false,
        umi_tag: "UB".to_string(),
        cell_tag: "CB".to_string(),
        cells_file: None,
        genes_file: None,
        contig: None,
        gene_identifier: "gene_id".to_string(),
    };

    run_pipeline(config).expect("run PE pipeline");

    let mut reader = bam::Reader::from_path(&out_bam_path).expect("open stitched PE bam");
    let mut recs = Vec::new();
    let mut rec = bam::Record::new();
    while let Some(Ok(())) = reader.read(&mut rec) {
        recs.push(rec.clone());
    }

    // Only the valid pair (UMI_VALID) should be stitched. UMI_UNMAPPED_MATE and UMI_IMPROPER must be discarded.
    assert_eq!(
        recs.len(),
        1,
        "Only 1 valid molecule should be produced in PE mode"
    );

    let valid_rec = &recs[0];
    assert_eq!(valid_rec.qname(), b"CellPE:GENE_PE:UMI_VALID");

    // Check that PE reads sharing the same QNAME are deduplicated so NR == 1 and ER == 1!
    assert_eq!(
        valid_rec.aux(b"NR").unwrap(),
        Aux::I32(1),
        "NR must be 1 (deduplicated paired-end fragment/template count), NOT 2!"
    );
    assert_eq!(
        valid_rec.aux(b"ER").unwrap(),
        Aux::I32(1),
        "ER must be 1 (deduplicated paired-end fragment count), NOT 2!"
    );
}
