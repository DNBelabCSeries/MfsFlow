use super::*;

#[test]
fn test_edge_cases_and_fixes() {
    let tmp = std::env::temp_dir().join(format!("mfs_stitcher_edge_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).expect("create tempdir");
    let in_bam_path = tmp.join("input.bam");
    let out_bam_path = tmp.join("stitched.bam");
    let gtf_path = tmp.join("annotation.gtf");

    // 1. Header with 2 chromosomes: chr1 and chr2
    let mut header = Header::new();
    let mut sq1 = rust_htslib::bam::header::HeaderRecord::new(b"SQ");
    sq1.push_tag(b"SN", "chr1");
    sq1.push_tag(b"LN", "10000");
    header.push_record(&sq1);

    let mut sq2 = rust_htslib::bam::header::HeaderRecord::new(b"SQ");
    sq2.push_tag(b"SN", "chr2");
    sq2.push_tag(b"LN", "10000");
    header.push_record(&sq2);

    {
        let mut writer = bam::Writer::from_path(&in_bam_path, &header, bam::Format::Bam)
            .expect("open bam writer");

        // --- Edge Case 1: Soft-clipped read (10S30M) on chr1 at pos 500 ---
        // Query seq: 10 'T's (soft-clipped) + 30 'A's (matching reference 500..529)
        let mut r_soft = bam::Record::new();
        let mut soft_seq = Vec::new();
        soft_seq.extend(vec![b'T'; 10]);
        soft_seq.extend(vec![b'A'; 30]);
        r_soft.set(
            b"read_soft",
            Some(&CigarString(vec![Cigar::SoftClip(10), Cigar::Match(30)])),
            &soft_seq,
            &[30u8; 40],
        );
        r_soft.set_tid(0); // chr1
        r_soft.set_pos(500);
        r_soft.set_flags(0); // mapped
        r_soft.push_aux(b"CB", Aux::String("Cell1")).unwrap();
        r_soft.push_aux(b"UB", Aux::String("UMI_SOFT")).unwrap();
        r_soft.push_aux(b"GE", Aux::String("GENE1")).unwrap();
        writer.write(&r_soft).unwrap();

        // --- Edge Case 2: Insertion read (10M2I20M) on chr1 at pos 600 ---
        // Query seq: 10 'A's (ref 600..609) + 2 'C's (insertion) + 20 'G's (ref 610..629)
        let mut r_ins = bam::Record::new();
        let mut ins_seq = Vec::new();
        ins_seq.extend(vec![b'A'; 10]);
        ins_seq.extend(vec![b'C'; 2]);
        ins_seq.extend(vec![b'G'; 20]);
        r_ins.set(
            b"read_ins",
            Some(&CigarString(vec![
                Cigar::Match(10),
                Cigar::Ins(2),
                Cigar::Match(20),
            ])),
            &ins_seq,
            &[30u8; 32],
        );
        r_ins.set_tid(0); // chr1
        r_ins.set_pos(600);
        r_ins.set_flags(0);
        r_ins.push_aux(b"CB", Aux::String("Cell1")).unwrap();
        r_ins.push_aux(b"UB", Aux::String("UMI_INS")).unwrap();
        r_ins.push_aux(b"GE", Aux::String("GENE1")).unwrap();
        writer.write(&r_ins).unwrap();

        // --- Edge Case 3: Secondary (0x100) and Supplementary (0x800) filtering ---
        // Read with UMI_FILTER: 1 primary read + 1 secondary read
        let mut r_primary = bam::Record::new();
        r_primary.set(
            b"read_prim",
            Some(&CigarString(vec![Cigar::Match(30)])),
            &[b'C'; 30],
            &[30u8; 30],
        );
        r_primary.set_tid(0);
        r_primary.set_pos(650);
        r_primary.set_flags(0); // primary
        r_primary.push_aux(b"CB", Aux::String("Cell1")).unwrap();
        r_primary
            .push_aux(b"UB", Aux::String("UMI_FILTER"))
            .unwrap();
        r_primary.push_aux(b"GE", Aux::String("GENE1")).unwrap();
        writer.write(&r_primary).unwrap();

        let mut r_sec = bam::Record::new();
        r_sec.set(
            b"read_sec",
            Some(&CigarString(vec![Cigar::Match(30)])),
            &[b'T'; 30],
            &[30u8; 30],
        );
        r_sec.set_tid(0);
        r_sec.set_pos(650);
        r_sec.set_flags(0x100); // secondary alignment flag!
        r_sec.push_aux(b"CB", Aux::String("Cell1")).unwrap();
        r_sec.push_aux(b"UB", Aux::String("UMI_FILTER")).unwrap();
        r_sec.push_aux(b"GE", Aux::String("GENE1")).unwrap();
        writer.write(&r_sec).unwrap();

        // --- Edge Case 4: Read on chr2 at pos 100 for GENE2 ---
        let mut r_chr2 = bam::Record::new();
        r_chr2.set(
            b"read_chr2",
            Some(&CigarString(vec![Cigar::Match(40)])),
            &[b'G'; 40],
            &[35u8; 40],
        );
        r_chr2.set_tid(1); // chr2
        r_chr2.set_pos(100);
        r_chr2.set_flags(0);
        r_chr2.push_aux(b"CB", Aux::String("Cell2")).unwrap();
        r_chr2.push_aux(b"UB", Aux::String("UMI_CHR2")).unwrap();
        r_chr2.push_aux(b"GE", Aux::String("GENE2")).unwrap();
        writer.write(&r_chr2).unwrap();
    }

    bam::index::build(&in_bam_path, None, bam::index::Type::Bai, 1).expect("build bai index");

    // Write GTF for GENE1 (chr1) and GENE2 (chr2)
    {
        let mut gtf_file = File::create(&gtf_path).unwrap();
        writeln!(
            gtf_file,
            "chr1\tensembl\tgene\t400\t2000\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n\
             chr1\tensembl\ttranscript\t400\t2000\t.\t+\t.\tgene_id \"GENE1\"; transcript_id \"TX1\";\n\
             chr1\tensembl\texon\t400\t2000\t.\t+\t.\tgene_id \"GENE1\"; transcript_id \"TX1\";\n\
             chr2\tensembl\tgene\t50\t1000\t.\t+\t.\tgene_id \"GENE2\"; gene_name \"GENE2\";\n\
             chr2\tensembl\ttranscript\t50\t1000\t.\t+\t.\tgene_id \"GENE2\"; transcript_id \"TX2\";\n\
             chr2\tensembl\texon\t50\t1000\t.\t+\t.\tgene_id \"GENE2\"; transcript_id \"TX2\";"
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
        single_end: true,
        skip_iso: false,
        umi_tag: "UB".to_string(),
        cell_tag: "CB".to_string(),
        cells_file: None,
        genes_file: None,
        contig: None,
        gene_identifier: "gene_id".to_string(),
    };

    run_pipeline(config).expect("run pipeline for edge cases");

    // Open output BAM and check records
    let mut reader = bam::Reader::from_path(&out_bam_path).expect("open output bam");
    let mut recs = Vec::new();
    let mut rec = bam::Record::new();
    while let Some(Ok(())) = reader.read(&mut rec) {
        recs.push(rec.clone());
    }

    assert_eq!(
        recs.len(),
        4,
        "Expected 4 molecules (UMI_SOFT, UMI_INS, UMI_FILTER, UMI_CHR2)"
    );

    // Check that records are strictly sorted by tid and pos
    for i in 0..recs.len() - 1 {
        let tid_a = recs[i].tid();
        let tid_b = recs[i + 1].tid();
        let pos_a = recs[i].pos();
        let pos_b = recs[i + 1].pos();
        assert!(
            tid_a < tid_b || (tid_a == tid_b && pos_a <= pos_b),
            "Output BAM not sorted! rec[{}] = ({}, {}), rec[{}] = ({}, {})",
            i,
            tid_a,
            pos_a,
            i + 1,
            tid_b,
            pos_b
        );
    }

    // 1. Verify Soft-clipped molecule: pos 500, seq should be 30 'A's (NOT 10 'T's!)
    let soft_mol = recs
        .iter()
        .find(|r| r.qname() == b"Cell1:GENE1:UMI_SOFT")
        .unwrap();
    assert_eq!(soft_mol.pos(), 500);
    assert_eq!(soft_mol.seq_len(), 30);
    let expected_soft_seq = "A".repeat(30);
    assert_eq!(
        String::from_utf8_lossy(&soft_mol.seq().as_bytes()),
        expected_soft_seq,
        "Soft-clipped read bases must not shift consensus sequence"
    );

    // 2. Verify Insertion molecule: pos 600, seq should be 10 'A's + 20 'G's (30 bp)
    let ins_mol = recs
        .iter()
        .find(|r| r.qname() == b"Cell1:GENE1:UMI_INS")
        .unwrap();
    assert_eq!(ins_mol.pos(), 600);
    assert_eq!(ins_mol.seq_len(), 30);
    let expected_ins_seq = format!("{}{}", "A".repeat(10), "G".repeat(20));
    assert_eq!(
        String::from_utf8_lossy(&ins_mol.seq().as_bytes()),
        expected_ins_seq,
        "Insertion must not displace downstream reference coordinate consensus"
    );

    // 3. Verify Secondary alignment filtering: UMI_FILTER should have NR == 1 (secondary ignored)
    let filter_mol = recs
        .iter()
        .find(|r| r.qname() == b"Cell1:GENE1:UMI_FILTER")
        .unwrap();
    assert_eq!(filter_mol.aux(b"NR").unwrap(), Aux::I32(1));
    assert_eq!(
        String::from_utf8_lossy(&filter_mol.seq().as_bytes()),
        "C".repeat(30)
    );

    // 4. Verify chr2 molecule exists and has tid == 1
    let chr2_mol = recs
        .iter()
        .find(|r| r.qname() == b"Cell2:GENE2:UMI_CHR2")
        .unwrap();
    assert_eq!(chr2_mol.tid(), 1);
    assert_eq!(chr2_mol.pos(), 100);

    // 5. Verify IndexedReader works across both chromosomes on the output BAM
    let mut indexed =
        bam::IndexedReader::from_path(&out_bam_path).expect("open indexed stitched bam");
    indexed.fetch((0, 450, 700)).expect("fetch chr1 region");
    let mut chr1_fetched = 0;
    while let Some(Ok(_)) = indexed.read(&mut rec) {
        chr1_fetched += 1;
    }
    assert_eq!(chr1_fetched, 3); // UMI_SOFT, UMI_INS, UMI_FILTER

    indexed.fetch((1, 50, 200)).expect("fetch chr2 region");
    let mut chr2_fetched = 0;
    while let Some(Ok(_)) = indexed.read(&mut rec) {
        chr2_fetched += 1;
    }
    assert_eq!(chr2_fetched, 1); // UMI_CHR2
}
