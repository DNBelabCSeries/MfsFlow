use super::*;

#[test]
fn test_end_to_end_stitching() {
    let tmp = std::env::temp_dir().join(format!("mfs_stitcher_test_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).expect("create tempdir");
    let in_bam_path = tmp.join("input.bam");
    let out_bam_path = tmp.join("stitched.bam");
    let gtf_path = tmp.join("annotation.gtf");

    // 1. Create minimal BAM header
    let mut header = Header::new();
    let mut header_rec = rust_htslib::bam::header::HeaderRecord::new(b"SQ");
    header_rec.push_tag(b"SN", "chr1");
    header_rec.push_tag(b"LN", "10000");
    header.push_record(&header_rec);

    // 2. Write input BAM with 2 reads for UMI1 (overlapping), 1 read for
    // UMI2, and a long-spliced read whose stitched position precedes the
    // GTF interval of its later gene.  The latter catches per-cluster-only
    // sorting: GENE3 is processed after GENE2 but its molecule starts at
    // position 2500, before GENE2's molecule at position 3000.
    {
        let mut writer = bam::Writer::from_path(&in_bam_path, &header, bam::Format::Bam)
            .expect("open bam writer");

        // Read 1 for CellA, UMI1: pos 1000, 50M
        let mut r1 = bam::Record::new();
        r1.set(
            b"read1",
            Some(&CigarString(vec![Cigar::Match(50)])),
            b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC",
            &[30u8; 50],
        );
        r1.set_tid(0);
        r1.set_pos(1000);
        r1.set_flags(0); // single-end / mapped
        r1.push_aux(b"CB", Aux::String("CellA")).unwrap();
        r1.push_aux(b"UB", Aux::String("UMI1")).unwrap();
        r1.push_aux(b"GE", Aux::String("GENE1")).unwrap();
        writer.write(&r1).unwrap();

        // Read 2 for CellA, UMI1: pos 1020, 50M (overlaps 1020-1049, extends to 1069)
        let mut r2 = bam::Record::new();
        r2.set(
            b"read2",
            Some(&CigarString(vec![Cigar::Match(50)])),
            b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC",
            &[35u8; 50],
        );
        r2.set_tid(0);
        r2.set_pos(1020);
        r2.set_flags(0);
        r2.push_aux(b"CB", Aux::String("CellA")).unwrap();
        r2.push_aux(b"UB", Aux::String("UMI1")).unwrap();
        r2.push_aux(b"GE", Aux::String("GENE1")).unwrap();
        writer.write(&r2).unwrap();

        // Read 3 for CellB, UMI2: pos 1500, 30M
        let mut r3 = bam::Record::new();
        r3.set(
            b"read3",
            Some(&CigarString(vec![Cigar::Match(30)])),
            b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
            &[40u8; 30],
        );
        r3.set_tid(0);
        r3.set_pos(1500);
        r3.set_flags(0);
        r3.push_aux(b"CB", Aux::String("CellB")).unwrap();
        r3.push_aux(b"UB", Aux::String("UMI2")).unwrap();
        r3.push_aux(b"GE", Aux::String("GENE1")).unwrap();
        writer.write(&r3).unwrap();

        // Read 4 for a later gene with a long reference skip. It overlaps
        // GENE3's 5000-6000 fetch interval but starts at 2500.
        let mut r4 = bam::Record::new();
        r4.set(
            b"read4",
            Some(&CigarString(vec![
                Cigar::Match(30),
                Cigar::RefSkip(2500),
                Cigar::Match(30),
            ])),
            &[b'G'; 60],
            &[40u8; 60],
        );
        r4.set_tid(0);
        r4.set_pos(2500);
        r4.set_flags(0);
        r4.push_aux(b"CB", Aux::String("CellD")).unwrap();
        r4.push_aux(b"UB", Aux::String("UMI4")).unwrap();
        r4.push_aux(b"GE", Aux::String("GENE3")).unwrap();
        writer.write(&r4).unwrap();

        // Read 5 for a second, non-overlapping gene.
        let mut r5 = bam::Record::new();
        r5.set(
            b"read5",
            Some(&CigarString(vec![Cigar::Match(30)])),
            b"CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",
            &[40u8; 30],
        );
        r5.set_tid(0);
        r5.set_pos(3000);
        r5.set_flags(0);
        r5.push_aux(b"CB", Aux::String("CellC")).unwrap();
        r5.push_aux(b"UB", Aux::String("UMI3")).unwrap();
        r5.push_aux(b"GE", Aux::String("GENE2")).unwrap();
        writer.write(&r5).unwrap();
    }

    // Build BAM index
    bam::index::build(&in_bam_path, None, bam::index::Type::Bai, 1).expect("build bai index");

    // 3. Write minimal GTF with gene, transcript, and exons
    {
        let mut gtf_file = File::create(&gtf_path).unwrap();
        writeln!(
            gtf_file,
            "chr1\tensembl\tgene\t3000\t4000\t.\t+\t.\tgene_id \"GENE2\"; gene_name \"GENE2\";\n\
             chr1\tensembl\ttranscript\t3000\t4000\t.\t+\t.\tgene_id \"GENE2\"; transcript_id \"TRANSCRIPT2\";\n\
             chr1\tensembl\texon\t3000\t4000\t.\t+\t.\tgene_id \"GENE2\"; transcript_id \"TRANSCRIPT2\";\n\
             chr1\tensembl\tgene\t1000\t2000\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n\
             chr1\tensembl\ttranscript\t1000\t2000\t.\t+\t.\tgene_id \"GENE1\"; transcript_id \"TRANSCRIPT1\";\n\
             chr1\tensembl\texon\t1000\t1200\t.\t+\t.\tgene_id \"GENE1\"; transcript_id \"TRANSCRIPT1\";\n\
             chr1\tensembl\texon\t1400\t2000\t.\t+\t.\tgene_id \"GENE1\"; transcript_id \"TRANSCRIPT1\";\n\
             chr1\tensembl\tgene\t5000\t6000\t.\t+\t.\tgene_id \"GENE3\"; gene_name \"GENE3\";\n\
             chr1\tensembl\ttranscript\t5000\t6000\t.\t+\t.\tgene_id \"GENE3\"; transcript_id \"TRANSCRIPT3\";\n\
             chr1\tensembl\texon\t5000\t6000\t.\t+\t.\tgene_id \"GENE3\"; transcript_id \"TRANSCRIPT3\";"
        )
        .unwrap();
    }

    // 4. Run pipeline with zero-friction on-the-fly indexing, index dumping, and matrix export
    let dump_prefix = tmp.join("test_index");
    let mex_dir = tmp.join("mex_out");
    let counts_tsv = tmp.join("counts.tsv.gz");
    let molecules_tsv = tmp.join("molecules.tsv.gz");

    let config = PipelineConfig {
        input_bam: in_bam_path,
        output_bam: out_bam_path.clone(),
        gtf_file: gtf_path,
        isoform_file: None,
        junction_file: None,
        dump_index: Some(dump_prefix.clone()),
        matrix_out: Some(mex_dir.clone()),
        counts_tsv: Some(counts_tsv.clone()),
        molecules_tsv: Some(molecules_tsv.clone()),
        threads: 2,
        single_end: true,
        skip_iso: false, // tests zero-friction on-the-fly index calculation
        umi_tag: "UB".to_string(),
        cell_tag: "CB".to_string(),
        cells_file: None,
        genes_file: None,
        contig: None,
        gene_identifier: "gene_id".to_string(),
    };

    run_pipeline(config).expect("pipeline run successful");

    // 5. Inspect stitched output BAM
    let mut reader = bam::Reader::from_path(&out_bam_path).expect("open stitched bam");
    let mut stitched_records = Vec::new();
    let mut rec = bam::Record::new();
    while let Some(Ok(())) = reader.read(&mut rec) {
        stitched_records.push(rec.clone());
    }

    assert_eq!(stitched_records.len(), 4, "Expected 4 stitched molecules");

    for pair in stitched_records.windows(2) {
        assert!(
            pair[0].tid() < pair[1].tid()
                || (pair[0].tid() == pair[1].tid() && pair[0].pos() <= pair[1].pos()),
            "Output BAM is not coordinate sorted: ({}, {}) followed by ({}, {})",
            pair[0].tid(),
            pair[0].pos(),
            pair[1].tid(),
            pair[1].pos()
        );
    }

    let qnames: Vec<String> = stitched_records
        .iter()
        .map(|r| String::from_utf8_lossy(r.qname()).to_string())
        .collect();
    assert!(qnames.contains(&"CellA:GENE1:UMI1".to_string()));
    assert!(qnames.contains(&"CellB:GENE1:UMI2".to_string()));
    assert!(qnames.contains(&"CellC:GENE2:UMI3".to_string()));
    assert!(qnames.contains(&"CellD:GENE3:UMI4".to_string()));

    // Find CellA molecule: it merged 1000..1049 and 1020..1069 -> 1000..1069 (70 bp total)
    let cell_a_rec = stitched_records
        .iter()
        .find(|r| r.qname() == b"CellA:GENE1:UMI1")
        .unwrap();
    assert_eq!(cell_a_rec.pos(), 1000);
    assert_eq!(cell_a_rec.seq_len(), 70);
    assert_eq!(cell_a_rec.cigar().to_string(), "70M");

    // Verify tags
    assert_eq!(cell_a_rec.aux(b"NR").unwrap(), Aux::I32(2)); // 2 reads
    assert_eq!(cell_a_rec.aux(b"ER").unwrap(), Aux::I32(2)); // 2 exonic
    assert_eq!(cell_a_rec.aux(b"CB").unwrap(), Aux::String("CellA"));
    assert_eq!(cell_a_rec.aux(b"UB").unwrap(), Aux::String("UMI1"));
    assert_eq!(cell_a_rec.aux(b"GX").unwrap(), Aux::String("GENE1"));

    // Verify CT tag generated by zero-friction on-the-fly indexing
    assert_eq!(cell_a_rec.aux(b"CT").unwrap(), Aux::String("TRANSCRIPT1"));

    // Verify index dumping produced expected files
    let iso_file = format!("{}.intervals.json.gz", dump_prefix.display());
    let jun_file = format!("{}.refskip.json.gz", dump_prefix.display());
    assert!(
        std::path::Path::new(&iso_file).exists(),
        "Intervals JSON file should exist"
    );
    assert!(
        std::path::Path::new(&jun_file).exists(),
        "Refskip JSON file should exist"
    );

    // Verify MEX export files
    assert!(
        mex_dir.join("matrix.mtx.gz").exists(),
        "matrix.mtx.gz should exist"
    );
    assert!(
        mex_dir.join("barcodes.tsv.gz").exists(),
        "barcodes.tsv.gz should exist"
    );
    assert!(
        mex_dir.join("features.tsv.gz").exists(),
        "features.tsv.gz should exist"
    );

    // Verify TSV export files
    assert!(counts_tsv.exists(), "counts.tsv.gz should exist");
    assert!(molecules_tsv.exists(), "molecules.tsv.gz should exist");

    // Verify output BAM index was created automatically and is readable
    let bai_path = format!("{}.bai", out_bam_path.display());
    assert!(
        std::path::Path::new(&bai_path).exists(),
        "Output BAM index (.bai) should exist"
    );
    let mut indexed_reader =
        bam::IndexedReader::from_path(&out_bam_path).expect("open indexed output bam");
    indexed_reader
        .fetch((0, 1000, 2000))
        .expect("fetch region from output bam");
}
