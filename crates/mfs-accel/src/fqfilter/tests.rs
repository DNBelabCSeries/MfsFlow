use std::path::Path;

use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Record;

use super::*;
use rust_htslib::bam::{Read as BamRead, Reader};
use std::fs;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "mfs_accel_fqfilter_{}_{}",
        name,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_fqfilter_pe_with_ss3_pattern_and_fixed_bc() {
    let dir = temp_dir("pe");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let out_bam = dir.join("out.bam");
    let out_bc = dir.join("bc.txt");
    let out_q30 = dir.join("q30.txt");
    let spec_path = dir.join("spec.json");

    // R1: 11bp pattern + 4bp UMI + 5bp cDNA = 20bp
    // R2: 5bp cDNA + 4bp BC = 9bp
    fs::write(
        &r1,
        "@read1/1\nATTGCGCAATGACGTCCCCC\n+\nIIIIIIIIIIIIIIIIIIII\n\
         @read2/1\nTTTTTTTTTTTGGGGAAAAA\n+\nIIIIIIIIIIIIIIIIIIII\n",
    )
    .unwrap();
    fs::write(
        &r2,
        "@read1/2\nTTTTTAAAA\n+\nIIIIIIIII\n\
         @read2/2\nGGGGGCCCC\n+\nIIIIIIIII\n",
    )
    .unwrap();

    let spec = serde_json::json!({
        "groups": [{"files": [r1, r2], "fixed_bc": null}],
        "base_definitions": [
            {"UMI": [[11, 15]], "cDNA": [[15, 20]]},
            {"cDNA": [[0, 5]], "BC": [[5, 9]]}
        ],
        "patterns": [{"seq": "ATTGCGCAATG", "max_mm": 1}, null],
        "bc_filter": [4, 5],
        "umi_filter": [3, 5],
        "out_bam": out_bam,
        "out_bc_stats": out_bc,
        "out_q30_stats": out_q30
    });
    fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

    run(FqfilterArgs {
        spec: spec_path,
        split_fixed_barcodes: false,
    })
    .unwrap();

    let mut reader = Reader::from_path(&out_bam).unwrap();
    let recs: Vec<Record> = reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(recs.len(), 4);
    // read1 matched pattern -> UMI=ACGT, cDNA1=CCCCC
    assert_eq!(recs[0].seq().as_bytes(), b"CCCCC");
    assert!(matches!(recs[0].aux(b"UR"), Ok(Aux::String("ACGT"))));
    assert!(matches!(recs[0].aux(b"CR"), Ok(Aux::String("AAAA"))));
    // read2 did not match ss3 pattern -> full R1 as cDNA, UMI empty
    assert_eq!(recs[2].seq().as_bytes(), b"TTTTTTTTTTTGGGGAAAAA");
    assert!(matches!(recs[2].aux(b"UR"), Ok(Aux::String(""))));

    let bc_text = fs::read_to_string(&out_bc).unwrap();
    assert!(bc_text.contains("AAAA\t1"));
    assert!(bc_text.contains("CCCC\t1"));

    let q30_text = fs::read_to_string(&out_q30).unwrap();
    assert!(q30_text.contains("BC\t8\t8"));
    assert!(q30_text.contains("UMI\t4\t4"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_fqfilter_rejects_mismatched_mate_ids() {
    let dir = temp_dir("mismatch");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let spec_path = dir.join("spec.json");

    fs::write(&r1, "@read1/1\nACGT\n+\nIIII\n").unwrap();
    fs::write(&r2, "@other/2\nACGT\n+\nIIII\n").unwrap();

    let spec = serde_json::json!({
        "groups": [{"files": [r1, r2], "fixed_bc": "AAAA"}],
        "base_definitions": [{"cDNA": [[0, 4]]}, {"cDNA": [[0, 4]]}],
        "patterns": [null, null],
        "bc_filter": [1, 5],
        "umi_filter": [1, 5],
        "out_bam": dir.join("out.bam"),
        "out_bc_stats": dir.join("bc.txt"),
        "out_q30_stats": dir.join("q30.txt")
    });
    fs::write(&spec_path, serde_json::to_string(&spec).unwrap()).unwrap();

    let err = run(FqfilterArgs {
        spec: spec_path,
        split_fixed_barcodes: false,
    })
    .unwrap_err();
    assert!(err.to_string().contains("FASTQ mate ID mismatch"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_fqfilter_stream_parallel_shards_matches_serial() {
    let dir = temp_dir("stream_shards");
    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.fq");
    let serial_bam = dir.join("serial.bam");
    let serial_bc = dir.join("serial_bc.txt");
    let serial_q30 = dir.join("serial_q30.txt");
    let serial_spec = dir.join("serial_spec.json");

    let shards: Vec<_> = (0..4).map(|i| dir.join(format!("shard{i}.bam"))).collect();
    let stream_bc = dir.join("stream_bc.txt");
    let stream_q30 = dir.join("stream_q30.txt");
    let stream_spec = dir.join("stream_spec.json");

    let mut r1_buf = String::new();
    let mut r2_buf = String::new();
    let pair_count = 20_000;
    for idx in 0..pair_count {
        let bc = if idx % 2 == 0 { "AAAA" } else { "CCCC" };
        r1_buf.push_str(&format!(
            "@r{idx}/1\nATTGCGCAATGACGTCCCCC\n+\nIIIIIIIIIIIIIIIIIIII\n"
        ));
        r2_buf.push_str(&format!("@r{idx}/2\nTTTTT{bc}\n+\nIIIIIIIII\n"));
    }
    fs::write(&r1, r1_buf).unwrap();
    fs::write(&r2, r2_buf).unwrap();

    let s_spec = serde_json::json!({
        "groups": [{"files": [r1, r2], "fixed_bc": null}],
        "base_definitions": [
            {"UMI": [[11, 15]], "cDNA": [[15, 20]]},
            {"cDNA": [[0, 5]], "BC": [[5, 9]]}
        ],
        "patterns": [{"seq": "ATTGCGCAATG", "max_mm": 1}, null],
        "bc_filter": [4, 5],
        "umi_filter": [3, 5],
        "out_bam": serial_bam,
        "out_bc_stats": serial_bc,
        "out_q30_stats": serial_q30
    });
    fs::write(&serial_spec, serde_json::to_string(&s_spec).unwrap()).unwrap();
    run(FqfilterArgs {
        spec: serial_spec,
        split_fixed_barcodes: false,
    })
    .unwrap();

    let st_spec = serde_json::json!({
        "groups": [{"files": [r1, r2], "fixed_bc": null}],
        "base_definitions": [
            {"UMI": [[11, 15]], "cDNA": [[15, 20]]},
            {"cDNA": [[0, 5]], "BC": [[5, 9]]}
        ],
        "patterns": [{"seq": "ATTGCGCAATG", "max_mm": 1}, null],
        "bc_filter": [4, 5],
        "umi_filter": [3, 5],
        "out_bams": shards,
        "out_bc_stats": stream_bc,
        "out_q30_stats": stream_q30
    });
    let mut st_spec = st_spec;
    for threads in [1, 3, 8] {
        st_spec["threads"] = serde_json::json!(threads);
        fs::write(&stream_spec, serde_json::to_string(&st_spec).unwrap()).unwrap();
        run_stream(FqfilterStreamArgs {
            spec: stream_spec.clone(),
            split_fixed_barcodes: false,
        })
        .unwrap();

        let mut total_stream_recs = 0;
        for shard in &shards {
            let mut rdr = Reader::from_path(shard).unwrap();
            let shard_count = rdr
                .records()
                .map(|record| record.map(|_| 1))
                .sum::<Result<usize, _>>()
                .unwrap();
            assert!(shard_count > 0);
            total_stream_recs += shard_count;
        }
        assert_eq!(total_stream_recs, 2 * pair_count);
        assert_eq!(
            fs::read(&stream_q30).unwrap(),
            fs::read(&serial_q30).unwrap()
        );
        let stream_bc_text = fs::read_to_string(&stream_bc).unwrap();
        for barcode in ["AAAA", "CCCC"] {
            assert!(stream_bc_text.contains(&format!("{barcode}\t{}\n", pair_count / 2)));
        }
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_hamming_within_rejects_short_truncated_reads() {
    assert!(!crate::fqfilter::filter::hamming_within(
        b"A",
        b"ATTGCGCAATG",
        1
    ));
    assert!(!crate::fqfilter::filter::hamming_within(
        b"",
        b"ATTGCGCAATG",
        1
    ));
    assert!(crate::fqfilter::filter::hamming_within(
        b"ATTGCGCAATC",
        b"ATTGCGCAATG",
        1
    ));
}

#[test]
fn test_fqfilter_stream_multi_group_gzip_and_mate_error() {
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    let dir = temp_dir("stream_multi_gz");
    let mut groups = Vec::new();
    let per_group = 10_000usize;
    for (g, cdna_len) in [140, 50, 80, 110].into_iter().enumerate() {
        let r1 = dir.join(format!("g{g}_r1.fq.gz"));
        let r2 = dir.join(format!("g{g}_r2.fq.gz"));
        let mut e1 = GzEncoder::new(fs::File::create(&r1).unwrap(), Compression::fast());
        let mut e2 = GzEncoder::new(fs::File::create(&r2).unwrap(), Compression::fast());
        let cdna = "C".repeat(cdna_len);
        let r1_qual = "I".repeat(15 + cdna_len);
        let r2_qual = "I".repeat(4 + cdna_len);
        for idx in 0..per_group {
            let bc = if (g + idx) % 2 == 0 { "AAAA" } else { "CCCC" };
            writeln!(e1, "@g{g}_{idx}/1\nATTGCGCAATGACGT{cdna}\n+\n{r1_qual}").unwrap();
            writeln!(e2, "@g{g}_{idx}/2\n{bc}{cdna}\n+\n{r2_qual}").unwrap();
        }
        e1.finish().unwrap();
        e2.finish().unwrap();
        groups.push(serde_json::json!({"files": [r1, r2], "fixed_bc": null}));
    }

    let serial_bam = dir.join("serial.bam");
    let serial_bc = dir.join("serial_bc.txt");
    let serial_q30 = dir.join("serial_q30.txt");
    let serial_spec = dir.join("serial_spec.json");
    let s_spec = serde_json::json!({
        "groups": groups,
        "base_definitions": [
            {"UMI": [[11, 15]], "cDNA": [[15, 155]]},
            {"cDNA": [[4, 144]], "BC": [[0, 4]]}
        ],
        "patterns": [{"seq": "ATTGCGCAATG", "max_mm": 1}, null],
        "bc_filter": [4, 5],
        "umi_filter": [3, 5],
        "out_bam": serial_bam,
        "out_bc_stats": serial_bc,
        "out_q30_stats": serial_q30,
        "threads": 2
    });
    fs::write(&serial_spec, serde_json::to_string(&s_spec).unwrap()).unwrap();
    run(FqfilterArgs {
        spec: serial_spec,
        split_fixed_barcodes: false,
    })
    .unwrap();

    let shards: Vec<_> = (0..4).map(|i| dir.join(format!("shard{i}.bam"))).collect();
    let stream_bc = dir.join("stream_bc.txt");
    let stream_q30 = dir.join("stream_q30.txt");
    let stream_spec = dir.join("stream_spec.json");
    let mut st_spec = serde_json::json!({
        "groups": groups,
        "base_definitions": s_spec["base_definitions"],
        "patterns": [{"seq": "ATTGCGCAATG", "max_mm": 1}, null],
        "bc_filter": [4, 5],
        "umi_filter": [3, 5],
        "out_bams": shards,
        "out_bc_stats": stream_bc,
        "out_q30_stats": stream_q30
    });

    let read_records = |path: &Path| {
        Reader::from_path(path)
            .unwrap()
            .records()
            .map(Result::unwrap)
            .collect::<Vec<_>>()
    };
    let mut serial_shards = None;
    for threads in [1, 8, 12, 16] {
        st_spec["threads"] = serde_json::json!(threads);
        fs::write(&stream_spec, serde_json::to_string(&st_spec).unwrap()).unwrap();
        run_stream(FqfilterStreamArgs {
            spec: stream_spec.clone(),
            split_fixed_barcodes: false,
        })
        .unwrap();
        let current: Vec<_> = shards.iter().map(|p| read_records(p)).collect();
        assert!(current[0].len() >= 1000);
        assert!(current[0][..1000].iter().all(|r| r.seq_len() == 140));
        if let Some(expected) = &serial_shards {
            assert_eq!(&current, expected);
        } else {
            serial_shards = Some(current);
        }
    }
    let by_name_and_mate = |a: &Record, b: &Record| {
        a.qname()
            .cmp(b.qname())
            .then_with(|| a.flags().cmp(&b.flags()))
    };
    let mut sharded: Vec<_> = serial_shards.unwrap().into_iter().flatten().collect();
    let mut serial = read_records(&serial_bam);
    sharded.sort_unstable_by(by_name_and_mate);
    serial.sort_unstable_by(by_name_and_mate);
    assert_eq!(sharded, serial);
    assert_eq!(
        fs::read(&stream_q30).unwrap(),
        fs::read(&serial_q30).unwrap()
    );
    let stream_bc_text = fs::read_to_string(&stream_bc).unwrap();
    let per_barcode = groups.len() * per_group / 2;
    assert!(stream_bc_text.contains(&format!("AAAA\t{per_barcode}\n")));
    assert!(stream_bc_text.contains(&format!("CCCC\t{per_barcode}\n")));

    // Verify mate mismatch error propagates cleanly without deadlocking multi-threaded stream.
    let bad_r1 = dir.join("bad_r1.fq");
    let bad_r2 = dir.join("bad_r2.fq");
    fs::write(
        &bad_r1,
        "@a/1\nATTGCGCAATGACGTCCCCC\n+\nIIIIIIIIIIIIIIIIIIII\n",
    )
    .unwrap();
    fs::write(&bad_r2, "@b/2\nTTTTTAAAA\n+\nIIIIIIIII\n").unwrap();
    let mut bad_spec = st_spec;
    bad_spec["groups"] = serde_json::json!([
        {"files": [bad_r1, bad_r2], "fixed_bc": null},
        groups[1]
    ]);
    fs::write(&stream_spec, serde_json::to_string(&bad_spec).unwrap()).unwrap();
    let err = run_stream(FqfilterStreamArgs {
        spec: stream_spec,
        split_fixed_barcodes: false,
    })
    .unwrap_err();
    assert!(err.to_string().contains("FASTQ mate ID mismatch"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bgzf_budget_includes_per_file_io_threads() {
    use super::bam_output::bgzf_workers_per_file;

    assert_eq!(bgzf_workers_per_file(3, 1), 2);
    assert_eq!(bgzf_workers_per_file(3, 2), 0);
    assert_eq!(bgzf_workers_per_file(6, 2), 2);
    assert_eq!(bgzf_workers_per_file(7, 4), 0);
}

mod barcode_parity;
