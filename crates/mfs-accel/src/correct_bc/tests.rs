use rust_htslib::bam::record::Aux;

use super::*;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "mfs_accel_correct_bc_{}_{}",
        name,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_correct_bc_umi_internal_and_drop_unassigned() {
    let dir = temp_dir("e2e");
    let in_bam = dir.join("raw.bam");
    let out_umi = dir.join("umi.bam");
    let out_int = dir.join("int.bam");
    let binmap = dir.join("binning.txt");
    let idmap = dir.join("idmap.tsv");
    let stats_out = dir.join("unused.json");

    fs::write(&binmap, "falseBC,hamming,trueBC,n\naaaa,1,CCCC,5\n").unwrap();
    fs::write(
        &idmap,
        "wellID\tumi_barcodes\tinternal_barcodes\nA1\tCCCC\tTTTT\n",
    )
    .unwrap();

    let header = Header::new();
    {
        let mut writer =
            Writer::from_path(&in_bam, &header, rust_htslib::bam::Format::Bam).unwrap();

        // 1. UMI R1 (flag 77): aaaa -> CCCC, trims first 3bp
        let mut r1 = Record::new();
        r1.set(b"q1", None, b"AAACCCCC", &[30, 31, 32, 33, 34, 35, 36, 37]);
        r1.set_flags(77);
        r1.push_aux(b"CR", Aux::String("aaaa")).unwrap();
        r1.push_aux(b"UR", Aux::String("UMI")).unwrap();
        r1.push_aux(b"UY", Aux::String("III")).unwrap();
        writer.write(&r1).unwrap();

        // 2. Internal R1 (flag 77): TTTT, prepends UR + UY and clears UR/UY
        let mut r2 = Record::new();
        r2.set(b"q2", None, b"GGGG", &[20, 21, 22, 23]);
        r2.set_flags(77);
        r2.push_aux(b"CR", Aux::String("tttt")).unwrap();
        r2.push_aux(b"UR", Aux::String("ACG")).unwrap();
        r2.push_aux(b"UY", Aux::String("ABC")).unwrap();
        writer.write(&r2).unwrap();

        // 3. Unassigned PE pair (flag 77 + 141): should be dropped and counted once
        for flag in [77u16, 141u16] {
            let mut ru = Record::new();
            ru.set(b"q3", None, b"ACGT", &[30; 4]);
            ru.set_flags(flag);
            ru.push_aux(b"CR", Aux::String("XXXX")).unwrap();
            writer.write(&ru).unwrap();
        }
    }

    run(CorrectBcArgs {
        input: in_bam,
        out_umi: out_umi.clone(),
        out_internal: out_int.clone(),
        binmap,
        idmap: Some(idmap),
        drop_unassigned: true,
        unused_stats_out: Some(stats_out.clone()),
        threads: 1,
    })
    .unwrap();

    let stats: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&stats_out).unwrap()).unwrap();
    assert_eq!(stats["unused_bc_reads"], 1);

    let mut umi_reader = Reader::from_path(&out_umi).unwrap();
    let umi_recs: Vec<Record> = umi_reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(umi_recs.len(), 1);
    assert_eq!(umi_recs[0].seq().as_bytes(), b"CCCCC");
    assert_eq!(umi_recs[0].qual(), &[33, 34, 35, 36, 37]);
    assert_eq!(aux_string(&umi_recs[0], b"CB").as_deref(), Some("A1"));
    assert_eq!(aux_string(&umi_recs[0], b"CC").as_deref(), Some("CCCC"));

    let mut int_reader = Reader::from_path(&out_int).unwrap();
    let int_recs: Vec<Record> = int_reader.records().map(|r| r.unwrap()).collect();
    assert_eq!(int_recs.len(), 1);
    assert_eq!(int_recs[0].seq().as_bytes(), b"ACGGGGG");
    assert_eq!(int_recs[0].qual(), &[32, 33, 34, 20, 21, 22, 23]);
    assert!(aux_string(&int_recs[0], b"UR").is_none());
    assert_eq!(aux_string(&int_recs[0], b"CB").as_deref(), Some("A1"));

    let _ = fs::remove_dir_all(&dir);
}
