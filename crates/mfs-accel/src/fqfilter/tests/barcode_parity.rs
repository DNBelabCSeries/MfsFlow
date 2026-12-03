use super::*;

#[test]
fn fixed_barcodes_match_raw_bam_correction() {
    use crate::correct_bc::{self, CorrectBcArgs};
    use serde_json::json;

    let dir = temp_dir("fixed_barcodes");
    let idmap = dir.join("id.tsv");
    fs::write(&idmap, "wellID\tUMI\tInternal\nA1\tAAAA\tCCCC\n").unwrap();
    let groups: Vec<_> = ["aaaa", "CCCC", "GGGG"]
        .iter()
        .enumerate()
        .map(|(index, barcode)| {
            let r1 = dir.join(format!("{index}_r1.fq"));
            let r2 = dir.join(format!("{index}_r2.fq"));
            fs::write(
                &r1,
                format!("@pair{index}\nACGTTTAAAACGT\n+\nIIIIIIIIIIIII\n"),
            )
            .unwrap();
            fs::write(&r2, format!("@pair{index}\nACGTACGT\n+\nIIIIIIII\n")).unwrap();
            json!({"files": [r1, r2], "fixed_bc": barcode})
        })
        .collect();
    let raw = dir.join("raw.bam");
    let mut spec = json!({
        "groups": groups,
        "base_definitions": [{"UMI": [[1,4]], "cDNA": [[5,13]]}, {"cDNA":[[1,8]]}],
        "patterns": [null, null],
        "bc_filter": [4,5],
        "umi_filter": [3,5],
        "out_bam": raw,
        "out_bc_stats": dir.join("raw.bc"),
        "out_q30_stats": dir.join("raw.q30"),
    });
    let spec_path = dir.join("spec.json");
    fs::write(&spec_path, spec.to_string()).unwrap();
    run(FqfilterArgs {
        spec: spec_path.clone(),
        split_fixed_barcodes: false,
    })
    .unwrap();

    let expected_umi = dir.join("expected.umi.bam");
    let expected_int = dir.join("expected.int.bam");
    let binmap = dir.join("empty.tsv");
    fs::write(&binmap, "").unwrap();
    correct_bc::run(CorrectBcArgs {
        input: raw,
        out_umi: expected_umi.clone(),
        out_internal: expected_int.clone(),
        binmap,
        idmap: Some(idmap.clone()),
        drop_unassigned: false,
        unused_stats_out: None,
        threads: 2,
    })
    .unwrap();
    let read_all = |path: &Path| {
        let mut bam = Reader::from_path(path).unwrap();
        bam.records()
            .map(|record| {
                let record = record.unwrap();
                (
                    record.qname().to_vec(),
                    record.flags(),
                    record.seq().as_bytes(),
                    record.qual().to_vec(),
                    record
                        .aux_iter()
                        .map(|tag| format!("{:?}", tag.unwrap()))
                        .collect::<Vec<_>>(),
                )
            })
            .collect::<Vec<_>>()
    };
    let direct_umi = dir.join("direct.umi.bam");
    let direct_int = dir.join("direct.int.bam");
    spec["out_bam"] = json!(direct_umi);
    spec["out_bams"] = json!([direct_umi]);
    spec["fixed_barcode_split"] = json!({"idmap": idmap, "out_internal_bams": [direct_int]});
    spec["out_bc_stats"] = json!(dir.join("direct.bc"));
    spec["out_q30_stats"] = json!(dir.join("direct.q30"));
    spec["threads"] = json!(4);
    fs::write(&spec_path, spec.to_string()).unwrap();

    assert_eq!(read_all(&expected_umi).len(), 4);
    assert_eq!(read_all(&expected_int).len(), 2);
    for streaming in [false, true] {
        if streaming {
            run_stream(FqfilterStreamArgs {
                spec: spec_path.clone(),
                split_fixed_barcodes: true,
            })
            .unwrap();
        } else {
            run(FqfilterArgs {
                spec: spec_path.clone(),
                split_fixed_barcodes: true,
            })
            .unwrap();
        }
        assert_eq!(read_all(&direct_umi), read_all(&expected_umi));
        assert_eq!(read_all(&direct_int), read_all(&expected_int));
        let barcode_counts = |path| {
            fs::read_to_string(dir.join(path))
                .unwrap()
                .lines()
                .map(str::to_owned)
                .collect::<std::collections::BTreeSet<_>>()
        };
        assert_eq!(barcode_counts("raw.bc"), barcode_counts("direct.bc"));
        assert_eq!(
            fs::read(dir.join("raw.q30")).unwrap(),
            fs::read(dir.join("direct.q30")).unwrap()
        );
    }
    fs::remove_dir_all(dir).unwrap();
}
