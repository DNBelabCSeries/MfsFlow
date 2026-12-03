use super::*;

#[test]
fn common_arguments_are_valid() {
    let cli = Cli::try_parse_from([
        "mfs-stitcher",
        "--input",
        "input.bam",
        "--output",
        "output.bam",
        "--gtf",
        "genes.gtf",
        "--threads",
        "8",
    ])
    .unwrap();

    validate_cli(&cli).unwrap();
}

#[test]
fn index_only_rejects_stitching_outputs() {
    let cli = Cli::try_parse_from([
        "mfs-stitcher",
        "--gtf",
        "genes.gtf",
        "--index-only",
        "reference",
        "--matrix-out",
        "matrix",
    ])
    .unwrap();

    assert!(validate_cli(&cli).is_err());
}

#[test]
fn precomputed_isoform_indexes_must_be_a_pair() {
    let cli = Cli::try_parse_from([
        "mfs-stitcher",
        "--input",
        "input.bam",
        "--output",
        "output.bam",
        "--gtf",
        "genes.gtf",
        "--isoform",
        "isoform.json.gz",
    ])
    .unwrap();

    assert!(validate_cli(&cli).is_err());
}
