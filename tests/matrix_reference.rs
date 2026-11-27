use std::path::Path;
use std::process::Command;

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
}

#[test]
fn process_rejects_inconsistent_matrix_reference_before_publishing() {
    let dir = tempfile::tempdir().unwrap();
    let chroms = dir.path().join("matrix.chrom.sizes");
    let matrix = dir.path().join("matrix.tsv");
    let pairs = dir.path().join("output.pairs");
    std::fs::write(&chroms, "chr1\t4999999\n").unwrap();
    std::fs::write(&matrix, "original matrix").unwrap();
    std::fs::write(&pairs, "original pairs").unwrap();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/hic.bam");
    let output = cli()
        .arg("process")
        .arg(fixture)
        .arg("-c")
        .arg(&chroms)
        .arg("--output-pairs")
        .arg(&pairs)
        .arg("--output-bins")
        .arg(&matrix)
        .args(["-r", "100000"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("reference length mismatch for chr1"),
        "{stderr}"
    );
    assert!(
        stderr.contains("5000000 bp") && stderr.contains("4999999 bp"),
        "{stderr}"
    );
    assert_eq!(std::fs::read_to_string(matrix).unwrap(), "original matrix");
    assert_eq!(std::fs::read_to_string(pairs).unwrap(), "original pairs");
}

#[test]
fn bin_checks_metadata_and_reports_contigs_excluded_by_a_subset() {
    let dir = tempfile::tempdir().unwrap();
    let chroms = dir.path().join("matrix.chrom.sizes");
    let pairs = dir.path().join("input.pairs");
    std::fs::write(
        &pairs,
        concat!(
            "## pairs format v1.0.0\n#chromsize: chr1 105\n#chromsize: omitted 100\n",
            "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n",
            "kept\tchr1\t1\tchr1\t105\t+\t-\tUU\n",
            "excluded\tchr1\t1\tomitted\t1\t+\t-\tUU\n"
        ),
    )
    .unwrap();
    let bin = || {
        cli()
            .arg("bin")
            .arg(&pairs)
            .arg("-c")
            .arg(&chroms)
            .args(["-r", "100"])
            .output()
            .unwrap()
    };
    std::fs::write(&chroms, "chr1\t104\n").unwrap();
    let output = bin();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("reference length mismatch for chr1"));
    assert!(output.stdout.is_empty());
    std::fs::write(&chroms, "chr1\t105\n").unwrap();
    let output = bin();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    assert!(
        stderr.contains("absent from chrom.sizes): omitted"),
        "{stderr}"
    );
    assert_eq!(output.stdout, b"0\t1\t1\n");
}
