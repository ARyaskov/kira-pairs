use std::process::Command;

#[test]
fn chromosome_subset_only_changes_the_selected_header() {
    let dir = tempfile::tempdir().unwrap();
    let pairs = dir.path().join("input.pairs");
    let chroms = dir.path().join("subset.txt");
    let rest = dir.path().join("rest.pairs");
    std::fs::write(&chroms, "chr1\n").unwrap();
    std::fs::write(
        &pairs,
        concat!(
            "## pairs format v1.0.0\n#chromosomes: chr1 chr2\n",
            "#chromsize: chr1 100\n#chromsize: chr2 200\n",
            "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type note\n",
            "kept\tchr1\t1\tchr1\t5\t+\t-\tUU\tfirst\n",
            "rejected\tchr1\t1\tchr2\t5\t+\t-\tUU\tsecond\n",
        ),
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
        .args(["select", "pos1 > 0"])
        .arg(&pairs)
        .arg("--chrom-subset")
        .arg(&chroms)
        .args(["--remove-columns", "note", "--output-rest"])
        .arg(&rest)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );

    let selected = String::from_utf8(result.stdout).unwrap();
    let rejected = std::fs::read_to_string(rest).unwrap();
    assert!(selected.contains("#chromosomes: chr1\n"));
    assert!(!selected.contains("#chromsize: chr2"));
    assert!(rejected.contains("#chromosomes: chr1 chr2\n"));
    assert!(rejected.contains("#chromsize: chr2 200\n"));
    for (text, row) in [
        (&selected, "kept\tchr1\t1\tchr1\t5\t+\t-\tUU"),
        (&rejected, "rejected\tchr1\t1\tchr2\t5\t+\t-\tUU"),
    ] {
        assert!(
            text.contains("#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n")
        );
        assert_eq!(text.lines().last(), Some(row));
    }
}
