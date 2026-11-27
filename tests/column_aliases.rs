use std::process::Command;

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
}

#[test]
fn accepts_4dn_column_names_and_keeps_them_in_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.pairs");
    let columns = "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2";
    let body = "mapped\tchr1\t5\tchr2\t9\t+\t-\n";
    std::fs::write(&input, format!("## pairs format v1.0\n{columns}\n{body}")).unwrap();

    let selection = cli()
        .args([
            "select",
            "chrom1 == chr1 and chrom2 == chr2 and COLS[1] == 1",
            "--type-cast",
            "chrom1",
            "int",
        ])
        .arg(&input)
        .output()
        .unwrap();
    // The cast must resolve through the alias. It is applied to the original
    // text field, so chromosome names should fail integer conversion.
    assert!(!selection.status.success());
    assert!(String::from_utf8_lossy(&selection.stderr).contains("int"));

    let selection = cli()
        .args(["select", "chrom1 == chr1 and chrom2 == chr2"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        selection.status.success(),
        "{}",
        String::from_utf8_lossy(&selection.stderr)
    );
    let text = String::from_utf8(selection.stdout).unwrap();
    assert!(text.contains(columns));
    assert!(text.ends_with(body));
}

#[test]
fn mixed_aliases_flip_together_and_duplicate_representations_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.pairs");
    let chroms = dir.path().join("chrom.sizes");
    std::fs::write(&chroms, "chr1\t100\nchr2\t200\n").unwrap();
    let columns = "#columns: readID chr1 pos1 chrom2 pos2 strand1 strand2";
    std::fs::write(
        &input,
        format!("## pairs format v1.0\n{columns}\nswap\tchr2\t3\tchr1\t7\t-\t+\n"),
    )
    .unwrap();
    let result = cli()
        .arg("flip")
        .arg(&input)
        .arg("-c")
        .arg(&chroms)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = String::from_utf8(result.stdout).unwrap();
    assert!(text.contains(columns));
    assert!(text.ends_with("swap\tchr1\t7\tchr2\t3\t+\t-\n"));

    std::fs::write(&input, format!("## pairs format v1.0\n{columns} chrom1\n")).unwrap();
    let result = cli().arg("sort").arg(&input).output().unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("ambiguous chromosome column chrom1"));
}
