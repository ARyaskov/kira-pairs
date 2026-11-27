use std::process::Command;

const HEADER: &str = concat!(
    "## pairs format v1.0.0\n#sorted: chr1-chr2-pos1-pos2\n#shape: whole matrix\n",
    "#chromosomes: chr1 chr2\n#chromsize: chr1 100\n#chromsize: chr2 200\n",
    "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n",
);

#[test]
fn flip_updates_shape_and_mate_order_and_only_clears_sort_when_a_key_changes() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.pairs");
    let chroms = dir.path().join("chrom.sizes");
    let scratch = dir.path().join("scratch");
    std::fs::write(&chroms, "chr2\t202\nchr1\t101\n").unwrap();

    let run = |body| {
        std::fs::write(&input, format!("{HEADER}{body}")).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
            .arg("flip")
            .arg(&input)
            .arg("-c")
            .arg(&chroms)
            .arg("--tmpdir")
            .arg(&scratch)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        assert_eq!(scratch.read_dir().unwrap().count(), 0);
        String::from_utf8(result.stdout).unwrap()
    };
    let prefix = "prefix\tchr1\t1\tchr1\t2\t+\t-\tUU\n";
    let last = "last\tchr2\t1\tchr1\t50\t-\t+\tUU\n";
    let changed = format!("{prefix}middle\tchr1\t9\tchr2\t50\t+\t-\tUR\n{last}");
    let actual = run(changed);
    assert!(actual.contains("#sorted: none\n"));
    assert!(actual.contains("#shape: upper triangle\n"));
    assert!(
        actual.contains("#chromosomes: chr2 chr1\n#chromsize: chr2 200\n#chromsize: chr1 100\n")
    );
    assert!(actual.ends_with(&format!(
        "{prefix}middle\tchr2\t50\tchr1\t9\t-\t+\tRU\n{last}"
    )));

    let unchanged = format!("{prefix}{last}");
    let actual = run(unchanged.clone());
    assert!(actual.contains("#sorted: chr1-chr2-pos1-pos2\n"));
    assert!(actual.contains("#shape: upper triangle\n"));
    assert!(actual.ends_with(&unchanged));
}
