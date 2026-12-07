use std::process::Command;

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
}

#[test]
fn yaml_merge_requires_and_preserves_an_explicit_filter() {
    let dir = tempfile::tempdir().unwrap();
    let first = dir.path().join("first.yaml");
    let second = dir.path().join("second.yaml");
    std::fs::write(&first, "no_filter:\n  total: 100\nstrict:\n  total: 2\n").unwrap();
    std::fs::write(&second, "strict:\n  total: 3\nno_filter:\n  total: 100\n").unwrap();
    let merge = |extra: &[&str]| {
        cli()
            .args(["stats", "--merge", "--yaml"])
            .args(extra)
            .arg(&first)
            .arg(&second)
            .output()
            .unwrap()
    };

    let ambiguous = merge(&[]);
    assert!(!ambiguous.status.success());
    assert!(ambiguous.stdout.is_empty());
    let stderr = String::from_utf8_lossy(&ambiguous.stderr);
    assert!(
        stderr.contains("multiple filters") && stderr.contains("--merge-filter"),
        "{stderr}"
    );

    let invalid = merge(&["--merge-filter", "missing"]);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("no filter \"missing\""));

    let selected = merge(&["--merge-filter", "strict"]);
    assert!(
        selected.status.success(),
        "{}",
        String::from_utf8_lossy(&selected.stderr)
    );
    let (name, stats) = kira_pairs::stats::format::parse_yaml_filter(
        std::str::from_utf8(&selected.stdout).unwrap(),
        "merged output",
        None,
    )
    .unwrap();
    assert_eq!(name, "strict");
    assert_eq!(stats.total, 5);
}

#[test]
fn yaml_merge_rejects_differently_named_single_filters() {
    let dir = tempfile::tempdir().unwrap();
    let first = dir.path().join("first.yaml");
    let second = dir.path().join("second.yaml");
    std::fs::write(&first, "one:\n  total: 2\n").unwrap();
    std::fs::write(&second, "two:\n  total: 3\n").unwrap();
    let output = cli()
        .args(["stats", "--merge", "--yaml"])
        .arg(first)
        .arg(second)
        .output()
        .unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("cannot merge different YAML stats filters"),
        "{stderr}"
    );
}
