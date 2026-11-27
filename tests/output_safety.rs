use std::path::Path;
use std::process::Command;

const HEADER: &str =
    "## pairs format v1.0.0\n#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n";

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
}

#[test]
fn sort_can_replace_its_input_without_losing_rows() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("contacts.pairs");
    let later = "later\tchr2\t3\tchr2\t5\t+\t-\tUU";
    let earlier = "earlier\tchr1\t1\tchr1\t2\t+\t-\tUU";
    std::fs::write(&path, format!("{HEADER}{later}\n{earlier}\n")).unwrap();
    let output = cli()
        .arg("sort")
        .arg(&path)
        .arg("-o")
        .arg(&path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let actual = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        actual
            .lines()
            .filter(|l| !l.starts_with('#'))
            .collect::<Vec<_>>(),
        [earlier, later]
    );
}

#[test]
fn sort_does_not_publish_partial_output_after_bad_input() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("invalid.pairs");
    let output = dir.path().join("existing.pairs");
    std::fs::write(&input, format!("{HEADER}broken\trow\n")).unwrap();
    std::fs::write(&output, "original").unwrap();
    let result = cli()
        .arg("sort")
        .arg(&input)
        .arg("-o")
        .arg(&output)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert_eq!(std::fs::read_to_string(&output).unwrap(), "original");
    assert_eq!(dir.path().read_dir().unwrap().count(), 2);
}

#[test]
fn parse_and_select_reject_aliased_destinations() {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("existing.pairs");
    let alias = dir.path().join("./existing.pairs");
    std::fs::write(&output, "original").unwrap();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let commands = [
        cli()
            .arg("parse")
            .arg(fixture.join("hic.bam"))
            .arg("-c")
            .arg(fixture.join("hic.chrom.sizes"))
            .arg("--output-stats")
            .arg(&alias)
            .arg("-o")
            .arg(&output)
            .output()
            .unwrap(),
        cli()
            .args(["select", "pos1 < 200"])
            .arg(fixture.join("small.pairs"))
            .arg("--output-rest")
            .arg(&alias)
            .arg("-o")
            .arg(&output)
            .output()
            .unwrap(),
    ];
    for result in commands {
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success());
        assert!(stderr.contains("target the same destination"), "{stderr}");
        assert!(result.stdout.is_empty());
        assert_eq!(std::fs::read_to_string(&output).unwrap(), "original");
    }
}
