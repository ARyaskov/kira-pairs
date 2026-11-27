use std::io::Write;
use std::process::{Command, Stdio};

#[test]
fn extra_columns_support_stable_signed_integer_order() {
    let rows = [
        ("ten", "10"),
        ("old-two", "2"),
        ("missing", "."),
        ("minus-two", "-2"),
        ("large", "184467440737095516160"),
        ("zero", "-0"),
        ("new-two", "+002"),
        ("minus-ten", "-10"),
    ];
    let input = format!(
        "## pairs format v1.0.0\n#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type score\n{}\n",
        rows.map(|(id, score)| format!("{id}\tchr1\t1\tchr1\t2\t+\t-\tUU\t{score}"))
            .join("\n"),
    );
    for (spec, expected) in [
        (
            "score",
            [
                "new-two",
                "zero",
                "minus-ten",
                "minus-two",
                "missing",
                "ten",
                "large",
                "old-two",
            ],
        ),
        (
            "score:int",
            [
                "minus-ten",
                "minus-two",
                "zero",
                "old-two",
                "new-two",
                "ten",
                "large",
                "missing",
            ],
        ),
    ] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
            .args(["sort", "--extra-col", spec])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .take()
            .unwrap()
            .write_all(input.as_bytes())
            .unwrap();
        let result = child.wait_with_output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let output = String::from_utf8(result.stdout).unwrap();
        let ids: Vec<_> = output
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split_once('\t').unwrap().0)
            .collect();
        assert_eq!(ids, expected);
    }
}
