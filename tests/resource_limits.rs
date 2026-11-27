use std::io::{BufWriter, Write};
use std::process::Command;

#[test]
fn transitive_chain_stops_at_stage_budget_without_publishing_partial_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("chain.pairs");
    let output = dir.path().join("dedup.pairs");
    let mut writer = BufWriter::new(std::fs::File::create(&input).unwrap());
    let padding = "x".repeat(1024);
    for i in 1..=60_000 {
        writeln!(writer, "{i}\tchr1\t{i}\tchr1\t{i}\t+\t-\tUU\t{padding}").unwrap();
    }
    writer.flush().unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
        .args(["dedup", "--memory", "64M", "--threads", "1", "-o"])
        .arg(&output)
        .arg(&input)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert_eq!(result.status.code(), Some(5), "{stderr}");
    assert!(stderr.contains("stage budget"), "{stderr}");
    assert!(!output.exists());
}
