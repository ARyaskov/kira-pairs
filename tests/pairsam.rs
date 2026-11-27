use std::process::Command;

#[test]
fn dedup_marks_all_embedded_alignments_and_respects_no_mark_dups() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.pairsam");
    let dups = dir.path().join("duplicates.pairsam");
    const SEP: &str = "\x19";
    let alignment = |id: &str, flag: u16, pair_type: &str| {
        [
            id,
            &flag.to_string(),
            "chr1",
            "10",
            "60",
            "1M",
            "*",
            "0",
            "0",
            "A",
            "I",
            &format!("Yt:Z:{pair_type}"),
        ]
        .join(SEP)
    };
    let row = |id, pair_type, flags: [u16; 3]| {
        format!(
            "{id}\tchr1\t10\tchr1\t100\t+\t-\t{pair_type}\t{}{SEP}NEXT_SAM{SEP}{}\t{}",
            alignment(id, flags[0], pair_type),
            alignment(id, flags[1], pair_type),
            alignment(id, flags[2], pair_type)
        )
    };
    let header = "## pairs format v1.0.0\n#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type sam1 sam2";
    std::fs::write(
        &input,
        format!(
            "{header}\n{}\n{}\n",
            row("parent", "UU", [99, 2147, 147]),
            row("dup", "UU", [99, 2147, 147])
        ),
    )
    .unwrap();
    for (flag, pair_type, flags) in [
        ("--mark-dups", "DD", [1123, 3171, 1171]),
        ("--no-mark-dups", "UU", [99, 2147, 147]),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
            .args(["dedup", flag, "--output-dups"])
            .arg(&dups)
            .arg(&input)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let actual = std::fs::read_to_string(&dups).unwrap();
        assert_eq!(actual.lines().last().unwrap(), row("dup", pair_type, flags));
    }
}
