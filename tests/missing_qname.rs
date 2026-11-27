use std::process::Command;

use noodles_sam::alignment::{RecordBuf, io::Write as _};

const SAM: &str = concat!(
    "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:100\n",
    "good\t99\tchr1\t1\t60\t1M\t=\t50\t50\tA\tI\n",
    "good\t147\tchr1\t50\t60\t1M\t=\t1\t-50\tA\tI\n",
    "*\t99\tchr1\t3\t60\t1M\t=\t55\t53\tA\tI\n",
    "*\t147\tchr1\t55\t60\t1M\t=\t3\t-53\tA\tI\n",
);

#[test]
fn rejects_missing_qname_in_sam_and_bam_before_publishing() {
    let dir = tempfile::tempdir().unwrap();
    let chroms = dir.path().join("chrom.sizes");
    let sam = dir.path().join("input.sam");
    let bam = dir.path().join("input.bam");
    let output = dir.path().join("output.pairs");
    std::fs::write(&chroms, "chr1\t100\n").unwrap();
    std::fs::write(&sam, SAM).unwrap();
    std::fs::write(&output, "original").unwrap();

    let mut reader = noodles_sam::io::Reader::new(SAM.as_bytes());
    let header = reader.read_header().unwrap();
    let mut writer = noodles_bam::io::Writer::new(std::fs::File::create(&bam).unwrap());
    writer.write_header(&header).unwrap();
    let mut record = RecordBuf::default();
    while reader.read_record_buf(&header, &mut record).unwrap() > 0 {
        writer.write_alignment_record(&header, &record).unwrap();
    }
    writer.try_finish().unwrap();
    drop(writer);

    for (command, option, path, format) in [
        ("parse", "-o", &sam, "SAM"),
        ("process", "--output-pairs", &bam, "BAM"),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-pairs"))
            .arg(command)
            .arg(path)
            .arg("-c")
            .arg(&chroms)
            .arg(option)
            .arg(&output)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(result.stdout.is_empty());
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            stderr.contains(&format!("missing QNAME in {format} record 3")),
            "{stderr}"
        );
        assert_eq!(std::fs::read_to_string(&output).unwrap(), "original");
    }
}
