#!/usr/bin/env python3
"""Round-trip CLI outputs through Pairix, Cooler and samtools."""

import argparse
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

import cooler
import pypairix


def run(*args, input=None):
    result = subprocess.run(args, input=input, capture_output=True)
    if result.returncode:
        raise RuntimeError(f"{args[0]} failed ({result.returncode}): {result.stderr.decode(errors='replace')}")
    return result.stdout


def check_pairs_and_pixels(kira, root):
    chromsizes = root / "chrom.sizes"
    chromsizes.write_text("chr1\t105\nchr2\t105\nchr10\t205\n")
    header = (
        "## pairs format v1.0\n#sorted: none\n#shape: upper triangle\n"
        "#chromsize: chr1 105\n#chromsize: chr2 105\n#chromsize: chr10 205\n"
        "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type\n"
    )
    rows = [
        "b\tchr2\t105\tchr10\t1\t+\t-\tUU",
        "c\tchr10\t101\tchr10\t205\t+\t-\tUU",
        "a\tchr1\t1\tchr2\t105\t+\t-\tUU",
        "d\tchr1\t105\tchr10\t205\t+\t-\tUU",
    ]
    pairs = root / "contacts.pairs.gz"
    run(kira, "sort", "-o", pairs, input=(header + "\n".join(rows) + "\n").encode())
    with gzip.open(pairs, "rt") as text:
        lines = text.read().splitlines()
    assert [line for line in lines if line.startswith("#sorted:")] == ["#sorted: chr1-chr2-pos1-pos2"]
    assert [line.split("\t")[0] for line in lines if not line.startswith("#")] == ["d", "a", "c", "b"]
    assert "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type" in lines
    pypairix.build_index(str(pairs), "pairs")
    assert Path(f"{pairs}.px2").is_file()
    index = pypairix.open(str(pairs))
    assert list(index.querys2D("chr2:1-105|chr10:1-205")) == [rows[0].split("\t")]
    print("PASS Pairix index and cross-chromosome query")

    expected_bins = [
        ("chr1", 0, 100), ("chr1", 100, 105),
        ("chr2", 0, 100), ("chr2", 100, 105),
        ("chr10", 0, 100), ("chr10", 100, 200), ("chr10", 200, 205),
    ]
    expected_pixels = [(0, 3, 1), (1, 6, 1), (3, 4, 1), (5, 6, 1)]
    for fmt in ("coo", "bg2"):
        table = root / f"pixels.{fmt}.tsv.gz"
        bins = root / f"bins.{fmt}.bed"
        matrix = root / f"{fmt}.cool"
        run(kira, "bin", pairs, "-c", chromsizes, "-r", "100", "--format", fmt,
            "-o", table, "--bins-out", bins)
        run(sys.executable, "-m", "cooler", "load", "-f", fmt, bins, table, matrix)
        result = cooler.Cooler(str(matrix))
        assert list(result.bins()[:].itertuples(index=False, name=None)) == expected_bins
        assert list(result.pixels()[:].itertuples(index=False, name=None)) == expected_pixels
        print(f"PASS Cooler {fmt} bin and pixel tables")


def check_samtools(kira, samtools, root):
    fasta = root / "reference.fa"
    fasta.write_text(">chr1\n" + "A" * 105 + "\n")
    run(samtools, "faidx", fasta)
    sam = root / "alignments.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:105\n"
        "pair\t99\tchr1\t1\t60\t10M\t=\t41\t50\tAAAAAAAAAA\tIIIIIIIIII\n"
        "pair\t147\tchr1\t41\t60\t10M\t=\t1\t-50\tAAAAAAAAAA\tIIIIIIIIII\n"
    )
    cram = root / "alignments.cram"
    run(samtools, "view", "-C", "-T", fasta, "-o", cram, sam)
    bam = run(samtools, "view", "-b", "-T", fasta, cram)
    collated = run(samtools, "collate", "-Ou", "-", input=bam)
    result = run(kira, "parse", "-c", root / "chrom.sizes", "--drop-sam", input=collated)
    rows = [row for row in result.splitlines() if not row.startswith(b"#")]
    assert rows == [b"pair\tchr1\t1\tchr1\t50\t+\t-\tUU"]
    print("PASS samtools CRAM decoding and QNAME collation")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kira", required=True)
    parser.add_argument("--samtools", default="samtools")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="kira-interop-") as work:
        root = Path(work)
        check_pairs_and_pixels(args.kira, root)
        check_samtools(args.kira, args.samtools, root)


if __name__ == "__main__":
    main()
