#!/usr/bin/env python3
"""Replace removePrecursor.pl: keep only reads mapping to mature tRNA region.

Usage: filter_mature_reads.py <pre_trnas.bed12> <input.sam> <input.fastq> [flank]

Writes qualifying FASTQ records to stdout (matching legacy behaviour).

Logic (matching legacy removePrecursor.pl exactly):
  - Load pre-tRNA BED12: build key as 'name(strand)', value is sum of block sizes
  - For each SAM alignment:
    - Parse CIGAR to compute insertions (I) and deletions (D)
    - end = start + read_length - 1 + D - I
    - If start > flank AND end <= tRNA_length - flankEnd: read maps to mature region
    - flankEnd = flank - 6 (accounts for CCACCA tail)
  - Extract qualifying reads from FASTQ and write to stdout
"""

import re
import sys
import gzip


def parse_cigar_indels(cigar_str):
    """Parse CIGAR string, return total insertions and deletions."""
    parts = re.split(r"([IMXD])", cigar_str)
    insertions = 0
    deletions = 0
    for i, part in enumerate(parts):
        if part == "I":
            insertions += int(parts[i - 1])
        elif part == "D":
            deletions += int(parts[i - 1])
    return insertions, deletions


def filter_mature_reads(bed12_path, sam_path, fastq_path, flank=50):
    flank_end = flank - 6  # CCACCA tail

    # Load pre-tRNA lengths from BED12
    trna_length = {}
    opener = gzip.open if bed12_path.endswith(".gz") else open
    with opener(bed12_path, "rt") as fh:
        for line in fh:
            fields = line.strip().split("\t")
            name = fields[3]
            strand = fields[5]
            key = f"{name}({strand})"
            block_sizes = [int(x) for x in fields[10].rstrip(",").split(",")]
            trna_length[key] = sum(block_sizes)

    # Scan SAM for reads mapping to mature region
    mature_reads = set()
    opener = gzip.open if sam_path.endswith(".gz") else open
    with opener(sam_path, "rt") as fh:
        for line in fh:
            fields = line.strip().split("\t")
            read_name = fields[0]
            ref_name = fields[2]
            start = int(fields[3])
            seq = fields[9]
            cigar = fields[5]

            ins, dels = parse_cigar_indels(cigar)
            end = start + len(seq) - 1 + dels - ins

            if ref_name in trna_length:
                if start > flank and end <= trna_length[ref_name] - flank_end:
                    mature_reads.add(read_name)

    # Extract qualifying reads from FASTQ
    fq_opener = gzip.open if fastq_path.endswith(".gz") else open
    with fq_opener(fastq_path, "rt") as fh:
        entry = []
        for line in fh:
            line = line.rstrip("\n")
            entry.append(line)
            if len(entry) == 4:
                header, seq, plus_line, qual = entry
                entry = []
                # Legacy splits on '@' — header is '@readname', so split gives ['', 'readname']
                read_id = header.split("@")[1]
                if read_id in mature_reads:
                    print(f"{header}\n{seq}\n{plus_line}\n{qual}")


if __name__ == "__main__":
    flank = int(sys.argv[4]) if len(sys.argv) > 4 else 50
    filter_mature_reads(sys.argv[1], sys.argv[2], sys.argv[3], flank)
