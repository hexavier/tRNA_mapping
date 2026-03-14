#!/usr/bin/env python3
"""Replace removeGenomeMapper.pl: discard reads that map to the genome.

Usage: filter_genome_reads.py <pre_trnas.fa> <input.sam> <output.sam> [flank]

Logic (matching legacy removeGenomeMapper.pl exactly):
  - Load pre-tRNA contig names from FASTA headers
  - For each SAM alignment:
    - If the read sequence length >= 30 (or >= flank):
      - If the alignment target is NOT a pre-tRNA contig, flag the read
        for removal (it mapped to the genome)
    - Reads shorter than 30 are never flagged
  - A read is discarded if ANY of its alignments hit a non-pre-tRNA contig
  - Output all SAM lines for reads that were never flagged
"""

import sys


def filter_genome_reads(pretrna_fa, sam_in, sam_out, flank=50):
    # Load pre-tRNA contig names
    pretrna_ids = set()
    with open(pretrna_fa) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                pretrna_ids.add(line[1:])

    # First pass: determine which reads map to non-pre-tRNA contigs
    read_flag = {}  # 0 = keep, 1 = discard
    sam_lines = []
    min_len = min(flank, 30)  # effectively 30 since flank=50

    with open(sam_in) as fh:
        for line in fh:
            line = line.rstrip("\n")
            sam_lines.append(line)

            fields = line.split("\t")
            read_name = fields[0]
            ref_name = fields[2]
            seq = fields[9]

            if len(seq) >= min_len:
                if read_name not in read_flag:
                    read_flag[read_name] = 0
                if ref_name not in pretrna_ids:
                    read_flag[read_name] = 1
            else:
                if read_name not in read_flag:
                    read_flag[read_name] = 0

    # Second pass: output reads that were never flagged
    with open(sam_out, "w") as fh:
        for line in sam_lines:
            fields = line.split("\t")
            read_name = fields[0]
            if read_flag[read_name] == 0:
                fh.write(line + "\n")


if __name__ == "__main__":
    flank = int(sys.argv[4]) if len(sys.argv) > 4 else 50
    filter_genome_reads(sys.argv[1], sys.argv[2], sys.argv[3], flank)
