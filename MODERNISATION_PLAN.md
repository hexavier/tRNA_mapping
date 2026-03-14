# tRNA Quantification Pipeline — Modernisation Plan

## Goal

Rewrite the tRNA isodecoder quantification pipeline from this repo into a
portable, reproducible Nextflow pipeline with containerised dependencies.
The core algorithmic logic is preserved; the infrastructure is modernised.

---

## What to preserve (the actual science)

These are the algorithmic steps that must produce equivalent results:

1. **CCA tailing & pseudogene removal** (`addCCA.pl`)
   - Append "CCA" to each mature tRNA sequence
   - Filter out entries containing "pseudo" in the header

2. **Sequence clustering** (`clustering.pl`)
   - Group mature tRNAs with identical sequences
   - Produce: `cluster.fa` (representative seqs) and `clusterInfo.fa` (membership map with anticodon labels)

3. **Genome masking & artificial genome construction**
   - Mask tRNA loci in the reference genome
   - Extract pre-tRNAs with ±50 nt flanking (introns removed)
   - Concatenate masked genome + pre-tRNAs → artificial genome

4. **Read filtering after pre-mapping** (`removeGenomeMapper.pl`)
   - Discard reads that map to the genome portion (i.e., non-tRNA)
   - Logic: if a read ever maps to a non-pre-tRNA contig, discard it entirely

5. **Mature tRNA read selection** (`removePrecursor.pl`)
   - Keep reads mapping within the mature tRNA region (excluding ±50 nt flanking)
   - Accounts for CCA tail (flankEnd = flank - 6)

6. **Anticodon-aware multimapper resolution** (`distribute_reads.py`)
   - Unique reads (NH:i:1) → keep
   - Multimappers: if all hits share the same anticodon → keep one alignment
   - Multimappers spanning different anticodons → discard

7. **RPM computation with optional modification adjustment** (`compute_expression.py`)
   - Map clusters → anticodons via clusterInfo headers
   - Sum read counts per anticodon, normalise to RPM
   - Optionally: if a variant call falls within the anticodon triplet, redistribute
     a fraction of reads to the "alternative" anticodon based on alt allele frequency

8. **Aggregation across samples** (`extract_data.py`, `extract_modifications.py`)
   - Merge per-sample RPM into a single matrix (samples × anticodons)

---

## Architecture: Nextflow pipeline

### Proposed process graph

```
                    ┌─────────────────────────┐
                    │  PREPARE_REFERENCE       │  (run once)
                    │  - tRNAscan-SE           │
                    │  - mask genome           │
                    │  - build artificial genome│
                    │  - cluster mature tRNAs  │
                    │  - index references      │
                    └───────────┬──────────────┘
                                │
              ┌─────────────────┼─────────────────┐
              ▼                 ▼                  ▼
        ┌──────────┐     ┌──────────┐       ┌──────────┐
        │ SAMPLE 1 │     │ SAMPLE 2 │  ...  │ SAMPLE N │
        └────┬─────┘     └────┬─────┘       └────┬─────┘
             │                │                   │
             ▼                ▼                   ▼
      ┌─────────────────────────────────────────────────┐
      │  Per-sample processes (parallelised by Nextflow)│
      │                                                 │
      │  1. TRIM_READS        (fastp)                   │
      │  2. MAP_ARTIFICIAL    (bowtie2 or STAR)         │
      │  3. FILTER_TRNA_READS (Python: genome filter +  │
      │                        mature selection)        │
      │  4. MAP_CLUSTERS      (bowtie2 or STAR)         │
      │  5. RESOLVE_MULTIMAPPERS (Python: anticodon     │
      │                           resolution)           │
      │  6. CALL_MODIFICATIONS (bcftools) [optional]    │
      │  7. QUANTIFY          (Python: RPM per anticodon│
      │                        + optional mod adjust)   │
      └──────────────────────┬──────────────────────────┘
                             │
                             ▼
                   ┌───────────────────┐
                   │ AGGREGATE_RESULTS │
                   │ - merge RPM matrix│
                   │ - merge mod calls │
                   │ - QC report       │
                   └───────────────────┘
```

### File structure for the new pipeline

```
trna-quant-nf/
├── main.nf                     # Nextflow entry point
├── nextflow.config             # Profiles (docker, singularity, local)
├── modules/
│   ├── prepare_reference.nf    # tRNAscan, masking, clustering, indexing
│   ├── trim_reads.nf           # fastp (replaces BBduk)
│   ├── map_artificial.nf       # Map to artificial genome
│   ├── filter_trna_reads.nf    # Remove genome mappers + precursor reads
│   ├── map_clusters.nf         # Map to clustered tRNA reference
│   ├── resolve_multimappers.nf # Anticodon-aware multimapper handling
│   ├── call_modifications.nf   # bcftools variant calling (optional)
│   ├── quantify.nf             # RPM calculation
│   └── aggregate.nf            # Merge samples into matrix
├── bin/                        # Python scripts called by processes
│   ├── add_cca.py              # Replace addCCA.pl
│   ├── cluster_trnas.py        # Replace clustering.pl
│   ├── filter_genome_reads.py  # Replace removeGenomeMapper.pl
│   ├── filter_mature_reads.py  # Replace removePrecursor.pl
│   ├── resolve_multimappers.py # Replace distribute_reads.py
│   ├── compute_expression.py   # Replace compute_expression.py
│   └── aggregate_results.py    # Replace extract_data.py + extract_modifications.py
├── containers/
│   └── Dockerfile              # Single container with all deps
└── test/
    ├── test_data/              # Small synthetic test dataset
    └── test_profile.config     # Config for CI testing
```

---

## Tool replacements

| Original                  | Replacement          | Rationale                                       |
|---------------------------|----------------------|-------------------------------------------------|
| BBduk (trimming)          | **fastp**            | Faster, auto-detects adapters, built-in QC HTML |
| Segemehl (mapping)        | **Bowtie2**          | Widely available, handles short reads + mismatches well, `--very-sensitive` + `-k N` for multimappers |
| GATK3 UnifiedGenotyper    | **bcftools mpileup/call** | No license issues, actively maintained     |
| GATK3 ASEReadCounter      | **Custom Python on VCF + BAM** | Simple allele counting at known sites via pysam |
| GATK3 IndelRealigner      | **Drop entirely**    | Modern aligners handle indels; for ~70nt tRNAs this adds little value |
| Picard (various)          | **samtools** only    | samtools covers all needed BAM operations       |
| Perl scripts (6 scripts)  | **Python**           | Single language, easier maintenance             |
| SGE qsub                  | **Nextflow**         | Portable across local/SLURM/SGE/cloud           |
| FastQC                    | **fastp QC output**  | Built into the trimmer, one fewer dependency    |

### Container contents

Single Docker image containing:
- Python 3.11+ with: pysam, pandas, numpy
- Bowtie2
- samtools
- bcftools
- fastp
- bedtools
- tRNAscan-SE 2.0

---

## Rewrite plan: Python scripts in `bin/`

### `add_cca.py`
Replaces `addCCA.pl`. ~15 lines.
- Read FASTA
- Skip entries with "pseudo" in header
- Lowercase sequence, append "cca"
- Write FASTA

### `cluster_trnas.py`
Replaces `clustering.pl`. ~20 lines.
- Read FASTA into dict {sequence: [headers]}
- Write `cluster.fa`: one entry per unique sequence
- Write `clusterInfo.fa`: all headers mapped to their cluster ID

### `filter_genome_reads.py`
Replaces `removeGenomeMapper.pl`. ~25 lines.
- Load pre-tRNA contig names from FASTA headers
- First pass through SAM: flag reads that map to any non-pre-tRNA contig
- Second pass: output only reads not flagged
- Note: keep reads ≥ 30 nt or ≥ flank length (50)

### `filter_mature_reads.py`
Replaces `removePrecursor.pl`. ~30 lines.
- Load pre-tRNA lengths from BED12 (sum of block sizes)
- For each SAM alignment: check if read falls within mature region
  (start > flank AND end ≤ total_length - flankEnd, where flankEnd = flank - 6)
- Output qualifying read names
- Extract those reads from FASTQ

### `resolve_multimappers.py`
Replaces `distribute_reads.py`. ~40 lines. Core logic unchanged:
- Parse clusterInfo to build cluster→anticodon mapping
- Stream name-sorted SAM
- Unique reads → output directly
- Group multimapper hits by read name
- If all hits share one anticodon → output one alignment
- Otherwise → discard (or write to separate file)

### `compute_expression.py`
Replaces original. ~60 lines. Key changes:
- Remove hardcoded `iloc[66,:]` — dynamically determine tRNA count
- Same RPM logic: counts per cluster → sum by anticodon → divide by total × 1e6
- Modification adjustment: if using bcftools VCF + pysam allele counts,
  check if variant falls in anticodon triplet, redistribute proportionally
- Output: CSV with columns [anticodon, rpm, rpm_nomod]

### `aggregate_results.py`
Replaces `extract_data.py` + `extract_modifications.py`. ~30 lines.
- Glob all per-sample RPM CSVs
- Merge into wide matrix
- Optionally merge modification calls

---

## Key decisions

### Confirmed

1. **Aligner: Bowtie2**. "Bowtie2 was designed to align reads accurately and
   quickly and is the most frequently used aligner for tRNA-Seq" (Smith et al.,
   2024). Use `--very-sensitive -k 100 --no-unal` to capture multimappers for
   ~70 nt tRNA reads. SHRiMP is an alternative if alignment quality issues
   arise, but Bowtie2 is the established default for this application.

### Still to confirm

2. **Modification calling**: Is this needed for your use case? If you only want
   relative isodecoder abundances, the modification redistribution step can be
   skipped entirely, which removes the bcftools/pysam dependency from the
   per-sample path.

3. **Pre-mapping strategy**: The artificial genome approach (masked genome +
   pre-tRNAs) is clever but complex. An alternative is to simply map to the
   full genome first, extract reads mapping to tRNA loci, then remap to
   clusters. This is conceptually simpler but may behave differently for reads
   at tRNA locus boundaries. Recommend keeping the original approach for now.

4. **tRNAscan-SE in the pipeline or external input**: Running tRNAscan-SE is
   slow and only needed once per genome. Could be a separate workflow or accept
   pre-computed BED12 as input.

5. **Output format**: Current output is CSV. Consider also outputting a
   MultiQC-compatible report and/or an AnnData/h5ad object if downstream
   analysis is in Python.

---

## Testing strategy

1. **Unit tests for each Python script in `bin/`**
   - Synthetic FASTA/SAM inputs with known expected outputs
   - Test edge cases: empty files, single-read SAM, reads spanning anticodon boundaries

2. **Integration test with small synthetic dataset**
   - ~100 synthetic reads mapping to 3-4 tRNA clusters
   - Known ground truth RPM values
   - Run full pipeline, assert output matches

3. **Concordance test against original pipeline**
   - Run both pipelines on the same real small RNA-seq sample
   - Compare RPM vectors (Spearman correlation should be > 0.95)
   - Document any differences arising from aligner choice

---

## Implementation order

1. Write Python `bin/` scripts (replace all Perl + fix Python issues)
2. Write Nextflow `modules/` (one process per step)
3. Wire up `main.nf` with channels
4. Build Docker container
5. Test on synthetic data
6. Test on one real sample, compare to original pipeline output
7. Run on full dataset
