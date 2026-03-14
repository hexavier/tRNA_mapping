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

### Process graph

```
     genome.fa ──┐                    ┌── pre-computed reference bundle
                 ▼                    ▼
          ┌─────────────────────────────────────┐
          │  PREPARE_REFERENCE (sub-workflow)    │
          │  Only runs if genome.fa provided;    │
          │  skipped if pre-computed bundle given │
          │                                      │
          │  1. TRNASCAN_SE  (predict tRNA genes)│
          │  2. MASK_GENOME  (bedtools maskfasta)│
          │  3. BUILD_PRETRNA (extract ±50nt,    │
          │                    remove introns)   │
          │  4. BUILD_ARTIFICIAL (cat masked +   │
          │                      pre-tRNAs)      │
          │  5. ADD_CCA      (Python: CCA tail,  │
          │                   filter pseudogenes)│
          │  6. CLUSTER      (Python: group      │
          │                   identical seqs)    │
          │  7. INDEX        (bowtie2-build,     │
          │                   samtools faidx)    │
          └──────────────┬──────────────────────┘
                         │ reference bundle
                         ▼
   sample_1.fq ──┐  sample_2.fq ──┐       sample_N.fq ──┐
                  ▼                ▼                      ▼
      ┌──────────────────────────────────────────────────────┐
      │  Per-sample processes (parallelised by Nextflow)     │
      │                                                      │
      │  1. TRIM_READS         (fastp)                       │
      │  2. MAP_ARTIFICIAL     (bowtie2 → artificial genome) │
      │  3. FILTER_GENOME      (Python: discard non-tRNA)    │
      │  4. FILTER_MATURE      (Python: keep mature only)    │
      │  5. MAP_CLUSTERS       (bowtie2 → clustered tRNAs)   │
      │  6. RESOLVE_MULTIMAPPERS (Python: anticodon-aware)   │
      │  7. CALL_MODIFICATIONS (bcftools) ──── if enabled    │
      │  8. COUNT_ALLELES      (Python/pysam) ─ if enabled   │
      │  9. QUANTIFY           (Python: RPM per anticodon,   │
      │                         + mod redistribution if on)  │
      └──────────────────────┬───────────────────────────────┘
                             │ per-sample RPMs + QC logs
                             ▼
                   ┌───────────────────────┐
                   │ AGGREGATE_RESULTS     │
                   │ - merge RPM matrix    │
                   │ - merge mod calls     │
                   │ - MultiQC HTML report │
                   └───────────────────────┘
```

### Pipeline parameters

```
// Input (one of these two is required)
params.genome_fasta   = null    // Path to genome FASTA → runs PREPARE_REFERENCE
params.trna_reference = null    // Path to pre-computed bundle → skips preparation

// Samples
params.input          = null    // Samplesheet CSV: sample_id, fastq_1, [fastq_2]

// Options
params.skip_modification_calling = false  // Set true to skip mod calling
params.outdir         = './results'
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

## Key decisions — all confirmed

1. **Aligner: Bowtie2**. "Bowtie2 was designed to align reads accurately and
   quickly and is the most frequently used aligner for tRNA-Seq" (Smith et al.,
   2024). SHRiMP is an alternative if alignment quality issues arise, but
   Bowtie2 is the established default for this application.

   **Optimised parameters for anticodon-level resolution** (Smith et al., 2024):
   ```
   bowtie2 --very-sensitive -L 14 -D 25 -k 100 --no-unal
   ```
   - `-L 14`: shorter seed length (default 20) — important for the short,
     highly similar tRNA sequences to find correct seed alignments
   - `-D 25`: more seed extension attempts (default 15) — more exhaustive
     search needed because tRNA isodecoders differ by only a few bases
   - `-k 100`: report up to 100 alignments per read — needed for
     multimapper resolution (downstream script decides which to keep)
   - `--no-unal`: suppress unaligned reads in output

   **Conservative parameters for transcript-level resolution** (Smith et al., 2024):
   ```
   bowtie2 --very-sensitive -L 18 -D 50 -k 100 --no-unal
   ```
   - `-L 18` / `-D 50`: even individual transcript IDs can be resolved at
     this setting, but this is likely overkill for anticodon-level
     quantification where isodecoders are collapsed anyway. Provided as
     an option for users who want maximum alignment exhaustiveness at
     the cost of runtime.

   The pipeline will default to `-L 14 -D 25` (anticodon-level) and expose
   a `params.bowtie2_args` parameter for users to override.

2. **Modification calling: yes, as a configurable option (enabled by default).**
   The lab's use case is optimising CDS sequences for cell-line-specific
   translation, which requires knowing the *functional* anticodon repertoire —
   not just what's encoded in the genome but what's actually recognised after
   post-transcriptional modification. The pipeline will expose a parameter
   (e.g., `--skip_modification_calling`) to disable this step for users who
   only need raw isodecoder abundances. When enabled, bcftools calls variants,
   a Python script counts alleles at those sites (replacing GATK3
   ASEReadCounter), and `compute_expression.py` redistributes reads at
   modified anticodon positions. Both `rpm` (modification-aware) and
   `rpm_nomod` (raw) columns are always emitted so users can compare.

3. **Pre-mapping strategy: keep the artificial genome approach.** No changes to
   the core logic. Mask tRNA loci in the reference, extract pre-tRNAs with
   ±50 nt flanking, concatenate to form the artificial genome, map reads to it,
   then filter. This is the established method and avoids subtle biases from
   reads mapping preferentially to non-tRNA homologous regions.

4. **tRNAscan-SE: sub-workflow with pre-cached references (Option C).** The
   pipeline accepts either:
   - A genome FASTA → runs the full `PREPARE_REFERENCE` sub-workflow
     (tRNAscan-SE prediction, masking, clustering, indexing)
   - A pre-computed reference bundle (BED12 + clustered FASTAs + indexes)
     → skips directly to the per-sample processing

   For human hg38, a pre-built reference bundle will be cached/distributed so
   most users never need to run tRNAscan-SE. The sub-workflow exists for users
   working with non-standard genomes or custom tRNA annotations. Nextflow's
   built-in caching (`-resume`) ensures the sub-workflow only runs once even
   if the pipeline is re-run with additional samples.

   **Input parameter logic:**
   ```
   params.genome_fasta      = null   // provide this to run from scratch
   params.trna_reference    = null   // OR provide this to skip preparation
   ```
   The pipeline validates that exactly one of these is provided.

5. **Output format: CSV primary + MultiQC integration.**
   - **Primary output:** `results_rpm.csv` (samples × anticodons, with both
     `rpm` and `rpm_nomod` columns) and `modifications.csv` (when modification
     calling is enabled)
   - **QC reporting:** Each process emits log files in MultiQC-compatible
     format. The final `AGGREGATE` step runs MultiQC to produce an HTML report
     covering: fastp trimming stats, Bowtie2 alignment rates, reads passing
     each filter, per-sample tRNA coverage, and read length distributions.
   - No AnnData/h5ad — not needed for the current use case.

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
