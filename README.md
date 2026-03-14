# tRNA Isodecoder Quantification from Small RNA-seq

Quantify cell-line and tissue-specific tRNA abundances at **anticodon-level
resolution** from small RNA-seq data. Designed for downstream use in
codon-optimisation of CDS sequences for cell-line-specific translation.

This repository contains:

- **Legacy pipeline** (root-level scripts): the original SGE/Perl/GATK3
  implementation from [Hoffmann et al. (2018)](https://github.com/AnneHoffmann/tRNA-read-mapping),
  extended with isodecoder quantification by
  [Hernandez-Alias et al. (2020)](https://pubmed.ncbi.nlm.nih.gov/32149479/).
- **Modernised pipeline** (`pipeline/`): Python replacements for all core
  logic, validated against the legacy scripts with a comprehensive test suite.
  Being wired into a Nextflow workflow (in progress).

---

## Background

### The problem

Small RNA-seq captures tRNA-derived reads, but quantifying them is hard because:

1. Many tRNA genes (~600 in human) produce **identical or near-identical mature
   sequences** (isodecoders), causing massive multimapping
2. tRNAs carry abundant **chemical modifications** that cause mismatches during
   sequencing
3. tRNA reads must be distinguished from other small RNA species and from
   pre-tRNA fragments

### The approach

1. **Build a tRNA-specific reference**: predict tRNA genes with tRNAscan-SE,
   mask them in the genome, construct an "artificial genome" that separates tRNA
   reads from everything else
2. **Cluster identical mature tRNAs**: collapse ~600 genes into ~50-60 unique
   sequence clusters, each tagged with its anticodon
3. **Map with mismatch tolerance**: use Bowtie2 with optimised parameters for
   tRNA-seq (short seeds, exhaustive search)
4. **Resolve multimappers by anticodon**: if all mapping targets share the same
   anticodon, keep the read; if they span different anticodons, discard it
5. **Normalise to RPM**: reads per million per anticodon
6. **Optionally adjust for modifications**: if a chemical modification changes
   the effective anticodon identity, redistribute reads proportionally

### Terminology

| Term | Definition |
|------|-----------|
| **Isodecoder** | tRNA genes sharing the same anticodon but with different body sequences |
| **Isoacceptor** | tRNA molecules charged with the same amino acid but having different anticodons |

This pipeline quantifies at the **isodecoder family** level (one value per
unique anticodon, ~50-60 in human).

### Key references

- Hernandez-Alias X, Benisty H, Schaefer MH, Serrano L. "Translational
  efficiency across healthy and tumor tissues is proliferation-related."
  *Mol Syst Biol.* 2020. [PubMed](https://pubmed.ncbi.nlm.nih.gov/32149479/)
- Hoffmann A et al. "Accurate mapping of tRNA reads." *Bioinformatics.* 2018.
  [GitHub](https://github.com/AnneHoffmann/tRNA-read-mapping)
- Smith KP et al. 2024 — Bowtie2 parameter optimisation for tRNA-seq alignment
- dos Reis M et al. "Solving the riddle of codon usage preferences: a test for
  translational selection." *Nucleic Acids Res.* 2004.
  [tAI software](https://github.com/mariodosreis/tai)

---

## Repository structure

```
tRNA_mapping/
├── README.md                   # This file
├── MODERNISATION_PLAN.md       # Detailed architectural plan
├── LICENSE                     # MIT
│
├── pipeline/                   # Modernised Python scripts
│   └── bin/
│       ├── add_cca.py              # CCA tailing + pseudogene filtering
│       ├── cluster_trnas.py        # Cluster identical tRNA sequences
│       ├── filter_genome_reads.py  # Remove reads mapping to genome
│       ├── filter_mature_reads.py  # Keep only mature tRNA reads
│       ├── resolve_multimappers.py # Anticodon-aware multimapper resolution
│       ├── compute_expression.py   # RPM calculation + modification adjustment
│       └── aggregate_results.py    # Merge per-sample results into matrix
│
├── tests/                      # Test suite (36 tests)
│   ├── fixtures/               # Synthetic test data
│   ├── test_add_cca.py
│   ├── test_clustering.py
│   ├── test_filter_genome_reads.py
│   ├── test_filter_mature_reads.py
│   ├── test_resolve_multimappers.py
│   ├── test_compute_expression.py
│   └── test_aggregate_results.py
│
├── [legacy scripts]            # Original Perl/Python/Shell pipeline
│   ├── best_practice_workflow.sh   # Main legacy workflow (SGE)
│   ├── addCCA.pl                   # → replaced by add_cca.py
│   ├── clustering.pl               # → replaced by cluster_trnas.py
│   ├── removeGenomeMapper.pl       # → replaced by filter_genome_reads.py
│   ├── removePrecursor.pl          # → replaced by filter_mature_reads.py
│   ├── distribute_reads.py         # → replaced by resolve_multimappers.py
│   ├── compute_expression.py       # → replaced by compute_expression.py
│   ├── extract_data.py             # → replaced by aggregate_results.py
│   └── ...
│
└── Galaxy-Workflow-*.ga        # Galaxy workflow definition
```

---

## Pipeline overview

```
     genome.fa ──┐                    ┌── pre-computed reference bundle
                 ▼                    ▼
          ┌─────────────────────────────────────┐
          │  PREPARE_REFERENCE (sub-workflow)    │
          │  Only runs if genome.fa provided;    │
          │  skipped if pre-computed bundle given │
          │                                      │
          │  1. tRNAscan-SE  (predict tRNA genes)│
          │  2. Mask genome  (bedtools)           │
          │  3. Build artificial genome           │
          │  4. CCA tail + filter pseudogenes    │
          │  5. Cluster identical sequences       │
          │  6. Index references (bowtie2-build)  │
          └──────────────┬──────────────────────┘
                         │
   sample_1.fq ──┐  sample_2.fq ──┐       sample_N.fq ──┐
                  ▼                ▼                      ▼
      ┌──────────────────────────────────────────────────────┐
      │  Per-sample (parallelised)                           │
      │                                                      │
      │  1. Trim reads           (fastp)                     │
      │  2. Map to artificial    (bowtie2)                   │
      │  3. Filter non-tRNA      (filter_genome_reads.py)    │
      │  4. Filter precursors    (filter_mature_reads.py)    │
      │  5. Map to clusters      (bowtie2)                   │
      │  6. Resolve multimappers (resolve_multimappers.py)   │
      │  7. Call modifications   (bcftools) ── if enabled    │
      │  8. Quantify RPM         (compute_expression.py)     │
      └──────────────────────┬───────────────────────────────┘
                             │
                   ┌───────────────────────┐
                   │  Aggregate results    │
                   │  - RPM matrix (CSV)   │
                   │  - Modifications (CSV)│
                   │  - MultiQC report     │
                   └───────────────────────┘
```

---

## Outputs

| File | Description |
|------|-------------|
| `results_rpm.csv` | Matrix of RPM values per anticodon per sample (modification-aware) |
| `results_rpm_nomod.csv` | Same matrix without modification adjustment |
| `modifications.csv` | Detected tRNA modifications across all samples |
| `multiqc_report.html` | QC summary: trimming, alignment, filtering, coverage |

Each row in the RPM matrix represents a unique anticodon (e.g., `AlaAGC`,
`ValCAC`, `GlyGCC`). A final `READS` row contains total mapped read counts
per sample for reference.

---

## Aligner parameters

Bowtie2 is used with parameters optimised for tRNA-seq (Smith et al., 2024):

### Default: anticodon-level resolution

```bash
bowtie2 --very-sensitive -L 14 -D 25 -k 100 --no-unal
```

| Flag | Value | Rationale |
|------|-------|-----------|
| `-L` | 14 | Shorter seed length (default 20) for highly similar tRNA sequences |
| `-D` | 25 | More seed extension attempts (default 15) to distinguish isodecoders |
| `-k` | 100 | Report up to 100 alignments; downstream script resolves by anticodon |
| `--no-unal` | | Suppress unaligned reads in output |

### Conservative: transcript-level resolution

```bash
bowtie2 --very-sensitive -L 18 -D 50 -k 100 --no-unal
```

Even individual transcript IDs can be resolved at this setting, but it is
likely overkill for anticodon-level quantification where isodecoders are
collapsed anyway. Use for maximum alignment exhaustiveness at the cost of
runtime.

---

## Modification calling

When enabled (default), the pipeline detects post-transcriptional tRNA
modifications via variant calling. If a modification falls within the
3-nucleotide anticodon, it changes what codons the tRNA functionally
recognises. The pipeline redistributes a fraction of that tRNA's reads to
the alternative anticodon based on the observed allele frequency.

This produces two quantifications:
- **`rpm`**: modification-aware (functional anticodon abundance)
- **`rpm_nomod`**: raw counts (genomic anticodon abundance)

For CDS optimisation targeting specific cell lines, the modification-aware
values (`rpm`) reflect the actual translational capacity.

Disable with `--skip_modification_calling` if only raw abundances are needed.

---

## Running the tests

```bash
pip install pytest pandas numpy
python3 -m pytest tests/ -v
```

36 tests validate that every Python script in `pipeline/bin/` produces
output equivalent to the legacy Perl/Python scripts on synthetic test data.

---

## Differences from legacy pipeline

### Bug fixes

| Bug | Location | Fix |
|-----|----------|-----|
| Final multimapper group never flushed | `distribute_reads.py` (last read group lost at EOF) | `resolve_multimappers.py` flushes after loop |
| Hardcoded tRNA count | `compute_expression.py` line 90: `iloc[66,:]` | Dynamic row count |

### Tool modernisation

| Legacy | Replacement | Why |
|--------|-------------|-----|
| Segemehl | Bowtie2 | Most widely used aligner for tRNA-seq (Smith et al., 2024) |
| BBduk | fastp | Faster, auto-detects adapters, built-in QC |
| GATK3 | bcftools | Actively maintained, no license restrictions |
| Picard | samtools | Covers all needed BAM operations |
| Perl (6 scripts) | Python | Single language, easier maintenance |
| SGE qsub | Nextflow | Portable across local/SLURM/SGE/cloud |

### What is preserved

The core scientific logic is unchanged:
- Artificial genome construction (masked genome + pre-tRNAs)
- Identical-sequence clustering
- Anticodon-aware multimapper resolution
- RPM normalisation with modification-based redistribution

---

## Development status

- [x] Python replacements for all legacy scripts
- [x] Test suite (36 tests passing)
- [x] Modernisation plan finalised
- [ ] Nextflow workflow modules
- [ ] Docker container
- [ ] Integration test with real data
- [ ] Pre-built hg38 reference bundle

See [MODERNISATION_PLAN.md](MODERNISATION_PLAN.md) for the full architectural
plan and implementation details.

---

## Legacy pipeline

The original pipeline scripts remain at the repository root for reference.
See the [original workflow repository](https://github.com/AnneHoffmann/tRNA-read-mapping)
for detailed documentation of the legacy pipeline.

The legacy pipeline requires:
- Sun Grid Engine (SGE) cluster
- GATK 3.8, Segemehl 0.3.1, BBMap 38.22, Picard 2.18.17
- Perl with PerlIO::gzip
- Hardcoded paths to `/users/lserrano/xhernandez/tRNA_mapping`

---

## License

MIT License. See [LICENSE](LICENSE).

## Contact

For questions about the original pipeline: xavier.hernandez@crg.eu
