# Pipeline scripts

Three Bash scripts, run in order.

## 1. `ngs_pipeline.sh` — per-sample (organism-agnostic)

Runs QC, trimming, alignment, variant calling, and hard-filtering for a single sample.

```bash
PLOIDY=1 WORKDIR=/path/to/project ./ngs_pipeline.sh SAMPLE_NAME
```

The script expects `SAMPLE_NAME_1.fastq.gz` + `SAMPLE_NAME_2.fastq.gz` in
`$WORKDIR`. A reference FASTA is auto-detected in `$WORKDIR`, else downloaded
from NCBI. Output goes to `$WORKDIR/results_SAMPLE_NAME/`.

Key env vars:
- `PLOIDY` — **set to 1 for bacteria**, default is 2
- `THREADS` — default `nproc`
- `TRIMMER` — `fastp` (default) or `trimmomatic`
- `SORT_MEM` — memory per samtools sort thread, default `512M`
- `SNPEFF_DB` — optional SnpEff DB name to annotate with

## 2. `post_pipeline.sh` — cohort QC + joint genotyping

Scans `$WORKDIR` for `results_*/` folders produced by Stage 1, runs cohort
QC, joint genotyping, and per-sample SnpEff annotation.

```bash
PLOIDY=1 WORKDIR=/path/to/project ./post_pipeline.sh
```

Outputs go to `$WORKDIR/post_results/`. Samples with `genome_cov_pct <
MIN_COV_PCT` or `avg_depth < MIN_AVG_DEPTH` are dropped before joint calling
(thresholds are at the top of the script).

## 3. `mtb_analysis.sh` — MTB-specific downstream

Builds a custom SnpEff database (`Mtb955_v2`) on the `Bacterial_and_Plant_Plastid`
codon table for contig `NC_000962.3`, annotates each sample's PASS VCF,
converts SnpEff output to MAF format, and runs `maftools` for cohort-level
summary plots.

```bash
WORKDIR=/path/to/project ./mtb_analysis.sh
```

Outputs go to `$WORKDIR/mtb_analysis/`. First run takes a few minutes because
maftools / BiocManager are installed into `$HOME/R/library`. Subsequent runs
are fast.

## Common gotchas

- **Ploidy=2 on a bacterial sample** will produce ~4x too many variants with
  spurious 0/1 heterozygous genotypes. Always export `PLOIDY=1` for MTB,
  *E. coli*, or any other haploid organism. Every script prints a yellow
  `[NOTE]` banner at startup if it sees `PLOIDY=2`.
- **Missing `sudo`** is handled: `install_*` helpers fall back to
  user-local installs where possible (R libraries, GATK in `/opt` via
  wget-only). System packages still require `sudo apt-get`.
- **SnpEff mirror failures** are retried against multiple mirrors
  (Azure, Sourceforge, apt). If all three fail, the script falls back to
  `apt install snpeff 4.3` — functional but older.
