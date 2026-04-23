# NGS Variant-Calling Pipeline for *Mycobacterium tuberculosis*

An end-to-end, three-stage, reference-based NGS pipeline written in Bash. Takes
paired-end Illumina FASTQ files, runs GATK best-practice germline variant
calling against the H37Rv reference (NC_000962.3), performs joint genotyping
across a cohort, annotates with SnpEff, and produces maftools summary plots.

Built as a self-teaching project while learning bacterial whole-genome
variant calling. Runs out of the box on a stock Ubuntu box: every external
tool (BWA, samtools, GATK 4.5.0.0, bcftools, SnpEff, R + maftools) is
auto-installed on first run.

---

## Pipeline overview

```
  FASTQ  ->  Stage 1: ngs_pipeline.sh   (per-sample: QC, trim, align, call, filter)
              |
              +-> results_<SAMPLE>/{00_inputs ... 08_stats}
              |
              v
           Stage 2: post_pipeline.sh   (cohort: depth QC, joint genotyping, normalise)
              |
              +-> post_results/{00_summary ... 06_annotation}
              |
              v
           Stage 3: mtb_analysis.sh    (MTB-specific: SnpEff Mtb955, MAF, maftools)
              |
              +-> mtb_analysis/{01_snpeff_Mtb955 ... 04_tables}
              |
              v
           PDF plots, gene summary tables, cohort MAF
```

Each stage is a standalone Bash script you can run in order. The output folder
of one stage is the input of the next.

---

## What the pipeline does

**Stage 1: `ngs_pipeline.sh`** (organism-agnostic, per-sample)
- FastQC on raw reads
- Adapter + quality trimming with `fastp` (default) or Trimmomatic
- FastQC on trimmed reads
- Reference auto-detection + BWA index build
- BWA-MEM alignment -> coordinate-sorted BAM
- GATK MarkDuplicates -> dedup.bam
- GATK HaplotypeCaller -> raw.vcf.gz
- SelectVariants (SNPs + indels) -> filter with GATK best-practice hard filters
  - SNPs: `QD < 2`, `FS > 60`, `MQ < 40`, `MQRankSum < -12.5`, `ReadPosRankSum < -8`, `SOR > 3`
  - Indels: `QD < 2`, `FS > 200`, `ReadPosRankSum < -20`, `SOR > 10`
- Merge -> PASS-only VCF + `bcftools stats`

**Stage 2: `post_pipeline.sh`** (cohort-level QC + joint calling)
- Per-sample coverage & avg. depth (one-pass `samtools coverage`)
- GATK CollectAlignmentSummaryMetrics
- Drop samples below the `MIN_COV_PCT` / `MIN_AVG_DEPTH` thresholds
- Re-run HaplotypeCaller in GVCF mode (`-ERC GVCF`) on the surviving BAMs
- GATK `CombineGVCFs` + `GenotypeGVCFs` -> `cohort.vcf.gz`
- `bcftools norm -m -any` -> `cohort.norm.vcf.gz`
- SnpEff annotation + SnpSift extraction -> `*_aff.tsv`

**Stage 3: `mtb_analysis.sh`** (MTB-specific)
- Builds a custom SnpEff database `Mtb955_v2` from the H37Rv GenBank file,
  registered against codon table `Bacterial_and_Plant_Plastid` on
  contig `NC_000962.3`
- Annotates each sample's PASS VCF
- Converts SnpEff VCF -> MAF via the embedded Python SO -> MAF mapper
  (`helpers/snpeff_vcf_to_maf.py`)
- Runs maftools (`plotmafSummary`, `oncoplot`, `oncostrip`)
- Writes per-gene mutation tables for downstream analysis

---

## Quick-start

```bash
# 1) Drop paired FASTQs into a working folder:
#      myproj/
#        SAMPLE_1.fastq.gz   SAMPLE_2.fastq.gz
#        <reference>.fna     <reference>.gb       (optional; auto-downloaded)

# 2) Stage 1 - per-sample. Runs once per sample.
PLOIDY=1 WORKDIR=myproj ./scripts/ngs_pipeline.sh SAMPLE

# 3) Stage 2 - cohort. Scans all results_*/ folders in WORKDIR.
PLOIDY=1 WORKDIR=myproj ./scripts/post_pipeline.sh

# 4) Stage 3 - MTB-specific analysis.
WORKDIR=myproj ./scripts/mtb_analysis.sh
```

> **Important:** *M. tuberculosis* (and every bacterium) is **haploid**. Always
> export `PLOIDY=1`. The default is 2 for general-purpose use; running at
> ploidy=2 on a bacterial sample inflates variant counts with spurious
> heterozygous calls. All three scripts print a yellow `[NOTE]` banner at
> startup if they detect `PLOIDY=2`.

---

## Requirements

The scripts auto-install everything below on first run via `apt-get` (with
`sudo` if available) and direct downloads:

| Tool | Version | Purpose |
|---|---|---|
| `fastqc` | any apt version | Raw + trimmed QC |
| `fastp` or `trimmomatic` | any | Adapter / quality trimming |
| `bwa` | any | Reference alignment |
| `samtools` | 1.x | BAM handling |
| `bcftools` | 1.x | VCF norm + stats |
| `gatk` | 4.5.0.0 | HaplotypeCaller, SelectVariants, VariantFiltration |
| `snpeff` | 5.x (with local Mtb955 DB) | Variant annotation |
| `R` + `maftools` + `BiocManager` | auto via Bioconductor | Cohort summary plots |
| `python3` (only `gzip`, `re`, `csv`) | any | SnpEff -> MAF conversion |

No external package managers (conda/mamba) required — everything is installed
into `/opt/`, `/usr/local/`, and `$HOME/R/library`.

---

## Repository layout

```
ngs_portfolio/
├── README.md                         <-- you are here
├── LICENSE                           <-- MIT
├── .gitignore
├── scripts/
│   ├── ngs_pipeline.sh               Stage 1 (per-sample)
│   ├── post_pipeline.sh              Stage 2 (cohort QC + joint calling)
│   └── mtb_analysis.sh               Stage 3 (MTB SnpEff + maftools)
├── helpers/
│   ├── snpeff_vcf_to_maf.py          SO -> MAF Variant_Classification mapper
│   └── run_maftools.R                Standalone maftools driver
├── docs/
│   └── NGS_multi_prj_documentation.docx   14-page project write-up
└── example_results/                  Real outputs from a two-sample run
    ├── post_pipeline/
    │   ├── qc_summary.tsv
    │   ├── alignment_metrics/        GATK CollectAlignmentSummaryMetrics
    │   ├── coverage/                 samtools coverage per sample
    │   ├── cohort/cohort.norm.vcf.gz Joint-called + normalised VCF
    │   ├── DRR188467_aff.tsv         SnpSift-extracted annotation table
    │   └── SRR18693856_aff.tsv
    ├── mtb_analysis/
    │   ├── 02_maf/                   Per-sample + cohort MAFs
    │   ├── 03_plots/                 MTB.pdf, mafsum.pdf, oncostrip.pdf
    │   ├── 04_tables/                gene/sample summaries
    │   └── snpeff_summaries/         SnpEff HTML + genes.txt
    └── per_sample/
        ├── DRR188467/                PASS VCF + bcftools_stats
        └── SRR18693856/
```

---

## Example results (run on 2 public MTB samples)

Samples: **DRR188467** (Japan, DDBJ) and **SRR18693856** (SRA) — both aligned
against *M. tuberculosis* H37Rv (NC_000962.3, 4.41 Mb).

### QC summary

| sample      | avg_depth | covered_sites | genome_cov_pct | status |
|-------------|-----------|---------------|----------------|--------|
| DRR188467   | 117.26    | 4,402,955     | 99.81 %        | KEEP   |
| SRR18693856 | 101.22    | 4,390,278     | 99.52 %        | KEEP   |

### Variant totals (maftools)

| sample      | Missense | Nonsense | Frame-shift | Total |
|-------------|---------:|---------:|------------:|------:|
| SRR18693856 | 1,130    | 17       | 189         | 1,461 |
| DRR188467   |   307    |  8       |  68         |   414 |

Cohort-wide: **2 samples, 901 mutated genes, 1,875 non-silent variants.**

Top-mutated genes in both samples: `PPE59`, `PPE58`, `PPE57`, `PE_PGRS4`,
`PE_PGRS28` — which matches the literature (PE/PPE family is a canonical
hypervariable locus in MTB).

See the full gene summary in
[`example_results/mtb_analysis/04_tables/gene_mutinfo_geneSummary.txt`](example_results/mtb_analysis/04_tables/gene_mutinfo_geneSummary.txt).

PDFs: `MTB.pdf` (oncoplot of top 25 genes), `mafsum.pdf` (variant-class
distribution), `oncostrip.pdf` (top-10 gene strip) are under
`example_results/mtb_analysis/03_plots/`.

---

## Design notes

A few choices worth flagging:

- **Auto-install, not containers.** Every external tool is detected and
  installed inline. This is the opposite of a Docker/conda workflow. The
  reason: the scripts are meant to be readable start-to-finish on a fresh
  VM without any environment setup. `install_*` helpers live near the top of
  each script.

- **GVCF joint genotyping, not per-sample concat.** Stage 2 re-runs
  HaplotypeCaller in `-ERC GVCF` mode, then uses `CombineGVCFs +
  GenotypeGVCFs`. This gives consistent genotype assignments across the
  cohort and produces proper no-call / ref-call records at sites variant in
  only some samples. It's overkill for a 2-sample cohort but scales cleanly.

- **Per-sample + cohort MAFs.** Stage 3 writes both. The cohort MAF is what
  feeds maftools. The per-sample MAFs are useful for filtering / drug-
  resistance lookups.

- **R user library.** maftools + BiocManager are installed into
  `$HOME/R/library` (not `/usr/local/lib/R/site-library`) so the R install
  step works without root. The `R_LIBS_USER` env var is propagated into the
  R heredoc; `install.packages(..., lib = user_lib)` is used throughout.

- **Hard filters, not VQSR.** Bacterial cohorts are too small and too
  inbred for variant quality score recalibration to work. Stage 1 uses GATK's
  published hard-filter thresholds.

---

## Known limitations / future work

- No drug-resistance calling yet. Planning to integrate TB-Profiler or at
  least a rpoB / katG / inhA / embB hotspot lookup.
- SnpEff custom DB currently uses `Mtb955_v2`; easy to swap in the newer
  AL123456.3 build if you prefer the alternative reference.
- Stage 2 thresholds (`MIN_COV_PCT=90`, `MIN_AVG_DEPTH=20`) are hard-coded
  defaults; could be turned into CLI flags.
- No parallel per-sample dispatch — Stage 1 is serial. `GNU parallel`
  wrapper would be a one-liner addition.

---

## License

MIT — see [LICENSE](LICENSE).

## Author

Built as a learning project for MSc coursework (Semester 4, NGS module).
Feedback and PRs welcome.
# NGS_PIPELINE
