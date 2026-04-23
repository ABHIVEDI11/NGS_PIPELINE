# Example results

These are real outputs from running the three-stage pipeline on two public
paired-end MTB whole-genome samples against *M. tuberculosis* H37Rv
(NC_000962.3):

- **DRR188467** (DDBJ, Japan)
- **SRR18693856** (SRA)

All files here were produced by `scripts/ngs_pipeline.sh` +
`scripts/post_pipeline.sh` + `scripts/mtb_analysis.sh` running in sequence.
Large intermediate files (raw FASTQs, full BAMs, per-sample GVCFs,
Stage-1 per-sample intermediate VCFs) have been excluded to keep the repo
small — the `.gitignore` at the repo root lists them.

## Layout

```
example_results/
├── post_pipeline/                       Stage-2 cohort outputs
│   ├── qc_summary.tsv                   Per-sample KEEP/DROP decision
│   ├── alignment_metrics/               GATK CollectAlignmentSummaryMetrics
│   ├── coverage/                        samtools coverage one-liners
│   ├── cohort/
│   │   └── cohort.norm.vcf.gz           Joint-called + bcftools-normalised VCF
│   ├── DRR188467_aff.tsv                SnpSift-extracted annotation table
│   └── SRR18693856_aff.tsv
├── mtb_analysis/                        Stage-3 MTB-specific outputs
│   ├── 02_maf/                          Per-sample + cohort MAF (TCGA v2.4)
│   ├── 03_plots/
│   │   ├── MTB.pdf                      oncoplot, top-25 genes
│   │   ├── mafsum.pdf                   plotmafSummary dashboard
│   │   └── oncostrip.pdf                top-10 gene strip
│   ├── 04_tables/
│   │   ├── gene_mutinfo_summary.txt     maftools:write.mafSummary summary
│   │   ├── gene_mutinfo_sampleSummary.txt
│   │   └── gene_mutinfo_geneSummary.txt
│   └── snpeff_summaries/                SnpEff per-sample HTML + genes.txt
└── per_sample/                          Stage-1 per-sample (PASS-only)
    ├── DRR188467/
    │   ├── DRR188467.pass.vcf.gz
    │   └── DRR188467.bcftools_stats.txt
    └── SRR18693856/
        ├── SRR18693856.pass.vcf.gz
        └── SRR18693856.bcftools_stats.txt
```

## What to look at first

- `post_pipeline/qc_summary.tsv` - one-line verdict on whether each sample passed QC.
- `mtb_analysis/03_plots/MTB.pdf` - top-25 oncoplot, the headline visual.
- `mtb_analysis/04_tables/gene_mutinfo_geneSummary.txt` - full gene-level mutation table.
- `mtb_analysis/snpeff_summaries/*.html` - SnpEff's browser-friendly annotation summary.
