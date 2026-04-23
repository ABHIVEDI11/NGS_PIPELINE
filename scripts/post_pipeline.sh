#!/usr/bin/env bash
###############################################################################
#  NGS POST-PIPELINE  (runs AFTER ngs_pipeline.sh)
#
#  Flow:
#     BAM  -> avg depth     -> filter  (< MIN_DEPTH)
#          -> genome coverage% -> filter  (< MIN_COV)
#          -> GATK alignment-summary metrics
#          -> GATK insert-size metrics
#          -> GATK HaplotypeCaller -ERC GVCF     (per-sample)
#          -> CombineGVCFs + GenotypeGVCFs       (cohort VCF)
#          -> bcftools norm
#          -> SnpEff annotation       (optional, if SNPEFF_DB set)
#          -> bcftools query -> AF table         (per-sample)
#          -> organised results/ folder
#
#  USAGE (run it in the same folder where ngs_pipeline.sh was run):
#     chmod +x post_pipeline.sh
#     ./post_pipeline.sh                         # full auto
#     ./post_pipeline.sh  ref.fna                # give the ref explicitly
#     ./post_pipeline.sh  ref.fna  bam_dir       # ref + a folder of BAMs
#
#  ENV OVERRIDES:
#     MIN_DEPTH    average depth threshold to keep a sample  (default 100)
#     MIN_COV      % of genome with depth >=1x               (default 90)
#     GENOME_SIZE  genome size in bp   (default: sum of reference .fai LENGTH)
#     PLOIDY       1 bacteria | 2 default | n polyploid
#     SNPEFF_DB    e.g. GRCh38.99 / Mycobacterium_tuberculosis_h37rv
#                  (leave unset to skip functional annotation)
#     THREADS      CPU threads (default: nproc)
#     RESULTS_DIR  output folder                 (default: ./post_results)
#
#  WHAT BAMS IT FINDS
#     By default it looks for the dedup BAMs that ngs_pipeline.sh produced:
#         ./results_*/05_alignment/*.dedup.bam
#     If none are found it falls back to:
#         ./*.bam    (or the folder passed as 2nd arg)
###############################################################################
set -euo pipefail

# =============================================================================
#  0.  DEFAULTS
# =============================================================================
WORKDIR="${WORKDIR:-$PWD}"
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 4)}"
PLOIDY="${PLOIDY:-2}"
MIN_DEPTH="${MIN_DEPTH:-100}"
MIN_COV="${MIN_COV:-90}"
GENOME_SIZE="${GENOME_SIZE:-}"
SNPEFF_DB="${SNPEFF_DB:-}"
RESULTS_DIR="${RESULTS_DIR:-$WORKDIR/post_results}"
SNPEFF_DIR="${SNPEFF_DIR:-/opt/snpEff}"

# M. tuberculosis (and every other bacterium) is haploid. Calling at ploidy=2
# produces spurious heterozygous calls and inflated variant counts.
if [ "$PLOIDY" = "2" ]; then
    printf '\n\033[1;33m[NOTE] PLOIDY is %s (default). For bacteria (e.g. MTB) set PLOIDY=1.\033[0m\n' "$PLOIDY"
fi

log()  { printf '\n\033[1;34m[%(%H:%M:%S)T] %s\033[0m\n' -1 "$*"; }
warn() { printf '\n\033[1;33m[WARN] %s\033[0m\n' "$*"; }
die()  { printf '\n\033[1;31m[FAIL] %s\033[0m\n' "$*"; exit 1; }
hdr()  { printf '\n\033[1;35m========== %s ==========\033[0m\n' "$*"; }

# =============================================================================
#  1.  FIND REFERENCE + BAMS
# =============================================================================
auto_find_reference() {
    local cand=()
    shopt -s nullglob
    for ext in fna fa fasta; do for f in "$WORKDIR"/*."$ext"; do cand+=("$f"); done; done
    if [ ${#cand[@]} -eq 0 ]; then
        for ext in fna fa fasta; do for f in "$WORKDIR"/*."$ext".gz; do cand+=("$f"); done; done
    fi
    # also check under results_*/04_reference/
    if [ ${#cand[@]} -eq 0 ]; then
        for f in "$WORKDIR"/results_*/04_reference/*.fna "$WORKDIR"/results_*/04_reference/*.fa "$WORKDIR"/results_*/04_reference/*.fasta; do
            [ -f "$f" ] && cand+=("$f") && break
        done
    fi
    shopt -u nullglob
    case ${#cand[@]} in
        0) die "No reference FASTA in $WORKDIR (pass one as 1st arg)" ;;
        1) echo "${cand[0]}" ;;
        *) echo "${cand[0]}" ;;   # pick first; they're all copies of same ref
    esac
}

REF=""
BAM_DIR=""
case "$#" in
    0) REF="$(auto_find_reference)" ;;
    1) REF="$(readlink -f "$1")" ;;
    2) REF="$(readlink -f "$1")"; BAM_DIR="$(readlink -f "$2")" ;;
    *) die "Too many args. Usage: $0 [reference [bam_dir]]" ;;
esac
[ -f "$REF" ] || die "Reference not found: $REF"

# If reference is inside a results_*/04_reference/ it may have .gz — decompress.
case "$REF" in
    *.gz) log "Decompressing reference ..."
          newref="${REF%.gz}"
          [ -f "$newref" ] || gunzip -c "$REF" > "$newref"
          REF="$newref" ;;
esac

# Collect BAMs
declare -a BAMS=()
shopt -s nullglob
if [ -n "$BAM_DIR" ]; then
    for b in "$BAM_DIR"/*.bam; do BAMS+=("$b"); done
else
    # First try the ngs_pipeline.sh layout
    for b in "$WORKDIR"/results_*/05_alignment/*.dedup.bam; do BAMS+=("$b"); done
    # Fallback: any BAM in CWD
    if [ ${#BAMS[@]} -eq 0 ]; then
        for b in "$WORKDIR"/*.bam; do BAMS+=("$b"); done
    fi
fi
shopt -u nullglob
[ ${#BAMS[@]} -gt 0 ] || die "No BAMs found under $WORKDIR"

# =============================================================================
#  2.  TOOLS (check; the main ngs_pipeline.sh should have installed these)
# =============================================================================
for t in samtools bcftools gatk awk bc; do
    command -v "$t" >/dev/null 2>&1 || die "Required tool missing: $t  (run ngs_pipeline.sh first or install it)"
done

# =============================================================================
#  3.  OUTPUT LAYOUT
# =============================================================================
D_SUM="$RESULTS_DIR/00_summary"
D_DEP="$RESULTS_DIR/01_depth"
D_COV="$RESULTS_DIR/02_coverage"
D_MET="$RESULTS_DIR/03_metrics"
D_GVCF="$RESULTS_DIR/04_gvcf"
D_JOIN="$RESULTS_DIR/05_joint"
D_ANN="$RESULTS_DIR/06_annotation"
D_LOG="$RESULTS_DIR/logs"
mkdir -p "$D_SUM" "$D_DEP" "$D_COV" "$D_MET" "$D_GVCF" "$D_JOIN" "$D_ANN" "$D_LOG"

LOG="$D_LOG/post_pipeline.log"
exec > >(tee -a "$LOG") 2>&1

# =============================================================================
#  4.  GENOME SIZE  (from .fai if not user-set)
# =============================================================================
[ -f "${REF}.fai" ] || samtools faidx "$REF"
if [ -z "$GENOME_SIZE" ]; then
    GENOME_SIZE=$(awk '{s+=$2} END{print s}' "${REF}.fai")
fi
# dict for GATK
DICT="${REF%.*}.dict"
[ -f "$DICT" ] || gatk CreateSequenceDictionary -R "$REF"

hdr "Post-pipeline plan"
log "Reference   : $REF"
log "Genome size : $GENOME_SIZE bp"
log "BAMs found  : ${#BAMS[@]}"
log "MIN_DEPTH   : $MIN_DEPTH x     MIN_COV: ${MIN_COV}%"
log "PLOIDY      : $PLOIDY    THREADS: $THREADS"
log "Output dir  : $RESULTS_DIR"
for b in "${BAMS[@]}"; do echo "   $b"; done

# samtools needs each BAM indexed for many operations
for b in "${BAMS[@]}"; do
    [ -f "${b}.bai" ] || [ -f "${b%.bam}.bai" ] || samtools index "$b"
done

# =============================================================================
#  5.  AVERAGE DEPTH + COVERAGE  (one pass via `samtools coverage`)
#      Produces the same numbers as the user's awk pipelines but ~20x faster.
# =============================================================================
hdr "Step 1-4 — depth & coverage"
echo -e "sample\tbam_path" > "$D_SUM/sample_index.tsv"
for b in "${BAMS[@]}"; do
    s=$(basename "$b" .bam); s="${s%.dedup}"
    printf '%s\t%s\n' "$s" "$b" >> "$D_SUM/sample_index.tsv"
done
echo -e "sample\tavg_depth\tcovered_sites\tgenome_cov_pct\tstatus" > "$D_SUM/qc_summary.tsv"

declare -a PASS_BAMS=() PASS_NAMES=()
for bam in "${BAMS[@]}"; do
    sample=$(basename "$bam" .bam); sample="${sample%.dedup}"

    log "[$sample] samtools coverage"
    cov_tsv="$D_COV/${sample}_coverage.tsv"
    samtools coverage "$bam" > "$cov_tsv"
    # Sum across all contigs: mean depth (weighted by contig length) and
    # fraction of the genome with >= 1x coverage.
    read -r avg_depth covered_sites cov_pct <<<"$(
        awk 'NR>1 {
                len+=$3-$2+1;
                cov+=$5;                # covered bases column
                dep_num+=$7*($3-$2+1);  # meandepth * length
             } END {
                if (len==0) {print 0,0,0; exit}
                printf "%.4f %d %.4f\n", dep_num/len, cov, cov/len*100
             }' "$cov_tsv")"

    printf '%s\n' "$avg_depth"      > "$D_DEP/${sample}_avg_depth.txt"
    printf '%s\n' "$covered_sites"  > "$D_COV/${sample}_covered_sites.txt"
    printf '%s %s\n' "$sample" "$cov_pct" > "$D_COV/${sample}_coverage_percent.txt"

    # Decide pass / fail
    status="KEEP"
    reason=""
    if awk -v d="$avg_depth" -v t="$MIN_DEPTH" 'BEGIN{exit !(d<t)}'; then
        status="FAIL"; reason="avg_depth<${MIN_DEPTH}"
    elif awk -v c="$cov_pct" -v t="$MIN_COV" 'BEGIN{exit !(c<t)}'; then
        status="FAIL"; reason="coverage<${MIN_COV}%"
    fi
    printf '%s\t%s\t%s\t%s\t%s %s\n' \
        "$sample" "$avg_depth" "$covered_sites" "$cov_pct" "$status" "$reason" \
        >> "$D_SUM/qc_summary.tsv"

    if [ "$status" = "KEEP" ]; then
        PASS_BAMS+=("$bam"); PASS_NAMES+=("$sample")
        log "[$sample] KEEP   depth=${avg_depth}x   cov=${cov_pct}%"
    else
        warn "[$sample] DROP   depth=${avg_depth}x   cov=${cov_pct}%   ($reason)"
    fi
done

if [ ${#PASS_BAMS[@]} -eq 0 ]; then
    die "No samples passed QC. See $D_SUM/qc_summary.tsv"
fi
log "Samples passing QC: ${#PASS_BAMS[@]} / ${#BAMS[@]}"

# =============================================================================
#  6.  GATK ALIGNMENT + INSERT SIZE METRICS  (only on passing samples)
# =============================================================================
hdr "Step 5-6 — GATK CollectAlignmentSummaryMetrics + CollectInsertSizeMetrics"
for i in "${!PASS_BAMS[@]}"; do
    bam="${PASS_BAMS[$i]}"; sample="${PASS_NAMES[$i]}"

    log "[$sample] CollectAlignmentSummaryMetrics"
    gatk CollectAlignmentSummaryMetrics \
        -R "$REF" -I "$bam" \
        -O "$D_MET/${sample}_alignment_metrics.txt"

    log "[$sample] CollectInsertSizeMetrics"
    gatk CollectInsertSizeMetrics \
        -I "$bam" \
        -O "$D_MET/${sample}_insert_metrics.txt" \
        -H "$D_MET/${sample}_insert_histogram.pdf"  || \
        warn "[$sample] Insert-size plot needs R; metrics file still written."
done

# =============================================================================
#  7.  HaplotypeCaller in GVCF MODE  (per sample)
# =============================================================================
hdr "Step 7 — HaplotypeCaller -ERC GVCF (ploidy=$PLOIDY)"
declare -a GVCFS=()
for i in "${!PASS_BAMS[@]}"; do
    bam="${PASS_BAMS[$i]}"; sample="${PASS_NAMES[$i]}"
    gvcf="$D_GVCF/${sample}.g.vcf.gz"

    if [ -f "$gvcf" ]; then
        log "[$sample] GVCF already exists — skipping."
    else
        log "[$sample] HaplotypeCaller -> $gvcf"
        gatk HaplotypeCaller \
            -R "$REF" -I "$bam" \
            -ploidy "$PLOIDY" \
            -ERC GVCF -O "$gvcf"
    fi
    GVCFS+=("$gvcf")
done

# =============================================================================
#  8.  JOINT GENOTYPING
# =============================================================================
hdr "Step 7b — CombineGVCFs + GenotypeGVCFs"
COHORT_G="$D_JOIN/cohort.g.vcf.gz"
COHORT_VCF="$D_JOIN/cohort.vcf.gz"
COHORT_NORM="$D_JOIN/cohort.norm.vcf.gz"

combine_args=()
for g in "${GVCFS[@]}"; do combine_args+=( -V "$g" ); done

gatk CombineGVCFs -R "$REF" "${combine_args[@]}" -O "$COHORT_G"
gatk GenotypeGVCFs -R "$REF" -V "$COHORT_G"        -O "$COHORT_VCF"

log "bcftools norm (split multi-allelic, left-align indels)"
bcftools norm -f "$REF" -m -any -Oz -o "$COHORT_NORM" "$COHORT_VCF"
bcftools index -t "$COHORT_NORM"

# =============================================================================
#  9.  SnpEff ANNOTATION  (optional)
# =============================================================================
mkdir -p "$D_ANN/resistance_annotation"
COHORT_ANN=""
if [ -n "$SNPEFF_DB" ] && [ -f "${SNPEFF_DIR}/snpEff.jar" ]; then
    hdr "Step 9 — SnpEff ($SNPEFF_DB)"
    COHORT_ANN="$D_ANN/cohort.ann.vcf"
    ( cd "$D_ANN"
      java -jar "${SNPEFF_DIR}/snpEff.jar" download -v "$SNPEFF_DB" || true
      java -jar "${SNPEFF_DIR}/snpEff.jar" -v "$SNPEFF_DB" "$COHORT_NORM" > "$COHORT_ANN"
      [ -f snpEff_summary.html ] && mv snpEff_summary.html cohort_snpeff_summary.html
      [ -f snpEff_genes.txt    ] && mv snpEff_genes.txt    cohort_snpeff_genes.txt
    )
    # Per-sample split of the annotated cohort VCF (only that sample's calls)
    for sample in "${PASS_NAMES[@]}"; do
        bcftools view -s "$sample" -Ou "$COHORT_ANN" 2>/dev/null \
          | bcftools view -e 'GT="./." | GT="0/0"' -Ov \
          > "$D_ANN/resistance_annotation/${sample}.ann.vcf" || true
    done
else
    warn "SNPEFF_DB not set (or snpEff.jar missing) — skipping annotation."
    warn "Re-run with:  SNPEFF_DB=<db>  $0 $*"
fi

# =============================================================================
#  10. ALLELE FREQUENCY (AF) EXTRACTION  (per sample)
# =============================================================================
hdr "Step 10 — per-sample AF table"
src_vcf="$COHORT_NORM"
[ -n "$COHORT_ANN" ] && [ -f "$COHORT_ANN" ] && src_vcf="$COHORT_ANN"

for sample in "${PASS_NAMES[@]}"; do
    out="$D_ANN/${sample}_aff.tsv"
    # Per-sample AF from AD:  AF = AD_alt / (AD_ref + AD_alt)
    bcftools view -s "$sample" -Ou "$src_vcf" 2>/dev/null \
      | bcftools view -e 'GT="./." | GT="0/0"' -Ou \
      | bcftools query \
          -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%DP]\t[%AD]\n' \
      | awk -F'\t' 'BEGIN{print "CHROM\tPOS\tREF\tALT\tGT\tDP\tAD\tAF"}
                    {n=split($7,a,","); af="NA";
                     if(n>=2 && (a[1]+a[2])>0) af=sprintf("%.4f", a[2]/(a[1]+a[2]));
                     print $0 "\t" af}' > "$out" || true
done

# =============================================================================
#  11. FINAL SUMMARY
# =============================================================================
hdr "DONE"
log "QC summary       : $D_SUM/qc_summary.tsv"
log "Cohort VCF (raw) : $COHORT_VCF"
log "Cohort VCF (norm): $COHORT_NORM"
[ -n "$COHORT_ANN" ] && log "Cohort VCF (ann) : $COHORT_ANN"
log "Per-sample AF    : $D_ANN/<sample>_aff.tsv"
log "Full log         : $LOG"

echo
echo "================================================================"
echo "  post_results/"
echo "    00_summary/qc_summary.tsv     depth & coverage decisions"
echo "    01_depth/*_avg_depth.txt      per-sample average depth"
echo "    02_coverage/*_coverage_percent.txt   per-sample genome cov %"
echo "    03_metrics/                   GATK alignment + insert metrics"
echo "    04_gvcf/                      per-sample GVCFs"
echo "    05_joint/cohort.vcf.gz        joint-genotyped cohort"
echo "    05_joint/cohort.norm.vcf.gz   normalised cohort"
echo "    06_annotation/                SnpEff + per-sample AF tables"
echo "    logs/post_pipeline.log        full run log"
echo "================================================================"
