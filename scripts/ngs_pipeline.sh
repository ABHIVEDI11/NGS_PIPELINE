#!/usr/bin/env bash
###############################################################################
#  UNIVERSAL NGS VARIANT-CALLING PIPELINE  (organism-agnostic, fully automated)
#
#  USAGE:
#     chmod +x ngs_pipeline.sh
#
#     # FULL AUTO — drop it in a folder containing one .fna/.fa/.fasta
#     # reference and any number of paired _1 / _2 fastq.gz files, then:
#     ./ngs_pipeline.sh
#
#     # Or point at a specific trio:
#     ./ngs_pipeline.sh  reference.fna  R1.fastq.gz  R2.fastq.gz
#
#     # Or give the reference only, let the script find all pairs:
#     ./ngs_pipeline.sh  reference.fna
#
#  OPTIONAL ENV OVERRIDES:
#     PLOIDY      1 (bacteria) | 2 (default, diploid) | n (polyploid)
#     TRIMMER     fastp (default) | trimmomatic
#     SAMPLE      sample name  (default: auto-detected from R1 basename)
#     THREADS     CPU threads  (default: nproc)
#     SORT_MEM    samtools sort per-thread memory (default: 512M)
#     SNPEFF_DB   leave unset to skip annotation
#
#  OUTPUT LAYOUT  (one folder per sample, under the current directory):
#     results_<SAMPLE>/
#       00_inputs/            symlinks of the three input files
#       01_fastqc_raw/        FastQC on raw reads
#       02_trimmed/           trimmed FASTQ + fastp/trimmomatic report
#       03_fastqc_trimmed/    FastQC on trimmed reads
#       04_reference/         reference + .fai + .dict + BWA index
#       05_alignment/         sorted / dedup BAM + flagstat + dup metrics
#       06_variants/          raw VCF, SNP+indel filtered, PASS VCF
#       07_annotation/        normalised, SnpEff annotated, SnpSift TSV
#       08_stats/             bcftools stats summary
#       logs/pipeline.log     complete stdout/stderr for the run
###############################################################################
set -euo pipefail

# =============================================================================
#  GLOBAL DEFAULTS
# =============================================================================
WORKDIR="${WORKDIR:-$PWD}"
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 4)}"
PLOIDY="${PLOIDY:-2}"
TRIMMER="${TRIMMER:-fastp}"
SORT_MEM="${SORT_MEM:-512M}"
SNPEFF_DB="${SNPEFF_DB:-}"

# --- PLOIDY sanity reminder --------------------------------------------------
# M. tuberculosis and all other bacteria are haploid. Running GATK at the
# default ploidy=2 on a bacterial sample inflates variant counts with spurious
# heterozygous calls. If you're using this pipeline for MTB, export PLOIDY=1.
if [ "$PLOIDY" = "2" ]; then
    printf '\n\033[1;33m[NOTE] PLOIDY is %s (default). For bacteria (e.g. MTB) set PLOIDY=1.\033[0m\n' "$PLOIDY"
fi

GATK_VERSION="4.5.0.0"
GATK_DIR="/opt/gatk-${GATK_VERSION}"
TRIMMOMATIC_VERSION="0.39"
TRIMMOMATIC_DIR="/opt/Trimmomatic-${TRIMMOMATIC_VERSION}"
TRIMMOMATIC_JAR="${TRIMMOMATIC_JAR:-${TRIMMOMATIC_DIR}/trimmomatic-${TRIMMOMATIC_VERSION}.jar}"
TRIMMOMATIC_ADAPTERS="${TRIMMOMATIC_ADAPTERS:-${TRIMMOMATIC_DIR}/adapters/TruSeq3-PE.fa}"
SNPEFF_DIR="/opt/snpEff"

log()   { printf '\n\033[1;34m[%(%H:%M:%S)T] %s\033[0m\n' -1 "$*"; }
warn()  { printf '\n\033[1;33m[WARN] %s\033[0m\n' "$*"; }
die()   { printf '\n\033[1;31m[FAIL] %s\033[0m\n' "$*"; exit 1; }
hdr()   { printf '\n\033[1;35m========== %s ==========\033[0m\n' "$*"; }

# =============================================================================
#  PACKAGE-MANAGER DETECTION + ENSURE_CMD
# =============================================================================
detect_pm() {
    if   command -v apt-get >/dev/null 2>&1; then echo apt
    elif command -v dnf     >/dev/null 2>&1; then echo dnf
    elif command -v yum     >/dev/null 2>&1; then echo yum
    elif command -v pacman  >/dev/null 2>&1; then echo pacman
    elif command -v zypper  >/dev/null 2>&1; then echo zypper
    else echo unknown; fi
}
PM=$(detect_pm)

SUDO=""
[ "$(id -u)" -ne 0 ] && { command -v sudo >/dev/null 2>&1 || die "sudo required"; SUDO="sudo"; }

pm_install() {
    case "$PM" in
        apt)    $SUDO apt-get update -qq
                $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y "$@" ;;
        dnf)    $SUDO dnf install -y "$@" ;;
        yum)    $SUDO yum install -y "$@" ;;
        pacman) $SUDO pacman -Sy --noconfirm "$@" ;;
        zypper) $SUDO zypper --non-interactive install "$@" ;;
        *)      die "Unsupported distro. Please install manually: $*" ;;
    esac
}
ensure_cmd() {
    local cmd="$1" apt_p="$2" dnf_p="$3" pac_p="$4" zyp_p="$5"
    command -v "$cmd" >/dev/null 2>&1 && { log "Found: $cmd"; return; }
    log "Installing $cmd ..."
    case "$PM" in
        apt)     pm_install "$apt_p" ;;
        dnf|yum) pm_install "$dnf_p" ;;
        pacman)  pm_install "$pac_p" ;;
        zypper)  pm_install "$zyp_p" ;;
        *)       die "Please install $cmd manually." ;;
    esac
}

# =============================================================================
#  INSTALL ALL TOOLS  (runs once, up front — before any sample is processed)
# =============================================================================
install_tools() {
    hdr "Tool installation / verification"
    log "Package manager: $PM"

    ensure_cmd wget      wget        wget             wget         wget
    ensure_cmd unzip     unzip       unzip            unzip        unzip
    ensure_cmd gunzip    gzip        gzip             gzip         gzip
    ensure_cmd java      default-jre java-17-openjdk  jre-openjdk  java-17-openjdk
    ensure_cmd fastqc    fastqc      fastqc           fastqc       fastqc
    ensure_cmd bwa       bwa         bwa              bwa          bwa
    ensure_cmd samtools  samtools    samtools         samtools     samtools
    ensure_cmd bcftools  bcftools    bcftools         bcftools     bcftools

    # The `gatk` wrapper does `/usr/bin/env python`. Ubuntu 20.04+/WSL only
    # has python3 — fix by installing python-is-python3, or symlinking.
    if ! command -v python >/dev/null 2>&1; then
        log "Python missing (GATK wrapper needs it) — providing it ..."
        if [ "$PM" = "apt" ]; then
            pm_install python-is-python3 || pm_install python3
        else
            ensure_cmd python3 python3 python3 python python3
        fi
        if ! command -v python >/dev/null 2>&1 && command -v python3 >/dev/null 2>&1; then
            $SUDO ln -sf "$(command -v python3)" /usr/local/bin/python
        fi
    fi

    # fastp — may not be in RHEL/SUSE repos, fall back to upstream binary
    if [ "$TRIMMER" = "fastp" ] && ! command -v fastp >/dev/null 2>&1; then
        if [ "$PM" = "apt" ] || [ "$PM" = "pacman" ]; then
            pm_install fastp
        else
            log "Installing fastp from upstream binary ..."
            wget -c http://opengene.org/fastp/fastp -O /tmp/fastp
            chmod a+x /tmp/fastp
            $SUDO mv /tmp/fastp /usr/local/bin/
        fi
    fi

    # Trimmomatic — ZIP install
    if [ "$TRIMMER" = "trimmomatic" ] && [ ! -f "$TRIMMOMATIC_JAR" ]; then
        log "Installing Trimmomatic ${TRIMMOMATIC_VERSION} ..."
        wget -c "https://github.com/usadellab/Trimmomatic/files/5854859/Trimmomatic-${TRIMMOMATIC_VERSION}.zip" -O /tmp/trim.zip
        unzip -oq /tmp/trim.zip -d /tmp/
        $SUDO rm -rf "$TRIMMOMATIC_DIR"
        $SUDO mv "/tmp/Trimmomatic-${TRIMMOMATIC_VERSION}" /opt/
    fi

    # GATK 4 — ZIP install
    if ! command -v gatk >/dev/null 2>&1; then
        log "Installing GATK ${GATK_VERSION} ..."
        wget -c "https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip" -O /tmp/gatk.zip
        unzip -oq /tmp/gatk.zip -d /tmp/
        $SUDO rm -rf "$GATK_DIR"
        $SUDO mv "/tmp/gatk-${GATK_VERSION}" /opt/
        $SUDO ln -sf "${GATK_DIR}/gatk" /usr/local/bin/gatk
    fi

    # SnpEff — only if user requested annotation
    if [ -n "$SNPEFF_DB" ] && [ ! -f "${SNPEFF_DIR}/snpEff.jar" ]; then
        log "Installing SnpEff ..."
        wget -c https://snpeff.blob.core.windows.net/versions/snpEff_latest_core.zip -O /tmp/snpeff.zip
        unzip -oq /tmp/snpeff.zip -d /tmp/
        $SUDO rm -rf "$SNPEFF_DIR"
        $SUDO mv /tmp/snpEff /opt/
    fi
}

# =============================================================================
#  AUTO-DISCOVERY  (find the reference + all paired reads in $WORKDIR)
# =============================================================================
auto_find_reference() {
    # Prefer uncompressed .fna/.fa/.fasta; fall back to .gz
    local candidates=()
    shopt -s nullglob
    for ext in fna fa fasta; do
        for f in "$WORKDIR"/*."$ext"; do candidates+=("$f"); done
    done
    if [ ${#candidates[@]} -eq 0 ]; then
        for ext in fna fa fasta; do
            for f in "$WORKDIR"/*."$ext".gz; do candidates+=("$f"); done
        done
    fi
    shopt -u nullglob
    case ${#candidates[@]} in
        0) die "No reference FASTA (*.fna / *.fa / *.fasta[.gz]) found in $WORKDIR" ;;
        1) echo "${candidates[0]}" ;;
        *) die "Multiple reference FASTAs found: ${candidates[*]}. Pass the one to use as the 1st argument." ;;
    esac
}

auto_find_pairs() {
    # Emit "R1<TAB>R2" lines for every paired fastq.gz in $WORKDIR.
    # Supports <name>_1 / <name>_2, <name>_R1 / <name>_R2, and .fq / .fastq.
    local r1 r2
    shopt -s nullglob
    for r1 in "$WORKDIR"/*_1.fastq.gz "$WORKDIR"/*_1.fq.gz \
              "$WORKDIR"/*_R1.fastq.gz "$WORKDIR"/*_R1.fq.gz; do
        r2="${r1/_1.fastq.gz/_2.fastq.gz}"
        [ "$r1" = "$r2" ] && r2="${r1/_1.fq.gz/_2.fq.gz}"
        [ "$r1" = "$r2" ] && r2="${r1/_R1.fastq.gz/_R2.fastq.gz}"
        [ "$r1" = "$r2" ] && r2="${r1/_R1.fq.gz/_R2.fq.gz}"
        [ -f "$r2" ] && printf '%s\t%s\n' "$r1" "$r2"
    done
    shopt -u nullglob
}

# =============================================================================
#  PROCESS ONE PAIR  (all per-sample work lives here)
# =============================================================================
run_one_sample() {
    local REF_IN="$1" R1_IN="$2" R2_IN="$3"
    REF_IN="$(readlink -f "$REF_IN")"
    R1_IN="$(readlink -f "$R1_IN")"
    R2_IN="$(readlink -f "$R2_IN")"

    # --- sample name -------------------------------------------------------
    local SAMPLE="${SAMPLE_OVERRIDE:-}"
    if [ -z "$SAMPLE" ]; then
        SAMPLE=$(basename "$R1_IN")
        SAMPLE="${SAMPLE%.gz}"
        SAMPLE="${SAMPLE%.fastq}"
        SAMPLE="${SAMPLE%.fq}"
        SAMPLE="${SAMPLE%_R1}"
        SAMPLE="${SAMPLE%_1}"
    fi
    local OUTDIR="$WORKDIR/results_${SAMPLE}"

    # --- output tree -------------------------------------------------------
    local D_IN="$OUTDIR/00_inputs"
    local D_QC1="$OUTDIR/01_fastqc_raw"
    local D_TRIM="$OUTDIR/02_trimmed"
    local D_QC2="$OUTDIR/03_fastqc_trimmed"
    local D_REF="$OUTDIR/04_reference"
    local D_ALN="$OUTDIR/05_alignment"
    local D_VAR="$OUTDIR/06_variants"
    local D_ANN="$OUTDIR/07_annotation"
    local D_STAT="$OUTDIR/08_stats"
    local D_LOG="$OUTDIR/logs"
    mkdir -p "$D_IN" "$D_QC1" "$D_TRIM" "$D_QC2" "$D_REF" "$D_ALN" "$D_VAR" "$D_ANN" "$D_STAT" "$D_LOG"

    hdr "Sample: $SAMPLE   (ploidy=$PLOIDY, trimmer=$TRIMMER, threads=$THREADS)"
    log "Reference : $REF_IN"
    log "R1 / R2   : $R1_IN  |  $R2_IN"
    log "Output    : $OUTDIR"
    log "Full log  : $D_LOG/pipeline.log"

    # Run the per-sample body in a subshell so redirect, cd, and `set` don't
    # leak between samples; `|| return` propagates failure for the summary.
    (
        set -euo pipefail
        exec > >(tee -a "$D_LOG/pipeline.log") 2>&1

        # --- stage inputs ---------------------------------------------------
        log "Step 0 — staging inputs  (-> $D_IN)"
        ln -sf "$R1_IN" "$D_IN/$(basename "$R1_IN")"
        ln -sf "$R2_IN" "$D_IN/$(basename "$R2_IN")"
        local R1="$D_IN/$(basename "$R1_IN")"
        local R2="$D_IN/$(basename "$R2_IN")"

        # --- reference copy / decompress ------------------------------------
        local REF_BASE REF
        REF_BASE="$(basename "$REF_IN")"
        case "$REF_BASE" in
            *.gz) REF="$D_REF/${REF_BASE%.gz}"
                  [ -f "$REF" ] || gunzip -c "$REF_IN" > "$REF" ;;
            *)    REF="$D_REF/$REF_BASE"
                  [ -f "$REF" ] || cp -f "$REF_IN" "$REF" ;;
        esac

        # --- FastQC raw -----------------------------------------------------
        log "Step 1 — FastQC raw  (-> $D_QC1)"
        fastqc -t "$THREADS" -o "$D_QC1" "$R1" "$R2"

        # --- Trimming -------------------------------------------------------
        log "Step 2 — Trim with $TRIMMER  (-> $D_TRIM)"
        local TR1 TR2
        if [ "$TRIMMER" = "fastp" ]; then
            TR1="$D_TRIM/${SAMPLE}_trim_1.fastq.gz"
            TR2="$D_TRIM/${SAMPLE}_trim_2.fastq.gz"
            fastp -i "$R1" -I "$R2" \
                  -o "$TR1" -O "$TR2" \
                  --detect_adapter_for_pe \
                  -l 50 -q 20 --thread "$THREADS" \
                  --html "$D_TRIM/${SAMPLE}_fastp.html" \
                  --json "$D_TRIM/${SAMPLE}_fastp.json"
        elif [ "$TRIMMER" = "trimmomatic" ]; then
            TR1="$D_TRIM/${SAMPLE}_paired_1.fastq.gz"
            TR2="$D_TRIM/${SAMPLE}_paired_2.fastq.gz"
            java -jar "$TRIMMOMATIC_JAR" PE -threads "$THREADS" -phred33 \
                "$R1" "$R2" \
                "$TR1" "$D_TRIM/${SAMPLE}_unpaired_1.fastq.gz" \
                "$TR2" "$D_TRIM/${SAMPLE}_unpaired_2.fastq.gz" \
                ILLUMINACLIP:${TRIMMOMATIC_ADAPTERS}:2:30:10 \
                LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50 \
                2> "$D_TRIM/${SAMPLE}_trim.log"
        else
            die "TRIMMER must be fastp or trimmomatic"
        fi

        # --- FastQC trimmed -------------------------------------------------
        log "Step 3 — FastQC trimmed  (-> $D_QC2)"
        fastqc -t "$THREADS" -o "$D_QC2" "$TR1" "$TR2"

        # --- Reference indexes  (done once per sample, cached) --------------
        log "Step 4 — BWA/GATK/faidx on reference  (-> $D_REF)"
        [ -f "${REF}.bwt" ] || bwa index "$REF"
        [ -f "${REF}.fai" ] || samtools faidx "$REF"
        local DICT="${REF%.*}.dict"
        [ -f "$DICT" ]     || gatk CreateSequenceDictionary -R "$REF"

        # --- BWA-MEM align --------------------------------------------------
        log "Step 5 — BWA-MEM  (-> $D_ALN)"
        local ALN="$D_ALN/${SAMPLE}.aligned.bam"
        bwa mem -t "$THREADS" \
                -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tLB:lib1\tPL:ILLUMINA" \
                "$REF" "$TR1" "$TR2" \
          | samtools view -@ "$THREADS" -bS - > "$ALN"

        # --- sort + index (memory-capped) -----------------------------------
        log "Step 6 — sort + index BAM"
        local SORTED="$D_ALN/${SAMPLE}.sorted.bam"
        local SORT_THREADS=$(( THREADS > 4 ? 4 : THREADS ))
        mkdir -p "$D_ALN/sort_tmp"
        samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" \
                      -T "$D_ALN/sort_tmp/${SAMPLE}.sort" \
                      -o "$SORTED" "$ALN"
        samtools index "$SORTED"
        samtools flagstat "$SORTED" > "$D_ALN/${SAMPLE}.flagstat.txt"
        rm -f "$ALN"; rm -rf "$D_ALN/sort_tmp"

        # --- MarkDuplicates -------------------------------------------------
        log "Step 7 — MarkDuplicates"
        local DEDUP="$D_ALN/${SAMPLE}.dedup.bam"
        gatk MarkDuplicates \
            -I "$SORTED" -O "$DEDUP" \
            -M "$D_ALN/${SAMPLE}.dup_metrics.txt" \
            --CREATE_INDEX true --VALIDATION_STRINGENCY LENIENT

        # --- HaplotypeCaller ------------------------------------------------
        log "Step 8 — HaplotypeCaller ploidy=$PLOIDY  (-> $D_VAR)"
        local RAW_VCF="$D_VAR/${SAMPLE}.raw.vcf.gz"
        gatk HaplotypeCaller -R "$REF" -I "$DEDUP" -ploidy "$PLOIDY" -O "$RAW_VCF"

        # --- SNP / indel filter --------------------------------------------
        log "Step 9 — split + filter + merge"
        local SNPS="$D_VAR/${SAMPLE}.snps.vcf.gz"
        local INDELS="$D_VAR/${SAMPLE}.indels.vcf.gz"
        local SNPS_F="$D_VAR/${SAMPLE}.snps.filt.vcf.gz"
        local INDELS_F="$D_VAR/${SAMPLE}.indels.filt.vcf.gz"
        local FILT="$D_VAR/${SAMPLE}.filt.vcf.gz"
        local PASS="$D_VAR/${SAMPLE}.pass.vcf.gz"

        gatk SelectVariants -R "$REF" -V "$RAW_VCF" --select-type-to-include SNP   -O "$SNPS"
        gatk SelectVariants -R "$REF" -V "$RAW_VCF" --select-type-to-include INDEL -O "$INDELS"

        gatk VariantFiltration -R "$REF" -V "$SNPS" \
            --filter-expression "QD < 2.0"              --filter-name "LowQD"   \
            --filter-expression "FS > 60.0"             --filter-name "FSbias"  \
            --filter-expression "MQ < 40.0"             --filter-name "LowMQ"   \
            --filter-expression "MQRankSum < -12.5"     --filter-name "LowMQRS" \
            --filter-expression "ReadPosRankSum < -8.0" --filter-name "LowRPRS" \
            --filter-expression "SOR > 3.0"             --filter-name "HighSOR" \
            -O "$SNPS_F"

        gatk VariantFiltration -R "$REF" -V "$INDELS" \
            --filter-expression "QD < 2.0"               --filter-name "LowQD"   \
            --filter-expression "FS > 200.0"             --filter-name "FSbias"  \
            --filter-expression "ReadPosRankSum < -20.0" --filter-name "LowRPRS" \
            --filter-expression "SOR > 10.0"             --filter-name "HighSOR" \
            -O "$INDELS_F"

        gatk MergeVcfs      -I "$SNPS_F" -I "$INDELS_F" -O "$FILT"
        gatk SelectVariants -R "$REF" -V "$FILT" --exclude-filtered -O "$PASS"

        # --- POST-VCF: bcftools norm ---------------------------------------
        log "Post 1 — bcftools norm  (-> $D_ANN)"
        local NORM="$D_ANN/${SAMPLE}.norm.vcf.gz"
        bcftools norm -f "$REF" -m -any -Oz -o "$NORM" "$PASS"
        bcftools index -t "$NORM"

        # --- POST-VCF: SnpEff annotation (optional) ------------------------
        if [ -n "$SNPEFF_DB" ] && [ -f "${SNPEFF_DIR}/snpEff.jar" ]; then
            log "Post 2 — SnpEff ($SNPEFF_DB)"
            local ANN_VCF="$D_ANN/${SAMPLE}.annot.vcf"
            ( cd "$D_ANN"
              java -jar ${SNPEFF_DIR}/snpEff.jar download -v "$SNPEFF_DB" || true
              java -jar ${SNPEFF_DIR}/snpEff.jar -v "$SNPEFF_DB" "$NORM" > "$ANN_VCF"
              [ -f snpEff_summary.html ] && mv snpEff_summary.html "${SAMPLE}_snpeff_summary.html"
              [ -f snpEff_genes.txt    ] && mv snpEff_genes.txt    "${SAMPLE}_snpeff_genes.txt"
            )
            log "Post 3 — SnpSift filter (HIGH + MODERATE)"
            java -jar ${SNPEFF_DIR}/SnpSift.jar filter \
                "( ANN[0].IMPACT = 'HIGH' ) | ( ANN[0].IMPACT = 'MODERATE' )" \
                "$ANN_VCF" > "$D_ANN/${SAMPLE}.high_moderate.vcf"
            log "Post 4 — SnpSift extractFields -> TSV"
            java -jar ${SNPEFF_DIR}/SnpSift.jar extractFields \
                "$ANN_VCF" \
                CHROM POS REF ALT QUAL FILTER \
                "ANN[0].GENE" "ANN[0].EFFECT" "ANN[0].IMPACT" "ANN[0].HGVS_P" \
                > "$D_ANN/${SAMPLE}.annot.tsv"
        else
            warn "SNPEFF_DB not set — skipping functional annotation."
        fi

        # --- POST-VCF: stats -----------------------------------------------
        log "Post 5 — bcftools stats"
        bcftools stats "$NORM" > "$D_STAT/${SAMPLE}.bcftools_stats.txt"

        log "Sample $SAMPLE DONE."
    )
}

# =============================================================================
#  MAIN  (argument parsing + batch driver)
# =============================================================================
install_tools

REF=""
declare -a PAIR_R1=() PAIR_R2=()

case "$#" in
    0)  # full auto
        REF="$(auto_find_reference)"
        while IFS=$'\t' read -r r1 r2; do
            PAIR_R1+=("$r1"); PAIR_R2+=("$r2")
        done < <(auto_find_pairs)
        ;;
    1)  # reference given, auto-find pairs
        REF="$(readlink -f "$1")"
        [ -f "$REF" ] || die "Reference not found: $1"
        while IFS=$'\t' read -r r1 r2; do
            PAIR_R1+=("$r1"); PAIR_R2+=("$r2")
        done < <(auto_find_pairs)
        ;;
    3)  # explicit trio
        REF="$(readlink -f "$1")"
        [ -f "$REF" ] || die "Reference not found: $1"
        r1="$(readlink -f "$2")"
        r2="$(readlink -f "$3")"
        [ -f "$r1" ] && [ -f "$r2" ] || die "FASTQ reads not found."
        PAIR_R1+=("$r1"); PAIR_R2+=("$r2")
        ;;
    *)
        die "Wrong number of arguments. Run with 0 (auto), 1 (ref only), or 3 (ref + R1 + R2)."
        ;;
esac

if [ ${#PAIR_R1[@]} -eq 0 ]; then
    die "No paired *_1.fastq.gz / *_2.fastq.gz (or _R1/_R2) files found in $WORKDIR"
fi

hdr "Batch plan"
log "Reference : $REF"
log "Samples   : ${#PAIR_R1[@]} pair(s)"
for i in "${!PAIR_R1[@]}"; do
    printf '   [%d] %s  <->  %s\n' "$((i+1))" "$(basename "${PAIR_R1[$i]}")" "$(basename "${PAIR_R2[$i]}")"
done

# -- run each sample; keep going even if one fails, record status ------------
declare -a STATUS=()
for i in "${!PAIR_R1[@]}"; do
    sample_name=$(basename "${PAIR_R1[$i]}")
    sample_name="${sample_name%.gz}"; sample_name="${sample_name%.fastq}"
    sample_name="${sample_name%.fq}";  sample_name="${sample_name%_R1}"
    sample_name="${sample_name%_1}"
    if run_one_sample "$REF" "${PAIR_R1[$i]}" "${PAIR_R2[$i]}"; then
        STATUS+=("OK   $sample_name")
    else
        STATUS+=("FAIL $sample_name")
        warn "Sample $sample_name failed — continuing to next sample."
    fi
done

hdr "Batch summary"
for s in "${STATUS[@]}"; do echo "   $s"; done
echo
echo "Each sample's outputs live under:  $WORKDIR/results_<SAMPLE>/"
echo "Look at  results_<SAMPLE>/logs/pipeline.log  for the full run log."
