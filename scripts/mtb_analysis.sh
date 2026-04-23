#!/usr/bin/env bash
###############################################################################
#  MTB DOWNSTREAM ANALYSIS  (runs AFTER post_pipeline.sh)
#
#  What it does:
#    1.  Installs the user-supplied CUSTOM SnpEff database Mtb955_v2
#        (from MTB_Example/Mtb955_v2/)  into $SNPEFF_DIR/data/Mtb955_v2/
#    2.  Finds the cohort VCF produced by post_pipeline.sh  (or falls back
#        to any *.vcf.gz in the folder tree).
#    3.  Splits the cohort into per-sample VCFs.
#    4.  Annotates every per-sample VCF with SnpEff using Mtb955_v2.
#    5.  Converts each annotated VCF to a MAF file
#        (columns compatible with maftools::read.maf).
#    6.  Combines the per-sample MAFs into cohort.maf.
#    7.  Auto-installs R + maftools if needed.
#    8.  Runs a built-in maftools R script to produce:
#           mafsum.pdf   (plotmafSummary)
#           MTB.pdf      (oncoplot)
#           oncostrip.pdf
#           gene_mutinfo_*.txt  (write.mafSummary tables)
#
#  USAGE:
#    chmod +x mtb_analysis.sh
#    ./mtb_analysis.sh                         # full auto
#    ./mtb_analysis.sh path/to/MTB_Example     # give the example folder
#    ./mtb_analysis.sh MTB_Example cohort.vcf  # also pass a specific VCF
#
#  ENV:
#    MTB_EXAMPLE   path to the MTB_Example folder
#                  (default: ./MTB_Example or ../MTB_Example)
#    SNPEFF_DIR    SnpEff install dir   (default: /opt/snpEff)
#    OUTDIR        output dir           (default: ./mtb_analysis)
#    THREADS       CPU threads          (default: nproc)
###############################################################################
set -euo pipefail

WORKDIR="${WORKDIR:-$PWD}"
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 4)}"
SNPEFF_DIR="${SNPEFF_DIR:-/opt/snpEff}"
OUTDIR="${OUTDIR:-$WORKDIR/mtb_analysis}"
SNPEFF_DB="Mtb955_v2"

log()  { printf '\n\033[1;34m[%(%H:%M:%S)T] %s\033[0m\n' -1 "$*"; }
warn() { printf '\n\033[1;33m[WARN] %s\033[0m\n' "$*"; }
die()  { printf '\n\033[1;31m[FAIL] %s\033[0m\n' "$*"; exit 1; }
hdr()  { printf '\n\033[1;35m========== %s ==========\033[0m\n' "$*"; }

SUDO=""
[ "$(id -u)" -ne 0 ] && { command -v sudo >/dev/null 2>&1 || die "sudo required"; SUDO="sudo"; }

# =============================================================================
# 1.  LOCATE INPUTS
# =============================================================================
MTB_EXAMPLE="${MTB_EXAMPLE:-}"
USER_VCF=""
case "$#" in
    0) : ;;
    1) MTB_EXAMPLE="$1" ;;
    2) MTB_EXAMPLE="$1"; USER_VCF="$2" ;;
    *) die "Usage: $0 [MTB_Example_dir [cohort.vcf]]" ;;
esac

if [ -z "$MTB_EXAMPLE" ]; then
    for d in "$WORKDIR/MTB_Example" "$WORKDIR/../MTB_Example" "$WORKDIR/mtb_example"; do
        [ -d "$d" ] && MTB_EXAMPLE="$d" && break
    done
fi
[ -d "${MTB_EXAMPLE:-/nonexistent}" ] || die "MTB_Example folder not found — pass it as the 1st argument."
MTB_EXAMPLE="$(readlink -f "$MTB_EXAMPLE")"

DB_SRC="$MTB_EXAMPLE/$SNPEFF_DB"
[ -f "$DB_SRC/snpEffectPredictor.bin" ] || die "Missing $DB_SRC/snpEffectPredictor.bin"

# Find the cohort VCF
if [ -z "$USER_VCF" ]; then
    for v in "$WORKDIR/post_results/05_joint/cohort.norm.vcf.gz" \
             "$WORKDIR/post_results/05_joint/cohort.vcf.gz"; do
        [ -f "$v" ] && USER_VCF="$v" && break
    done
fi
# fallback: any *.vcf.gz with FORMAT column
if [ -z "$USER_VCF" ]; then
    while IFS= read -r v; do USER_VCF="$v"; break; done < <(find "$WORKDIR" -maxdepth 4 -name '*.vcf.gz' 2>/dev/null | head -1)
fi
[ -n "$USER_VCF" ] && [ -f "$USER_VCF" ] || die "No VCF found — pass one as 2nd argument."
USER_VCF="$(readlink -f "$USER_VCF")"

# Reference (for bcftools norm if ever needed)
REF=""
for r in "$MTB_EXAMPLE"/*.fna "$MTB_EXAMPLE"/*.fa "$MTB_EXAMPLE"/*.fasta \
         "$DB_SRC"/*.fa "$DB_SRC"/*.fna "$DB_SRC"/*.fasta \
         "$WORKDIR"/*.fna "$WORKDIR"/*.fa "$WORKDIR"/*.fasta; do
    [ -f "$r" ] && REF="$r" && break
done

# =============================================================================
# 2.  OUTPUT LAYOUT
# =============================================================================
D_SNP="$OUTDIR/01_snpeff_Mtb955"
D_MAF="$OUTDIR/02_maf"
D_PDF="$OUTDIR/03_plots"
D_TAB="$OUTDIR/04_tables"
D_LOG="$OUTDIR/logs"
mkdir -p "$D_SNP" "$D_MAF" "$D_PDF" "$D_TAB" "$D_LOG"
LOG="$D_LOG/mtb_analysis.log"
exec > >(tee -a "$LOG") 2>&1

hdr "MTB downstream analysis"
log "MTB_Example      : $MTB_EXAMPLE"
log "SnpEff DB source : $DB_SRC"
log "VCF input        : $USER_VCF"
[ -n "$REF" ] && log "Reference        : $REF"
log "Output           : $OUTDIR"

# =============================================================================
# 3.  VERIFY / INSTALL TOOLS
# =============================================================================
for t in bcftools java awk; do
    command -v "$t" >/dev/null 2>&1 || die "Required tool missing: $t  (run ngs_pipeline.sh first)"
done

# -- SnpEff ----------------------------------------------------------------
install_snpeff() {
    # Already installed?
    if [ -f "${SNPEFF_DIR}/snpEff.jar" ]; then
        log "SnpEff present at $SNPEFF_DIR"; return 0
    fi

    command -v unzip >/dev/null 2>&1 \
        || $SUDO apt-get install -y unzip \
        || $SUDO dnf install -y unzip \
        || $SUDO pacman -Sy --noconfirm unzip \
        || true

    local ZIP="/tmp/snpeff.zip"
    # Accept a pre-downloaded zip placed by the user
    if [ -n "${SNPEFF_ZIP:-}" ] && [ -s "${SNPEFF_ZIP}" ]; then
        log "Using user-supplied zip: $SNPEFF_ZIP"; ZIP="$SNPEFF_ZIP"
    elif [ -s "$ZIP" ] && file "$ZIP" 2>/dev/null | grep -qi zip; then
        log "Using cached zip: $ZIP"
    else
        # Try every mirror we know about, with wget then curl.  Blob URL
        # is the canonical one; SourceForge is almost always reachable if
        # Azure is blocked.  GitHub Pages hosts small redirect pages.
        local MIRRORS=(
            "https://snpeff.blob.core.windows.net/versions/snpEff_latest_core.zip"
            "https://sourceforge.net/projects/snpeff/files/snpEff_latest_core.zip/download"
            "https://downloads.sourceforge.net/project/snpeff/snpEff_latest_core.zip"
            "https://master.dl.sourceforge.net/project/snpeff/snpEff_latest_core.zip"
            "https://snpeff.blob.core.windows.net/versions/snpEff_v5_2a_core.zip"
            "https://snpeff.blob.core.windows.net/versions/snpEff_v5_1_core.zip"
        )
        local got=""
        for url in "${MIRRORS[@]}"; do
            log "SnpEff: trying $url"
            rm -f "$ZIP"
            # try wget
            if wget --timeout=30 --tries=2 -q --show-progress -O "$ZIP" "$url" 2>/dev/null; then
                [ -s "$ZIP" ] && file "$ZIP" 2>/dev/null | grep -qi zip && got=1 && break
            fi
            # try curl (follows redirects, tolerates ipv6 issues)
            if command -v curl >/dev/null 2>&1 \
               && curl -fsSL --connect-timeout 30 --retry 2 "$url" -o "$ZIP" 2>/dev/null; then
                [ -s "$ZIP" ] && file "$ZIP" 2>/dev/null | grep -qi zip && got=1 && break
            fi
            warn "Mirror failed: $url"
        done

        if [ -z "$got" ]; then
            # Last-ditch: try the old Debian package (snpeff 4.3 — ancient but works)
            warn "All mirrors failed — trying system package (may be an old version)"
            if command -v apt-get >/dev/null 2>&1 && \
               $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y snpeff 2>/dev/null; then
                for cand in /usr/share/snpeff /usr/share/java; do
                    if [ -f "$cand/snpEff.jar" ] || [ -f "$cand/snpeff.jar" ]; then
                        $SUDO mkdir -p "$SNPEFF_DIR/data"
                        [ -f "$cand/snpEff.jar" ] && $SUDO cp -f "$cand/snpEff.jar" "$SNPEFF_DIR/"
                        [ -f "$cand/snpeff.jar" ] && $SUDO cp -f "$cand/snpeff.jar" "$SNPEFF_DIR/snpEff.jar"
                        [ -f "$cand/SnpSift.jar" ] && $SUDO cp -f "$cand/SnpSift.jar" "$SNPEFF_DIR/"
                        [ -f "$cand/snpsift.jar" ] && $SUDO cp -f "$cand/snpsift.jar" "$SNPEFF_DIR/SnpSift.jar"
                        [ -f "$cand/snpeff.config" ] && $SUDO cp -f "$cand/snpeff.config" "$SNPEFF_DIR/snpEff.config"
                        [ -f "$cand/snpEff.config" ] && $SUDO cp -f "$cand/snpEff.config" "$SNPEFF_DIR/snpEff.config"
                        [ -f "$SNPEFF_DIR/snpEff.jar" ] && return 0
                    fi
                done
            fi
            cat >&2 <<EOF

============================================================================
SnpEff could not be downloaded from any mirror. Your machine cannot reach:
   snpeff.blob.core.windows.net  (Azure)  or  sourceforge.net
This is a network / DNS / firewall issue on the machine — no script can
work around it.

MANUAL FIX (takes 1 minute):
 1. On any machine with internet access, download:
       https://pcingola.github.io/SnpEff/download/
    (or any SourceForge mirror — look for snpEff_latest_core.zip)
 2. Copy that zip to THIS machine at:
       /tmp/snpeff.zip
 3. Re-run this script.  It will detect the cached zip and use it.

Or set SNPEFF_ZIP=/path/to/zip and re-run.
============================================================================
EOF
            exit 1
        fi
    fi

    log "Extracting SnpEff ..."
    rm -rf /tmp/snpEff
    unzip -oq "$ZIP" -d /tmp/
    $SUDO rm -rf "$SNPEFF_DIR"
    $SUDO mv /tmp/snpEff "$SNPEFF_DIR"
    [ -f "${SNPEFF_DIR}/snpEff.jar" ] || die "SnpEff install failed — $ZIP was not a valid SnpEff distribution"
    log "SnpEff installed at $SNPEFF_DIR"
}
install_snpeff

# -- R + maftools (install once) -------------------------------------------
if ! command -v R >/dev/null 2>&1; then
    log "Installing R ..."
    if   command -v apt-get >/dev/null 2>&1; then $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y r-base
    elif command -v dnf     >/dev/null 2>&1; then $SUDO dnf install -y R
    elif command -v yum     >/dev/null 2>&1; then $SUDO yum install -y R
    elif command -v pacman  >/dev/null 2>&1; then $SUDO pacman -Sy --noconfirm r
    elif command -v zypper  >/dev/null 2>&1; then $SUDO zypper --non-interactive install R-base
    else die "Please install R manually."; fi
fi

# Give R a user-writable library path so `install.packages` actually works
# without sudo. Without this, maftools installation silently fails and the
# pdf() plots never render — leaving 03_plots/ and 04_tables/ empty.
export R_LIBS_USER="${R_LIBS_USER:-$HOME/R/library}"
mkdir -p "$R_LIBS_USER"

# System libraries maftools (and its transitive deps) need on Debian/Ubuntu.
# curl + libxml2 + openssl + fontconfig headers are all indirect deps of
# BiocManager, RCurl, xml2, openssl, systemfonts, textshaping, ragg, etc.
if command -v apt-get >/dev/null 2>&1; then
    $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y \
        libcurl4-openssl-dev libxml2-dev libssl-dev \
        libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
        libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev 2>/dev/null || true
fi

# =============================================================================
# 4.  INSTALL THE CUSTOM SnpEff DB
# =============================================================================
hdr "Step 1 — install custom SnpEff database ($SNPEFF_DB)"
DATA_DEST="${SNPEFF_DIR}/data/${SNPEFF_DB}"
$SUDO mkdir -p "$DATA_DEST"
$SUDO cp -f "$DB_SRC/snpEffectPredictor.bin" "$DATA_DEST/"
[ -f "$DB_SRC/genes.gff" ]        && $SUDO cp -f "$DB_SRC/genes.gff"        "$DATA_DEST/genes.gff"
for f in "$DB_SRC"/*.fa "$DB_SRC"/*.fna "$DB_SRC"/*.fasta; do
    [ -f "$f" ] && $SUDO cp -f "$f" "$DATA_DEST/sequences.fa" && break
done

# Ensure snpeff.config has a matching entry
CFG="${SNPEFF_DIR}/snpEff.config"
if ! $SUDO grep -q "^${SNPEFF_DB}.genome" "$CFG" 2>/dev/null; then
    log "Registering $SNPEFF_DB in snpEff.config"
    echo "${SNPEFF_DB}.genome : Mycobacterium tuberculosis H37Rv (custom)" \
        | $SUDO tee -a "$CFG" >/dev/null
    echo "${SNPEFF_DB}.chromosomes : NC_000962.3" \
        | $SUDO tee -a "$CFG" >/dev/null
    echo "${SNPEFF_DB}.NC_000962.3.codonTable : Bacterial_and_Plant_Plastid" \
        | $SUDO tee -a "$CFG" >/dev/null
fi

# =============================================================================
# 5.  SPLIT COHORT INTO PER-SAMPLE VCFs
# =============================================================================
hdr "Step 2 — per-sample VCFs"
mapfile -t SAMPLES < <(bcftools query -l "$USER_VCF")
if [ "${#SAMPLES[@]}" -eq 0 ]; then
    # sites-only VCF — treat the whole thing as one sample
    base=$(basename "$USER_VCF" .vcf.gz); base=${base%.vcf}
    SAMPLES=("$base")
    PER_SAMPLE_VCFS=("$USER_VCF")
else
    PER_SAMPLE_VCFS=()
    for s in "${SAMPLES[@]}"; do
        outv="$D_SNP/${s}.vcf.gz"
        bcftools view -s "$s" -Ou "$USER_VCF" 2>/dev/null \
          | bcftools view -e 'GT="./." | GT="0/0"' -Oz -o "$outv"
        bcftools index -t "$outv"
        PER_SAMPLE_VCFS+=("$outv")
        log "[$s] -> $outv"
    done
fi

# =============================================================================
# 6.  SnpEff ANNOTATION WITH Mtb955_v2
# =============================================================================
hdr "Step 3 — SnpEff annotation with $SNPEFF_DB"
ANN_VCFS=()
for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    inv="${PER_SAMPLE_VCFS[$i]}"
    out_ann="$D_SNP/${s}.ann.vcf"
    log "[$s] snpEff -> $out_ann"
    ( cd "$D_SNP"
      java -Xmx4g -jar "${SNPEFF_DIR}/snpEff.jar" -v "$SNPEFF_DB" "$inv" > "$out_ann"
      [ -f snpEff_summary.html ] && mv snpEff_summary.html "${s}_snpeff_summary.html"
      [ -f snpEff_genes.txt    ] && mv snpEff_genes.txt    "${s}_snpeff_genes.txt"
    )
    ANN_VCFS+=("$out_ann")
done

# =============================================================================
# 7.  VCF -> MAF  (via a small embedded Python converter)
# =============================================================================
hdr "Step 4 — convert annotated VCFs to MAF"

CONVERTER="$D_LOG/snpeff_vcf_to_maf.py"
cat > "$CONVERTER" <<'PY'
#!/usr/bin/env python3
"""
Convert a SnpEff-annotated VCF into a MAF (Mutation Annotation Format) table
that maftools::read.maf can consume directly.
"""
import gzip, io, sys, os, signal

# Make broken pipes (e.g. `| head`) exit quietly instead of a noisy traceback.
try:
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)
except (AttributeError, ValueError):
    pass   # not available on every platform

if len(sys.argv) != 3:
    sys.stderr.write("usage: snpeff_vcf_to_maf.py IN.vcf[.gz] SAMPLE > OUT.maf\n"); sys.exit(1)

vcf_path, sample = sys.argv[1], sys.argv[2]

# SnpEff Sequence-Ontology term  ->  MAF Variant_Classification
SO2MAF = {
    "missense_variant":              "Missense_Mutation",
    "stop_gained":                   "Nonsense_Mutation",
    "stop_lost":                     "Nonstop_Mutation",
    "synonymous_variant":            "Silent",
    "start_lost":                    "Translation_Start_Site",
    "initiator_codon_variant":       "Translation_Start_Site",
    "frameshift_variant":            "Frame_Shift",     # resolved Ins/Del below
    "inframe_insertion":             "In_Frame_Ins",
    "disruptive_inframe_insertion":  "In_Frame_Ins",
    "inframe_deletion":              "In_Frame_Del",
    "disruptive_inframe_deletion":   "In_Frame_Del",
    "splice_acceptor_variant":       "Splice_Site",
    "splice_donor_variant":          "Splice_Site",
    "splice_region_variant":         "Splice_Region",
    "5_prime_UTR_variant":           "5'UTR",
    "3_prime_UTR_variant":           "3'UTR",
    "upstream_gene_variant":         "5'Flank",
    "downstream_gene_variant":       "3'Flank",
    "intergenic_region":             "IGR",
    "intragenic_variant":            "Intron",
    "intron_variant":                "Intron",
    "non_coding_transcript_variant": "RNA",
    "protein_altering_variant":      "Missense_Mutation",
    "conservative_inframe_insertion": "In_Frame_Ins",
    "conservative_inframe_deletion":  "In_Frame_Del",
}

def open_vcf(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "r")

header = ["Hugo_Symbol","Chromosome","Start_Position","End_Position",
          "Reference_Allele","Tumor_Seq_Allele2","Variant_Classification",
          "Variant_Type","HGVSp_Short","Tumor_Sample_Barcode",
          "t_depth","t_ref_count","t_alt_count"]
print("\t".join(header))

with open_vcf(vcf_path) as fh:
    for line in fh:
        if line.startswith("#") or not line.strip(): continue
        f = line.rstrip("\n").split("\t")
        chrom, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
        info = {kv.split("=",1)[0]: (kv.split("=",1)[1] if "=" in kv else "True")
                for kv in f[7].split(";") if kv}
        ann = info.get("ANN","")
        if not ann: continue
        # Just the first (most-severe) annotation is enough for MAF
        first = ann.split(",")[0].split("|")
        # ANN fields: Allele|Annotation|Impact|Gene_Name|Gene_ID|Feature_Type|
        #             Feature_ID|BioType|Rank|HGVS.c|HGVS.p|cDNA.pos|CDS.pos|AA.pos|Distance|Errors
        effect  = first[1] if len(first) > 1 else ""
        gene    = first[3] if len(first) > 3 else ""
        hgvs_p  = first[10] if len(first) > 10 else ""

        for a in alt.split(","):
            # Variant_Type
            if len(ref) == 1 and len(a) == 1: vtype = "SNP"
            elif len(ref) < len(a):           vtype = "INS"
            elif len(ref) > len(a):           vtype = "DEL"
            else:                             vtype = "ONP"

            # Variant_Classification (first matching SO term)
            vclass = "Targeted_Region"
            for term in effect.split("&"):
                if term in SO2MAF:
                    vclass = SO2MAF[term]; break
            if vclass == "Frame_Shift":
                vclass = "Frame_Shift_Ins" if vtype == "INS" else "Frame_Shift_Del"

            # Start/End position (MAF convention)
            if vtype == "DEL":
                start = pos + 1; end = pos + len(ref) - 1
                ref_a = ref[1:]; alt_a = "-"
            elif vtype == "INS":
                start = pos; end = pos + 1
                ref_a = "-"; alt_a = a[1:]
            else:
                start = pos; end = pos + len(ref) - 1
                ref_a = ref; alt_a = a

            # Per-sample depth if present
            t_depth = t_ref = t_alt = ""
            if len(f) > 9:
                fmt = f[8].split(":"); vals = f[9].split(":")
                kv = dict(zip(fmt, vals))
                t_depth = kv.get("DP","")
                ad = kv.get("AD","")
                if "," in ad:
                    parts = ad.split(",")
                    t_ref = parts[0]
                    t_alt = parts[1] if len(parts) > 1 else ""

            print("\t".join([gene or "Unknown", chrom, str(start), str(end),
                             ref_a, alt_a, vclass, vtype, hgvs_p, sample,
                             t_depth, t_ref, t_alt]))
PY
chmod +x "$CONVERTER"
command -v python3 >/dev/null 2>&1 || $SUDO apt-get install -y python3 || $SUDO dnf install -y python3 || true

COMBINED_MAF="$D_MAF/cohort.maf"
: > "$COMBINED_MAF"
HEADER_WRITTEN=""
for i in "${!ANN_VCFS[@]}"; do
    s="${SAMPLES[$i]}"; v="${ANN_VCFS[$i]}"
    per="$D_MAF/${s}.maf"
    # Generate the per-sample MAF once, in full, then reuse on disk.
    # No piping to `head` — that causes Python BrokenPipeError under pipefail.
    python3 "$CONVERTER" "$v" "$s" > "$per"
    if [ -z "$HEADER_WRITTEN" ]; then
        cat "$per" >> "$COMBINED_MAF"            # first file: include header
        HEADER_WRITTEN=1
    else
        tail -n +2 "$per" >> "$COMBINED_MAF"     # rest: skip header
    fi
    nvars=$(( $(wc -l < "$per") - 1 ))
    log "[$s] $nvars variants -> $per"
done
total=$(( $(wc -l < "$COMBINED_MAF") - 1 ))
log "Combined MAF: $COMBINED_MAF  ($total variants)"

# =============================================================================
# 8.  RUN MAFTOOLS (install on first run; may take a few minutes)
# =============================================================================
hdr "Step 5 — maftools plots"

R_SCRIPT="$D_LOG/run_maftools.R"
cat > "$R_SCRIPT" <<RSCRIPT
# Auto-installs maftools on first run, then generates standard plots.
# Use a user-writable library so install.packages works without sudo.
user_lib <- Sys.getenv("R_LIBS_USER", unset = file.path(Sys.getenv("HOME"), "R/library"))
dir.create(user_lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(user_lib, .libPaths()))

ok <- suppressWarnings(require("maftools", quietly = TRUE))
if (!ok) {
    message("Installing BiocManager + maftools into ", user_lib, " (first run only) ...")
    if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos = "https://cloud.r-project.org", lib = user_lib)
    BiocManager::install("maftools", ask = FALSE, update = FALSE, lib = user_lib)
    library(maftools, lib.loc = user_lib)
}

args <- commandArgs(trailingOnly = TRUE)
maf_file   <- args[1]
out_pdf    <- args[2]
out_oncopdf<- args[3]
out_strip  <- args[4]
tab_prefix <- args[5]

laml <- read.maf(maf = maf_file)
cat("\nSample summary:\n"); print(getSampleSummary(laml))
cat("\nGene summary:\n");   print(head(getGeneSummary(laml), 20))

write.mafSummary(maf = laml, basename = tab_prefix)

pdf(out_pdf, width = 12, height = 12, paper = "special", bg = "white")
plotmafSummary(maf = laml, rmOutlier = TRUE, addStat = "median",
               dashboard = TRUE, showBarcodes = TRUE, titvRaw = TRUE)
dev.off()

pdf(out_oncopdf, width = 12, height = 12, paper = "special", bg = "white")
oncoplot(maf = laml, showTumorSampleBarcodes = TRUE, top = 25)
dev.off()

pdf(out_strip, width = 12, height = 8, paper = "special", bg = "white")
oncostrip(maf = laml, top = 10, showTumorSampleBarcodes = TRUE)
dev.off()

cat("maftools: done\n")
RSCRIPT

Rscript --no-save --no-restore "$R_SCRIPT" \
    "$COMBINED_MAF" \
    "$D_PDF/mafsum.pdf" \
    "$D_PDF/MTB.pdf" \
    "$D_PDF/oncostrip.pdf" \
    "$D_TAB/gene_mutinfo" \
  || warn "maftools R step failed — see $LOG. You can re-run Rscript $R_SCRIPT manually."

# =============================================================================
# 9.  FINAL SUMMARY
# =============================================================================
hdr "DONE"
log "SnpEff annotated VCFs : $D_SNP"
log "MAF files             : $D_MAF"
log "Plots (PDF)           : $D_PDF"
log "Summary tables        : $D_TAB"
log "Run log               : $LOG"

echo
echo "================================================================"
echo "  mtb_analysis/"
echo "    01_snpeff_Mtb955/   per-sample SnpEff-annotated VCFs"
echo "    02_maf/             per-sample + cohort MAF files"
echo "    03_plots/           mafsum.pdf, MTB.pdf (oncoplot), oncostrip.pdf"
echo "    04_tables/          gene_mutinfo_* (write.mafSummary output)"
echo "    logs/               full run log + scripts"
echo "================================================================"
