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
