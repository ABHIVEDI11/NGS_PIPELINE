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
d