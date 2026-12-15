#!/usr/bin/env Rscript
# Pan-UKB platelet example: susieR 0.14.2 estimate_s_rss + kriging_rss on the exact z and LD given to SuSiE (bbj_fit.py).
# Usage: Rscript run_kriging_bbj.R IN_DIR N OUT_TSV
#   IN_DIR/z.tsv  column z;  IN_DIR/R.bin  float32 p x p
# Output: a header comment "# s=..." then one row per variant: condmean, condvar, z_std_diff, logLR,
# outlier (susieR's rule: logLR > 2 and |z| > 2).
suppressPackageStartupMessages(library(susieR))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3) stop("usage: run_kriging_bbj.R IN_DIR N OUT_TSV")
z <- read.table(file.path(a[1], "z.tsv"), header = TRUE)$z
p <- length(z); n <- as.numeric(a[2])
con <- file(file.path(a[1], "R.bin"), "rb")
# readBin takes at most 2^31 - 1 values per call: read the (symmetric) matrix in column blocks
R <- matrix(0, p, p)
b <- max(1, floor(2e9 / p))
for (j in seq(1, p, by = b)) {
  k <- min(b, p - j + 1)
  R[, j:(j + k - 1)] <- readBin(con, "numeric", n = p * k, size = 4)
}
close(con)
R <- (R + t(R)) / 2
s <- estimate_s_rss(z, R, n = n)
k <- kriging_rss(z, R, n = n, s = s)
cd <- k$conditional_dist
cd$outlier <- cd$logLR > 2 & abs(cd$z) > 2
tmp <- paste0(a[3], ".tmp")
writeLines(sprintf("# s=%.8g", s), tmp)
write.table(cd[, c("condmean", "condvar", "z_std_diff", "logLR", "outlier")], tmp, sep = "\t", quote = FALSE,
            row.names = FALSE, append = TRUE)
file.rename(tmp, a[3])
