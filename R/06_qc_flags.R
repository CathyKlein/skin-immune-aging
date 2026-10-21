# R/06_qc_flags.R
# Regenerate the pre-specified QC flags from the sample attributes.
#
# Rule, from docs/analysis_protocol.md, section "Quality control":
# more than 5 median absolute deviations from the cohort median, in the
# unfavourable direction only, on any of six library-composition metrics.
# MAD rather than SD because SD is inflated by the outliers it is used to
# detect. The threshold was fixed before any outcome was available.
#
# Flagged samples are KEPT in the primary analysis. They define sensitivity
# analysis S1 (n = 629), which is why the flags must be reproducible from
# this script rather than from a console session.
#
# Run with: Rscript R/06_qc_flags.R      (from the repository root)

library(data.table)

K        <- 5
HIGH_BAD <- c("SMDPMPRT", "SM3PBMD", "SMRRNART")
LOW_BAD  <- c("SMMAPRT", "SMEXNCRT", "SMGNSDTC")
METRICS  <- c(HIGH_BAD, LOW_BAD)

meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]

stopifnot(all(METRICS %in% names(meta)))
stopifnot("SAMPID" %in% names(meta))
cat("samples read:", nrow(meta), "\n")
if (nrow(meta) != 651)
  cat("NOTE: protocol states 651 samples; this run has", nrow(meta), "\n")

## ---- apply the rule, one metric at a time ---------------------------------
flags <- matrix(FALSE, nrow(meta), length(METRICS),
                dimnames = list(NULL, METRICS))

cat("\nmetric        median        MAD   threshold   flagged  direction\n")
for (v in METRICS) {
  x    <- as.numeric(meta[[v]])
  med  <- median(x, na.rm = TRUE)
  m    <- mad(x, na.rm = TRUE)          # R scales by 1.4826 by default
  if (!is.finite(m) || m == 0)
    stop("MAD is zero or undefined for ", v, " - rule cannot be applied")
  high <- v %in% HIGH_BAD
  cut  <- if (high) med + K * m else med - K * m
  f    <- if (high) x > cut else x < cut
  f[is.na(f)] <- FALSE
  flags[, v] <- f
  cat(sprintf("%-10s %10.4f %10.4f %11.4f %9d  %s\n",
              v, med, m, cut, sum(f), if (high) "high is bad" else "low is bad"))
}

## ---- reconcile per-metric counts against unique samples -------------------
n_flags <- rowSums(flags)
raised  <- sum(flags)
unique_flagged <- sum(n_flags > 0)

cat("\nflags raised across all metrics :", raised, "\n")
cat("unique samples flagged          :", unique_flagged, "\n")
cat("difference (double counting)    :", raised - unique_flagged, "\n")

cat("\nsamples by number of metrics failed\n")
print(table(n_flags[n_flags > 0]))

if (any(n_flags > 1)) {
  cat("\nsamples failing more than one metric\n")
  for (i in which(n_flags > 1))
    cat("   ", meta$SAMPID[i], "->",
        paste(METRICS[flags[i, ]], collapse = ", "), "\n")
}

## ---- write ----------------------------------------------------------------
reason <- vapply(seq_len(nrow(flags)), function(i) {
  if (n_flags[i] == 0) return("")
  v <- METRICS[flags[i, ]]
  paste(ifelse(v %in% HIGH_BAD, paste0("high ", v), paste0("low ", v)),
        collapse = "; ")
}, character(1))

out <- data.table(SAMPID = meta$SAMPID)
out <- cbind(out, meta[, ..METRICS])
out[, N_FLAGS   := n_flags]
out[, QC_FAIL   := n_flags > 0]
out[, QC_REASON := reason]

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(out, "results/tables/qc_flags.csv")
cat("\nwritten: results/tables/qc_flags.csv  (", nrow(out), "rows,",
    sum(out$QC_FAIL), "flagged )\n")

cat("\nflagged sample IDs\n")
cat(paste("   ", out[QC_FAIL == TRUE, SAMPID]), sep = "\n")
