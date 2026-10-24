# R/14_run_music.R
# Deconvolve the 651 bulk samples against the skin reference.
#
# Method fixed in docs/analysis_protocol.md, Amendment 4 (2026-10-23):
#   flat music_prop over all 19 groups; Est.prop.weighted reported;
#   tree-guided variant not run.
#
# The monocyte / macrophage diagnostic is computed and printed here, before
# any age or sex association is examined.
#
# Run with: Rscript R/14_run_music.R      (from the repository root, in tmux)

t0 <- Sys.time()
suppressMessages({
  library(MuSiC)
  library(SingleCellExperiment)
  library(data.table)
})

IN     <- "data/processed/music"
OUTDIR <- "results/music"
SEED   <- 42
set.seed(SEED)

step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(
  difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

## ---- load and re-check ----------------------------------------------------
bulk <- readRDS(file.path(IN, "bulk_counts.rds"))
sce  <- readRDS(file.path(IN, "reference_sce.rds"))
sinfo <- readRDS(file.path(IN, "bulk_sample_info.rds"))

stopifnot(identical(rownames(bulk), rownames(sce)))
stopifnot(all(c("group", "donor", "compartment") %in% names(colData(sce))))
stopifnot(!any(is.na(bulk)), !any(bulk < 0))

groups <- levels(droplevels(colData(sce)$group))
step("bulk ", nrow(bulk), " x ", ncol(bulk),
     "   reference ", nrow(sce), " x ", ncol(sce),
     "   groups ", length(groups))
stopifnot(length(groups) == 19)

## ---- deconvolve -----------------------------------------------------------
step("running music_prop (slow; verbose output follows) ...")
fit <- music_prop(bulk.mtx  = bulk,
                  sc.sce    = sce,
                  clusters  = "group",
                  samples   = "donor",
                  select.ct = groups,
                  verbose   = TRUE)
step("music_prop finished")

## ---- save immediately, before any diagnostic can fail ---------------------
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
saveRDS(fit, file.path(OUTDIR, "music_fit.rds"))
step("fit saved")

P <- fit$Est.prop.weighted
stopifnot(nrow(P) == ncol(bulk), ncol(P) == length(groups))

## ---- sanity ---------------------------------------------------------------
cat("\n--- estimate checks ---\n")
cat("dimensions                 : ", nrow(P), " x ", ncol(P), "\n")
cat("any NA                     : ", any(is.na(P)), "\n")
cat("any negative               : ", any(P < 0), "\n")
rs <- rowSums(P)
cat("row sums, min / max        : ", sprintf("%.6f / %.6f", min(rs), max(rs)), "\n")
cat("rows summing to 1 (1e-6)   : ", sum(abs(rs - 1) < 1e-6), " of ", nrow(P), "\n")

cat("\nsamples with an exactly zero estimate, per group\n")
z <- sort(colSums(P == 0), decreasing = TRUE)
for (g in names(z)) cat(sprintf("  %-26s %4d of %d\n", g, z[[g]], nrow(P)))

cat("\nmean estimated fraction per group\n")
mf <- sort(colMeans(P), decreasing = TRUE)
for (g in names(mf))
  cat(sprintf("  %-26s %7.4f\n", g, mf[[g]]))

if (!is.null(fit$r.squared.full)) {
  cat("\nper-sample R-squared: ")
  print(summary(fit$r.squared.full))
}

## ---- the pre-specified diagnostic, Amendment 4 ----------------------------
cat("\n--- monocyte / macrophage contingency (Amendment 4) ---\n")
if (all(c("Monocyte", "Macrophage") %in% colnames(P))) {
  rho <- cor(P[, "Monocyte"], P[, "Macrophage"], method = "spearman")
  cat(sprintf("Spearman correlation       : %+.3f\n", rho))
  cat("pre-specified threshold    : -0.500\n")
  cat("decision                   : ",
      if (is.na(rho)) "UNDEFINED - one group is constant"
      else if (rho < -0.5) "MERGE into mononuclear phagocyte"
      else "KEEP separate", "\n")
} else {
  cat("one of the two groups is absent from the estimate\n")
}

## ---- derived outcome: total immune fraction -------------------------------
cmp <- unique(data.table(group = as.character(colData(sce)$group),
                         compartment = as.character(colData(sce)$compartment)))
immune <- cmp[compartment == "immune", group]
cat("\nimmune groups (", length(immune), "): ",
    paste(sort(immune), collapse = ", "), "\n", sep = "")

imm <- rowSums(P[, intersect(immune, colnames(P)), drop = FALSE])
cat("total immune fraction: ")
print(summary(imm))

## ---- write ----------------------------------------------------------------
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
saveRDS(fit, file.path(OUTDIR, "music_fit.rds"))

out <- data.table(SAMPID = rownames(P))
out <- cbind(out, as.data.table(P))
out[, immune_total := imm]
out <- merge(out, sinfo, by = "SAMPID", sort = FALSE)
fwrite(out, "results/tables/music_proportions.csv")

cat("\nwritten: results/music/music_fit.rds\n")
cat("written: results/tables/music_proportions.csv  (",
    nrow(out), "rows )\n")
step("done")
