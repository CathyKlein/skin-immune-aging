# R/17_variants.R
# Troubleshooting, not pre-specified analysis.
#
# Hypothesis: the Neural profile is built from low-count, poorly captured
# cells (cell size factor 2,648, second lowest of 19, against 11,715 for
# epidermis), so its profile approximates ambient RNA and acts as a sink in
# the least-squares fit. The cell-size factor compounds this, because a small
# size factor requires a large proportion to explain the same mRNA.
#
# Variants, all at the 8 coarse groups:
#   V1  uniform cell size
#   V2  Neural removed from the reference
#   V3  both
#
# Run with: Rscript R/17_variants.R

t0 <- Sys.time()
suppressMessages({
  library(MuSiC); library(SingleCellExperiment); library(data.table)
})
IN <- "data/processed/music"; OUT <- "results/music"
set.seed(42)
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(
  difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

bulk <- readRDS(file.path(IN, "bulk_counts.rds"))
sce  <- readRDS(file.path(IN, "reference_sce.rds"))

g  <- as.character(colData(sce)$group)
cp <- as.character(colData(sce)$compartment)
colData(sce)$broad <- factor(ifelse(cp == "immune", "Immune",
  ifelse(g %in% c("Vascular EC", "Lymphatic EC"), "Endothelial",
  ifelse(g %in% c("Pilosebaceous Unit", "Eccrine sweat Gland"), "Appendage", g))))

report <- function(tag, fit) {
  if (is.null(fit)) { cat("\n", tag, ": FAILED\n", sep = ""); return(invisible()) }
  P <- fit$Est.prop.weighted
  cat("\n=== ", tag, " ===\n", sep = "")
  cat("weighted\n");   print(round(sort(colMeans(P), decreasing = TRUE), 4))
  cat("zeros\n");      print(colSums(P == 0))
  cat("R2 "); print(round(summary(fit$r.squared.full), 4))
  cat("unweighted\n")
  print(round(sort(colMeans(fit$Est.prop.allgene), decreasing = TRUE), 4))
}

run <- function(obj, cts, csize, tag) {
  step("running ", tag, " ...")
  out <- tryCatch(
    music_prop(bulk.mtx = bulk, sc.sce = obj, clusters = "broad",
               samples = "donor", select.ct = cts,
               cell_size = csize, verbose = FALSE),
    error = function(e) { cat("ERROR in ", tag, ": ", conditionMessage(e), "\n"); NULL })
  if (!is.null(out)) saveRDS(out, file.path(OUT, paste0("fit_", tag, ".rds")))
  report(tag, out)
  out
}

all_ct <- levels(colData(sce)$broad)
uniform <- data.frame(ct = all_ct, size = 1, stringsAsFactors = FALSE)

run(sce, all_ct, uniform, "V1_uniform_size")

keep <- colData(sce)$broad != "Neural"
sce2 <- sce[, keep]
colData(sce2)$broad <- droplevels(colData(sce2)$broad)
ct2  <- levels(colData(sce2)$broad)
run(sce2, ct2, NULL, "V2_no_neural")
run(sce2, ct2, data.frame(ct = ct2, size = 1, stringsAsFactors = FALSE),
    "V3_both")

step("done")
