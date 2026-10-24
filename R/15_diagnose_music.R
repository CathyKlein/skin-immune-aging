# R/15_diagnose_music.R
# Diagnostic run after the 19-group deconvolution produced implausible
# estimates (Neural 0.44, eight groups at exactly zero, median R2 0.20).
# Nothing here is part of the pre-specified analysis; it is troubleshooting.
#
#   1. music_basis on the full reference: cell-size factors and profiles.
#   2. music_prop at 8 coarse groups, immune collapsed to one.
#
# If the coarse run is sensible, the 19-group failure is collinearity.
# If Neural is still enormous at 8 groups, the problem is in the reference.
#
# Run with: Rscript R/15_diagnose_music.R

t0 <- Sys.time()
suppressMessages({
  library(MuSiC); library(SingleCellExperiment); library(data.table)
})
IN <- "data/processed/music"; OUTDIR <- "results/music"
set.seed(42)
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(
  difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

bulk <- readRDS(file.path(IN, "bulk_counts.rds"))
sce  <- readRDS(file.path(IN, "reference_sce.rds"))
groups <- levels(droplevels(colData(sce)$group))

## ---- 1. the reference basis ----------------------------------------------
step("computing music_basis ...")
b <- music_basis(sce, clusters = "group", samples = "donor",
                 select.ct = groups, verbose = FALSE)
saveRDS(b, file.path(OUTDIR, "music_basis.rds"))
step("basis saved; components: ", paste(names(b), collapse = ", "))

for (nm in c("S", "M.S")) {
  if (!is.null(b[[nm]])) {
    cat("\n", nm, " (cell size factor per cell type)\n", sep = "")
    v <- b[[nm]]
    if (is.matrix(v)) v <- colMeans(v, na.rm = TRUE)
    print(round(sort(v, decreasing = TRUE), 1))
  }
}
if (!is.null(b$Disgn.mtx)) {
  cat("\nlibrary size of each cell-type profile (column sums of design matrix)\n")
  print(round(sort(colSums(b$Disgn.mtx), decreasing = TRUE)))
}

## ---- 2. coarse grouping ---------------------------------------------------
cd <- colData(sce)
g  <- as.character(cd$group)
broad <- ifelse(as.character(cd$compartment) == "immune", "Immune",
         ifelse(g %in% c("Vascular EC", "Lymphatic EC"), "Endothelial",
         ifelse(g %in% c("Pilosebaceous Unit", "Eccrine sweat Gland"), "Appendage",
                g)))
colData(sce)$broad <- factor(broad)
cat("\ncells per coarse group\n"); print(table(colData(sce)$broad))

bg <- levels(colData(sce)$broad)
step("running music_prop at ", length(bg), " coarse groups ...")
fitc <- music_prop(bulk.mtx = bulk, sc.sce = sce, clusters = "broad",
                   samples = "donor", select.ct = bg, verbose = FALSE)
saveRDS(fitc, file.path(OUTDIR, "music_fit_coarse.rds"))
step("coarse fit saved")

Pc <- fitc$Est.prop.weighted
cat("\ncoarse: mean estimated fraction\n")
print(round(sort(colMeans(Pc), decreasing = TRUE), 4))
cat("\ncoarse: samples with an exactly zero estimate\n")
print(colSums(Pc == 0))
cat("\ncoarse: per-sample R-squared\n")
print(summary(fitc$r.squared.full))

cat("\ncoarse, unweighted (Est.prop.allgene) for comparison\n")
print(round(sort(colMeans(fitc$Est.prop.allgene), decreasing = TRUE), 4))
step("done")
