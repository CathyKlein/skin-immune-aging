# Read-only audit of the MuSiC inputs. Nothing is fitted.
suppressMessages({
  library(SingleCellExperiment); library(Matrix); library(data.table)
})
bulk <- readRDS("data/processed/music/bulk_counts.rds")
sce  <- readRDS("data/processed/music/reference_sce.rds")
meta <- fread("data/processed/reference/cell_metadata.csv")
X    <- counts(sce)
stopifnot(identical(meta$cell, colnames(sce)))

cat("== 1. bulk.mtx ==\n")
cat("dimensions        :", dim(bulk), "\n")
cat("all integers      :", all(bulk == round(bulk)), "\n")
cat("library sizes (TPM would all be 1e6):\n"); print(summary(colSums(bulk)))

cat("\n== 2. sc.sce counts ==\n")
cat("dimensions        :", dim(X), "\n")
cat("same genes/order  :", identical(rownames(X), rownames(bulk)), "\n")
Y <- X; Y@x <- as.numeric(abs(Y@x - round(Y@x)) > 1e-8)
meta[, nonint := colSums(Y) > 0]
meta[, libsize := colSums(X)]
cat("cells with non-integer counts:", sum(meta$nonint), "of", nrow(meta), "\n")
cat("\nnon-integer cells, core vs projected\n")
print(meta[, .(cells = .N, pct_nonint = round(100 * mean(nonint), 1),
               median_lib = median(libsize)), by = core])
cat("\nby dataset\n")
print(meta[, .(cells = .N, pct_nonint = round(100 * mean(nonint), 1),
               median_lib = round(median(libsize))), by = .(dataset, core)][order(dataset)])

cat("\n== 3. Neural group ==\n")
print(meta[group == "Neural", .(cells = .N, median_lib = round(median(libsize)),
           pct_nonint = round(100 * mean(nonint), 1)), by = .(dataset, core)][order(-cells)])
cat("\nage values in Neural:\n"); print(table(meta[group == "Neural", age_years], useNA = "ifany"))
