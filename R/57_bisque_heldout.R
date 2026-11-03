# R/57_bisque_heldout.R - Amendment 12: Bisque with check genes held out.
# Run with: Rscript R/57_bisque_heldout.R   (in tmux)
t0 <- Sys.time()
suppressMessages({library(BisqueRNA); library(Biobase); library(Matrix); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
source("R/heldout_genes.R")
IN <- "data/processed/bisque"
X     <- as(readMM(gzfile(file.path(IN, "sc_marker_counts.mtx.gz"))), "CsparseMatrix")
genes <- fread(file.path(IN, "sc_genes.tsv"))
cells <- fread(file.path(IN, "sc_cells.csv"))
rownames(X) <- genes$gene_id; colnames(X) <- cells$cell
markers <- unique(fread(file.path(IN, "markers.tsv"))$gene_id)
ho <- genes[symbol %in% unlist(HELDOUT), gene_id]
cat("held-out genes among Bisque markers:", length(ho), "\n")
markers <- setdiff(markers, ho)
X <- X[markers, ]
keep <- Matrix::colSums(X) > 0
cat("markers after hold-out:", length(markers), "  cells with zero marker counts removed:", sum(!keep), "\n")
X <- X[, keep]; cells <- cells[keep]
bulk <- readRDS("data/processed/music/bulk_counts.rds")
sc <- ExpressionSet(assayData = as.matrix(X),
                    phenoData = AnnotatedDataFrame(data.frame(cellType = cells$group, SubjectName = cells$donor,
                                                              row.names = cells$cell)))
rm(X); invisible(gc())
step("running Bisque ...")
fit <- ReferenceBasedDecomposition(ExpressionSet(assayData = bulk), sc, markers = markers,
                                   use.overlap = FALSE, old.cpm = TRUE, verbose = TRUE)
dir.create("results/exploratory", showWarnings = FALSE)
saveRDS(fit, "results/exploratory/57_bisque_heldout_fit.rds")
P <- t(fit$bulk.props)
fwrite(data.table(SAMPID = rownames(P), as.data.table(P)), "results/tables/57_bisque_heldout_props.csv")
print(round(sort(colMeans(P), decreasing = TRUE), 4))
step("done")
