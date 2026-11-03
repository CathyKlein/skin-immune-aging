# R/55_bisque_gtex.R  -  Amendment 11 (post hoc)
# Bisque on GTEx suprapubic; only T/NK lymphocyte and Myeloid are read.
t0 <- Sys.time()
suppressMessages({library(BisqueRNA); library(Biobase); library(Matrix); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
IN <- "data/processed/bisque"; OUT <- "results/bisque"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cat("BisqueRNA version:", as.character(packageVersion("BisqueRNA")), "\n")

X     <- as(readMM(gzfile(file.path(IN, "sc_marker_counts.mtx.gz"))), "CsparseMatrix")
genes <- fread(file.path(IN, "sc_genes.tsv"))$gene_id
cells <- fread(file.path(IN, "sc_cells.csv"))
markers <- unique(fread(file.path(IN, "markers.tsv"))$gene_id)
rownames(X) <- genes; colnames(X) <- cells$cell
keep <- Matrix::colSums(X) > 0; cat("cells with zero marker counts removed:", sum(!keep), "\n"); X <- X[, keep]; cells <- cells[keep]
groups <- sort(unique(cells$group)); stopifnot(length(groups) == 14)

bulk   <- readRDS("data/processed/music/bulk_counts.rds")
sinfo  <- readRDS("data/processed/music/bulk_sample_info.rds")
shared <- fread("data/processed/shared_genes.tsv")
stopifnot(all(markers %in% rownames(bulk)))

sc <- ExpressionSet(assayData = as.matrix(X),
                    phenoData = AnnotatedDataFrame(data.frame(cellType = cells$group, SubjectName = cells$donor,
                                                              row.names = cells$cell)))
rm(X); invisible(gc())
step("running Bisque on GTEx (", ncol(bulk), " samples, ", length(markers), " markers) ...")
fit <- ReferenceBasedDecomposition(ExpressionSet(assayData = bulk), sc, markers = markers,
                                   use.overlap = FALSE, old.cpm = TRUE, verbose = TRUE)
saveRDS(fit, file.path(OUT, "bisque_gtex_suprapubic_fit.rds"))
P <- t(fit$bulk.props)[, groups]
cat("genes used:", length(fit$genes.used), "\n")

cat("\n--- mean estimate vs reference anchor (descriptive) ---\n")
print(data.table(group = groups, gtex_mean = colMeans(P), anchor = rowMeans(fit$sc.props)[groups],
                 zeros = colSums(P == 0))[order(-gtex_mean)], digits = 3)
cat("\nresidual norm:\n"); print(summary(fit$rnorm))

cpm <- sweep(bulk, 2, colSums(bulk), "/") * 1e6
sym2id <- setNames(shared$gene_id, shared$symbol)
mscore <- function(g) { id <- sym2id[g]; id <- id[!is.na(id)]; colSums(cpm[id, , drop = FALSE]) }
rho <- function(grp, g) suppressWarnings(cor(P[, grp], mscore(g)[rownames(P)], method = "spearman"))

crit <- rbindlist(lapply(list(list("T/NK lymphocyte", c("CD3E", "CD2", "NKG7")),
                              list("Myeloid", c("CD68", "CD163"))), function(x) {
  a <- mean(P[, x[[1]]] > 0); d <- rho(x[[1]], x[[2]])
  data.table(group = x[[1]], a_nonzero = a, a_pass = a >= 0.90,
             d_rho = d, d_pass = !is.na(d) & d >= 0.50,
             carried_forward = a >= 0.90 & !is.na(d) & d >= 0.50)
}))
cat("\n--- Amendment 11 criteria ---\n"); print(crit, digits = 3)
cat("\n--- not interpreted (Amendment 11), shown for the record ---\n")
cat(sprintf("Mast vs TPSAB1+CPA3       : %+.3f\n", rho("Mast cell", c("TPSAB1", "CPA3"))))
cat(sprintf("Langerhans vs CD207+CD1A  : %+.3f\n", rho("Langerhans cell", c("CD207", "CD1A"))))
cat("\nVERDICT: carried forward ->",
    if (any(crit$carried_forward)) paste(crit[carried_forward == TRUE, group], collapse = ", ") else "none", "\n")

out <- data.table(SAMPID = rownames(P), as.data.table(P), rnorm = fit$rnorm[rownames(P)])
out <- merge(out, sinfo, by = "SAMPID", sort = FALSE)
fwrite(out, "results/tables/bisque_suprapubic_estimates.csv")
fwrite(crit, "results/tables/55_bisque_gtex_criteria.csv")
step("done")
