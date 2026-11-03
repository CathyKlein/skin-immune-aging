# R/54_bisque.R  -  Amendment 10
# Step 1: reference from half A of donors (seed 42); one pseudobulk per
#         half-B donor; truth = that donor's composition.
#         Pass: r >= 0.70 for groups with true mean >= 1%, RMSE <= 0.05.
# Step 2 (only if Step 1 passes): GTEx suprapubic, criteria (a) and (d).
# Run with: Rscript R/54_bisque.R   (in tmux)

t0 <- Sys.time()
suppressMessages({library(BisqueRNA); library(Biobase); library(Matrix); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
IN <- "data/processed/bisque"; OUT <- "results/bisque"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cat("BisqueRNA version:", as.character(packageVersion("BisqueRNA")), "\n")

X     <- as(readMM(gzfile(file.path(IN, "sc_marker_counts.mtx.gz"))), "CsparseMatrix")
genes <- fread(file.path(IN, "sc_genes.tsv"))$gene_id
cells <- fread(file.path(IN, "sc_cells.csv"))
mk    <- fread(file.path(IN, "markers.tsv")); markers <- unique(mk$gene_id)
stopifnot(nrow(X) == length(genes), ncol(X) == nrow(cells), all(markers %in% genes))
rownames(X) <- genes; colnames(X) <- cells$cell
groups <- sort(unique(cells$group)); stopifnot(length(groups) == 14)
step("reference ", nrow(X), " marker genes x ", ncol(X), " cells, ", uniqueN(cells$donor), " donors")

make_sc <- function(idx) ExpressionSet(
  assayData = as.matrix(X[, idx, drop = FALSE]),
  phenoData = AnnotatedDataFrame(data.frame(cellType = cells$group[idx], SubjectName = cells$donor[idx],
                                            row.names = cells$cell[idx])))

## ================= Step 1: pseudobulk per held-out donor =================
set.seed(42)
donors <- sort(unique(cells$donor)); A <- sample(donors, floor(length(donors) / 2)); B <- setdiff(donors, A)
inA <- cells$donor %in% A
chk <- cells[inA, .(cells = .N, donors = uniqueN(donor)), by = group]
cat("\nhalf A (reference): cells / donors per group\n"); print(chk[order(cells)])
stopifnot(nrow(chk) == 14, all(chk$donors >= 5), all(chk$cells >= 30))

idxB <- which(!inA)
fB <- factor(cells$donor[idxB], levels = B)
PB <- as.matrix(X[, idxB] %*% sparse.model.matrix(~ 0 + fB)); colnames(PB) <- B
P_true <- as.matrix(prop.table(table(fB, factor(cells$group[idxB], levels = groups)), 1))
step("pseudobulk: ", ncol(PB), " half-B donors")

scA <- make_sc(which(inA))
fit1 <- ReferenceBasedDecomposition(ExpressionSet(assayData = PB), scA, markers = markers,
                                    use.overlap = FALSE, old.cpm = TRUE, verbose = TRUE)
rm(scA); invisible(gc())
E <- t(fit1$bulk.props)[B, groups]
res <- data.table(group = groups, true_mean = colMeans(P_true[B, groups]), est_mean = colMeans(E),
                  pearson_r = sapply(groups, function(g) suppressWarnings(cor(P_true[B, g], E[, g]))),
                  rmse = sapply(groups, function(g) sqrt(mean((P_true[B, g] - E[, g])^2))),
                  zeros = colSums(E == 0))
res[, judged := true_mean >= 0.01]
res[, pass := !judged | (!is.na(pearson_r) & pearson_r >= 0.70)]
cat("\n--- Step 1 per group (Bisque vs true, half-B donors) ---\n"); print(res[order(-true_mean)], digits = 3)
rmse_all <- sqrt(mean((P_true[B, groups] - E)^2))
cat(sprintf("\noverall RMSE: %.4f  (criterion <= 0.05)\n", rmse_all))
v1 <- all(res$pass) && rmse_all <= 0.05
cat("STEP 1 VERDICT:", if (v1) "PASS - proceed to GTEx (Step 2)" else "FAIL - GTEx not run (Amendment 10)", "\n")
fwrite(res, "results/tables/54_bisque_pseudobulk.csv")
saveRDS(list(fit = fit1, P_true = P_true, donors_A = A), file.path(OUT, "bisque_pseudobulk_fit.rds"))
if (!v1) quit(save = "no")

## ======================= Step 2: GTEx suprapubic =========================
bulk  <- readRDS("data/processed/music/bulk_counts.rds")
sinfo <- readRDS("data/processed/music/bulk_sample_info.rds")
shared <- fread("data/processed/shared_genes.tsv")
step("running Bisque on GTEx (", ncol(bulk), " samples) ...")
sc_all <- make_sc(seq_len(ncol(X)))
fit2 <- ReferenceBasedDecomposition(ExpressionSet(assayData = bulk), sc_all, markers = markers,
                                    use.overlap = FALSE, old.cpm = TRUE, verbose = TRUE)
saveRDS(fit2, file.path(OUT, "bisque_gtex_suprapubic_fit.rds"))
P <- t(fit2$bulk.props)[, groups]
cat("genes used:", length(fit2$genes.used), "\n")

cat("\n--- mean estimate vs reference anchor (descriptive) ---\n")
desc <- data.table(group = groups, gtex_mean = colMeans(P), anchor = rowMeans(fit2$sc.props)[groups],
                   zeros = colSums(P == 0))
print(desc[order(-gtex_mean)], digits = 3)
cat("\nresidual norm (rnorm):\n"); print(summary(fit2$rnorm))

cpm <- sweep(bulk, 2, colSums(bulk), "/") * 1e6
sym2id <- setNames(shared$gene_id, shared$symbol)
mscore <- function(g) { id <- sym2id[g]; id <- id[!is.na(id)]; colSums(cpm[id, , drop = FALSE]) }
rho <- function(grp, g) suppressWarnings(cor(P[, grp], mscore(g)[rownames(P)], method = "spearman"))

a_mast <- mean(P[, "Mast cell"] > 0); a_mye <- mean(P[, "Myeloid"] > 0)
d_mast <- rho("Mast cell", c("TPSAB1", "CPA3")); d_mye <- rho("Myeloid", c("CD68", "CD163"))
crit <- data.table(
  criterion = c("(a) Mast > 0, share of samples", "(a) Myeloid > 0, share of samples",
                "(d) Spearman Mast vs TPSAB1+CPA3", "(d) Spearman Myeloid vs CD68+CD163"),
  value = c(a_mast, a_mye, d_mast, d_mye), threshold = c(">= 0.90", ">= 0.90", ">= 0.50", ">= 0.50"),
  pass = c(a_mast >= .90, a_mye >= .90, !is.na(d_mast) & d_mast >= .50, !is.na(d_mye) & d_mye >= .50))
cat("\n--- Amendment 10 criteria ---\n"); print(crit, digits = 3)
cat("\n--- descriptive only, not criteria ---\n")
cat(sprintf("Spearman Langerhans vs CD207+CD1A   : %+.3f\n", rho("Langerhans cell", c("CD207", "CD1A"))))
cat(sprintf("Spearman T/NK vs CD3E+CD2+NKG7      : %+.3f\n", rho("T/NK lymphocyte", c("CD3E", "CD2", "NKG7"))))
cat(sprintf("Spearman B lineage vs MS4A1+CD79A   : %+.3f\n", rho("B lineage", c("MS4A1", "CD79A"))))
cat("\nSTEP 2 VERDICT:", if (all(crit$pass)) "PASS - estimates usable as between-sample differences (Amendment 10)"
                        else "FAIL - see criteria above", "\n")

out <- data.table(SAMPID = rownames(P), as.data.table(P), rnorm = fit2$rnorm[rownames(P)])
out <- merge(out, sinfo, by = "SAMPID", sort = FALSE)
fwrite(out, "results/tables/bisque_suprapubic_estimates.csv")
fwrite(crit, "results/tables/54_bisque_criteria.csv")
step("done")
