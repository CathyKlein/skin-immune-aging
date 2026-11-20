# R/80_bayesprism_perdonor_pseudobulk.R - Amendment 16: BayesPrism on the per-donor pseudobulk of R/54.
# Donor split identical to R/54 (Bisque, seed 42 on the 78 full-thickness donors).
# Pseudobulk: all cells of each half-B donor summed (natural composition); truth = that donor's composition.
# Reference: the GTEx BayesPrism reference (capped T2, R/58) with every cell from a half-B donor removed.
# Genes: Bisque markers minus held-out genes, as in R/58.
# Run with: Rscript R/80_bayesprism_perdonor_pseudobulk.R   (in tmux)
t0 <- Sys.time()
suppressMessages({library(BayesPrism); library(SingleCellExperiment); library(Matrix); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
source("R/heldout_genes.R")
IN <- "data/processed/bisque"

## ---- per-donor pseudobulk, exactly as R/54 -------------------------------
X     <- as(readMM(gzfile(file.path(IN, "sc_marker_counts.mtx.gz"))), "CsparseMatrix")
genes <- fread(file.path(IN, "sc_genes.tsv"))$gene_id
cells <- fread(file.path(IN, "sc_cells.csv"))
rownames(X) <- genes; colnames(X) <- cells$cell
groups <- sort(unique(cells$group)); stopifnot(length(groups) == 14)
set.seed(42)
donors <- sort(unique(cells$donor)); A <- sample(donors, floor(length(donors) / 2)); B <- setdiff(donors, A)
cat("full-thickness donors:", length(donors), " half A:", length(A), " half B:", length(B), "\n")
idxB <- which(cells$donor %in% B)
fB <- factor(cells$donor[idxB], levels = B)
PB <- as.matrix(X[, idxB] %*% sparse.model.matrix(~ 0 + fB)); colnames(PB) <- B
P_true <- as.matrix(prop.table(table(fB, factor(cells$group[idxB], levels = groups)), 1))
rm(X); invisible(gc())

## ---- reference: R/58 reference without half-B donors ----------------------
sce    <- readRDS("data/processed/music_t2/reference_sce.rds")
shared <- fread("data/processed/shared_genes.tsv")
use    <- intersect(setdiff(unique(fread(file.path(IN, "markers.tsv"))$gene_id),
                            shared[symbol %in% unlist(HELDOUT), gene_id]),
                    intersect(rownames(sce), rownames(PB)))
d_sce <- as.character(colData(sce)$donor)
cat("half-B donors present in the T2 reference:", sum(B %in% d_sce), "of", length(B), "\n")
if (sum(B %in% d_sce) == 0) stop("no donor IDs shared between the T2 and Bisque references: check the donor column")
keepRef <- !(d_sce %in% B)
cat("reference cells: ", ncol(sce), " -> ", sum(keepRef), " after removing half-B donors\n", sep = "")
print(table(group = colData(sce)$group[keepRef]))
ref <- t(as.matrix(counts(sce)[use, keepRef])); lab <- as.character(colData(sce)$group)[keepRef]
z <- rowSums(ref) > 0; ref <- ref[z, ]; lab <- lab[z]
step("genes used: ", length(use), " | reference ", nrow(ref), " cells | pseudobulk ", ncol(PB), " donors")

## ---- BayesPrism, settings as R/58 ------------------------------------------
prism <- new.prism(reference = ref, mixture = t(PB[use, ]), input.type = "count.matrix",
                   cell.type.labels = lab, cell.state.labels = lab, key = NULL,
                   outlier.cut = 0.01, outlier.fraction = 0.1)
step("running BayesPrism ...")
res <- run.prism(prism = prism, n.cores = 2)
E <- get.fraction(bp = res, which.theta = "final", state.or.type = "type")[B, groups]

## ---- summary, same measures as R/54, Bisque alongside ----------------------
out <- data.table(group = groups, true_mean = colMeans(P_true[B, groups]), est_mean = colMeans(E),
                  pearson_r = sapply(groups, function(g) suppressWarnings(cor(P_true[B, g], E[, g]))),
                  spearman = sapply(groups, function(g) suppressWarnings(cor(P_true[B, g], E[, g], method = "spearman"))),
                  rmse = sapply(groups, function(g) sqrt(mean((P_true[B, g] - E[, g])^2))))
out[, judged := true_mean >= 0.01]
out[, meets_r := !judged | (!is.na(pearson_r) & pearson_r >= 0.70)]
bq <- fread("results/tables/54_bisque_pseudobulk.csv")[, .(group, bisque_r = pearson_r)]
out <- merge(out, bq, by = "group", all.x = TRUE)
dz <- fread("results/tables/63_bayesprism_pseudobulk.csv")[, .(group, bayesprism_dirichlet_r = pearson_r)]
out <- merge(out, dz, by = "group", all.x = TRUE)
options(width = 200)
cat("\n--- BayesPrism, per-donor pseudobulk (", length(B), " half-B donors) ---\n", sep = "")
print(out[order(-true_mean), lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
cat(sprintf("\noverall RMSE: %.4f  (Amendment 10 label: <= 0.05)\n", sqrt(mean((P_true[B, groups] - E)^2))))
fwrite(out, "results/tables/80_bayesprism_perdonor_pseudobulk.csv")
saveRDS(list(E = E, P_true = P_true, donors_A = A, donors_B = B), "results/exploratory/80_bayesprism_perdonor_pseudobulk.rds")
step("done")
