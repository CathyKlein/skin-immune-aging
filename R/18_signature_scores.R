# R/18_signature_scores.R
# Derive marker sets from the reference and compute per-sample signature
# scores for the 651 bulk samples.
#
# Rule fixed in docs/analysis_protocol.md, Amendment 5 (2026-10-24):
#   - candidates: the 31,745 analysis genes, minus the sex-linked list
#   - detected in >= 25% of the cells of the group (Seurat default min.pct)
#   - ranked by log2 fold change of mean CPM in the group against the mean
#     of the other groups' means (equal weight per group, so a large group
#     does not dominate the comparison)
#   - top 50 reported; top 100 computed as a robustness check
#   - genes may appear in more than one set; correlations are reported
#
# Two levels, as specified:
#   compartment  immune vs structural   -> total immune signature
#   group        19 analysis groups     -> per cell type, Langerhans included
#
# Run with: Rscript R/18_signature_scores.R

t0 <- Sys.time()
suppressMessages({
  library(SingleCellExperiment); library(Matrix)
  library(data.table); library(singscore)
})
step <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(
  difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

IN  <- "data/processed/music"
OUT <- "results/tables"
DETECT <- 0.25
SEX <- c("XIST","TSIX","RPS4Y1","RPS4Y2","DDX3Y","UTY","USP9Y",
         "KDM5D","EIF1AY","NLGN4Y","ZFY","TXLNGY")

## ---- reference ------------------------------------------------------
sce <- readRDS(file.path(IN, "reference_sce.rds"))
M   <- counts(sce)
cd  <- colData(sce)
gid <- rownames(M)

shared <- fread("data/processed/shared_genes.tsv")
sym    <- setNames(shared$symbol, shared$gene_id)
sex_id <- names(sym)[sym %in% SEX]
step("reference ", nrow(M), " x ", ncol(M),
     "   sex-linked genes present: ", sum(gid %in% sex_id))

# CPM per cell, keeping the matrix sparse
lib <- Matrix::colSums(M)
Mn  <- M %*% Diagonal(x = 1e6 / lib)

# binary copy for detection rates
Mb <- M
Mb@x <- rep(1, length(Mb@x))

summarise <- function(lab) {
  f   <- factor(lab)
  ind <- sparse.model.matrix(~ 0 + f)
  colnames(ind) <- levels(f)
  n   <- Matrix::colSums(ind)
  list(mean = sweep(as.matrix(Mn %*% ind), 2, n, "/"),
       det  = sweep(as.matrix(Mb %*% ind), 2, n, "/"),
       n    = n)
}

markers <- function(s, N) {
  out <- list()
  for (k in colnames(s$mean)) {
    others <- setdiff(colnames(s$mean), k)
    m_in   <- s$mean[, k]
    m_out  <- rowMeans(s$mean[, others, drop = FALSE])
    lfc    <- log2((m_in + 1) / (m_out + 1))
    ok     <- s$det[, k] >= DETECT & !(gid %in% sex_id)
    cand   <- which(ok)
    cand   <- cand[order(lfc[cand], decreasing = TRUE)]
    take   <- head(cand, N)
    out[[k]] <- data.table(set = k, rank = seq_along(take),
                           gene_id = gid[take],
                           symbol = unname(sym[gid[take]]),
                           logFC = round(lfc[take], 3),
                           detect = round(s$det[take, k], 3))
  }
  rbindlist(out)
}

step("summarising by compartment and group ...")
s_cmp <- summarise(as.character(cd$compartment))
s_grp <- summarise(as.character(cd$group))
cat("\ncells per compartment\n"); print(s_cmp$n)

sets <- list()
for (N in c(50, 100)) {
  mc <- markers(s_cmp, N); mc[, set := paste0("TOTAL_", set)]
  mg <- markers(s_grp, N)
  sets[[as.character(N)]] <- rbind(mc, mg)
}
step("marker sets derived")

cat("\ntop 15 genes, total immune signature (N = 50)\n")
print(sets[["50"]][set == "TOTAL_immune"][1:15, .(rank, symbol, logFC, detect)])
cat("\ntop 15 genes, Langerhans cell signature (N = 50)\n")
print(sets[["50"]][set == "Langerhans cell"][1:15, .(rank, symbol, logFC, detect)])

fwrite(sets[["50"]],  file.path(OUT, "marker_sets_50.csv"))
fwrite(sets[["100"]], file.path(OUT, "marker_sets_100.csv"))

## ---- score the bulk --------------------------------------------------
bulk <- readRDS(file.path(IN, "bulk_counts.rds"))
stopifnot(identical(sort(rownames(bulk)), sort(gid)))
step("ranking ", nrow(bulk), " genes in ", ncol(bulk), " samples ...")
rk <- rankGenes(bulk)
step("ranked")

score_all <- function(tab) {
  res <- data.table(SAMPID = colnames(bulk))
  for (k in unique(tab$set)) {
    ids <- tab[set == k, gene_id]
    ids <- ids[ids %in% rownames(rk)]
    sc  <- simpleScore(rk, upSet = ids)
    res[[k]] <- sc$TotalScore
  }
  res
}

S50  <- score_all(sets[["50"]])
S100 <- score_all(sets[["100"]])
step("scored")

qc <- readRDS(file.path(IN, "bulk_sample_info.rds"))
S50  <- merge(S50,  qc, by = "SAMPID", sort = FALSE)
S100 <- merge(S100, qc, by = "SAMPID", sort = FALSE)
fwrite(S50,  file.path(OUT, "signature_scores_50.csv"))
fwrite(S100, file.path(OUT, "signature_scores_100.csv"))

## ---- diagnostics ------------------------------------------------------
num <- setdiff(names(S50), c("SAMPID", "QC_FAIL", "QC_REASON"))
cat("\nscore summary (N = 50)\n")
print(round(t(sapply(num, function(k) summary(S50[[k]]))), 4))

cat("\nany NA: ", anyNA(S50[, ..num]), "\n")

cmp <- cor(as.matrix(S50[, ..num]), method = "spearman")
cat("\nLangerhans vs cDC          : ",
    round(cmp["Langerhans cell", "cDC"], 3), "\n")
cat("Langerhans vs total immune : ",
    round(cmp["Langerhans cell", "TOTAL_immune"], 3), "\n")
cat("total immune vs epidermis  : ",
    round(cmp["TOTAL_immune", "Interfollicular Epidermis"], 3), "\n")

cat("\ncorrelation, 50-gene vs 100-gene score, per signature\n")
for (k in num)
  cat(sprintf("  %-28s %6.3f\n", k,
              cor(S50[[k]], S100[[k]], method = "spearman")))

step("done")
