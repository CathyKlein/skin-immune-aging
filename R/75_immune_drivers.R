# R/75_immune_drivers.R - Amendment 14 (exploratory): genes driving the immune estimates.
suppressMessages({library(data.table); library(Matrix); library(SingleCellExperiment)})
source("R/heldout_genes.R")
IMM <- c("T/NK lymphocyte", "Myeloid", "Langerhans cell", "Mast cell", "B lineage")
sh  <- fread("data/processed/shared_genes.tsv")
mk  <- fread("data/processed/bisque/markers.tsv")
genes <- setdiff(unique(mk$gene_id), sh[symbol %in% unlist(HELDOUT), gene_id])
sym <- setNames(sh$symbol, sh$gene_id)
cat("genes used by both methods:", length(genes), "\n")

## ---- atlas profile of the 683 genes (T2 reference, 14 groups) ----------------
sce <- readRDS("data/processed/music_t2/reference_sce.rds")
X <- counts(sce); lib <- Matrix::colSums(X); grp <- as.character(colData(sce)$group)
C <- X[genes, ] %*% Diagonal(x = 1e6 / lib)
atlas <- sapply(split(seq_along(grp), grp), function(i) Matrix::rowMeans(C[, i, drop = FALSE]))
rownames(atlas) <- genes
ann <- data.table(gene_id = genes, symbol = sym[genes],
                  atlas_top = colnames(atlas)[apply(atlas, 1, which.max)],
                  atlas_immune_share = rowSums(atlas[, IMM]) / rowSums(atlas))
fwrite(cbind(ann, as.data.table(atlas)), "results/tables/75_atlas_profile.csv")
rm(sce, X, C); invisible(gc())

## ---- bulk CPM, both tissues ------------------------------------------------
cpm <- function(B) sweep(B, 2, colSums(B), "/") * 1e6
bulkP <- readRDS("data/processed/music/bulk_counts.rds")
g <- fread(cmd = "zcat data/raw/gene_reads_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz", skip = 2, showProgress = FALSE)
idx <- match(sh$gtex_name, g$Name); smp <- setdiff(names(g), c("Name", "Description"))
bulkE <- as.matrix(g[idx, ..smp]); rownames(bulkE) <- sh$gene_id; storage.mode(bulkE) <- "double"; rm(g)
E <- list(protected = cpm(bulkP)[genes, ], exposed = cpm(bulkE)[genes, ]); rm(bulkP, bulkE); invisible(gc())

## ---- correlation of each gene with each immune estimate ---------------------
FILES <- list(Bisque = c(protected = "results/tables/57_bisque_heldout_props.csv", exposed = "results/tables/60_bisque_lowerleg_props.csv"),
              BayesPrism = c(protected = "results/tables/58_bayesprism_props.csv", exposed = "results/tables/58b_bayesprism_lowerleg_props.csv"))
res <- rbindlist(lapply(names(FILES), function(m) rbindlist(lapply(names(FILES[[m]]), function(t) {
  P <- fread(FILES[[m]][[t]]); P <- P[SAMPID %in% colnames(E[[t]])]
  Y <- cbind(`Total immune` = rowSums(P[, ..IMM]), as.matrix(P[, ..IMM]))
  R <- cor(t(E[[t]][, P$SAMPID]), Y, method = "spearman")
  data.table(method = m, tissue = t, n = nrow(P), gene_id = rownames(R), R)
}))))
res <- melt(res, id.vars = c("method", "tissue", "n", "gene_id"), variable.name = "outcome", value.name = "rho")
res <- merge(res, ann, by = "gene_id")
fwrite(res, "results/tables/75_immune_driver_correlations.csv")

top <- res[order(-rho), head(.SD, 10), by = .(method, tissue, outcome)]
options(width = 200)
cat("\n--- top 10 genes driving TOTAL IMMUNE, protected (651) ---\n")
for (m in names(FILES)) {
  cat("\n", m, "\n", sep = "")
  print(top[method == m & tissue == "protected" & outcome == "Total immune",
            .(symbol, rho = round(rho, 2), atlas_top, immune_share = round(atlas_immune_share, 2))])
}
tp <- top[tissue == "protected" & outcome == "Total immune"]
cat("\ngenes in both top-10 lists:", paste(intersect(tp[method == "Bisque", symbol], tp[method == "BayesPrism", symbol]), collapse = ", "), "\n")
cat("top-10 genes whose atlas maximum is an immune group: Bisque",
    tp[method == "Bisque", sum(atlas_top %in% IMM)], "/ 10 | BayesPrism", tp[method == "BayesPrism", sum(atlas_top %in% IMM)], "/ 10\n")
for (m in names(FILES)) cat(m, "top-10 shared between protected and exposed:",
  length(intersect(top[method == m & tissue == "protected" & outcome == "Total immune", symbol],
                   top[method == m & tissue == "exposed" & outcome == "Total immune", symbol])), "/ 10\n")

## ---- BayesPrism: expression it allocates to immune cells (protected) --------
al <- tryCatch({
  suppressMessages(library(BayesPrism))
  bp <- readRDS("results/exploratory/58_bayesprism_fit.rds")
  types <- colnames(get.fraction(bp, which.theta = "final", state.or.type = "type"))
  tot <- sapply(types, function(ct) colSums(get.exp(bp, state.or.type = "type", cell.name = ct)))
  a <- data.table(gene_id = rownames(tot), immune_mass = rowSums(tot[, IMM, drop = FALSE]),
                  immune_frac = rowSums(tot[, IMM, drop = FALSE]) / rowSums(tot), tot[, IMM, drop = FALSE])
  merge(a, ann, by = "gene_id")
}, error = function(e) { cat("\nallocation step failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(al)) {
  fwrite(al, "results/tables/75_bayesprism_allocation.csv")
  cat("\n--- BayesPrism: top 10 genes by expression allocated to immune cells ---\n")
  print(al[order(-immune_mass)][1:10, .(symbol, immune_frac = round(immune_frac, 2), atlas_top)])
  cat("overlap with BayesPrism correlation top 10:",
      paste(intersect(al[order(-immune_mass)][1:10, symbol], tp[method == "BayesPrism", symbol]), collapse = ", "), "\n")
}
cat("\nwritten: results/tables/75_*.csv\n")
