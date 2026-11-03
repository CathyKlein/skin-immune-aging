# R/49_gtex_t2.R  -  Amendment 9, Step 2
# GTEx suprapubic (651 samples) deconvolved with the full T2 reference.
# Criteria, all required:
#  (a) Mast cell and Myeloid > 0 in >= 90% of samples
#  (b) no group other than Interfollicular Epidermis and Fibroblast > 30% mean
#  (c) median per-sample R-squared > 0.20
#  (d) Spearman rho >= 0.50: Mast vs TPSAB1+CPA3 CPM; Myeloid vs CD68+CD163 CPM
# Run with: Rscript R/49_gtex_t2.R   (in tmux)

t0 <- Sys.time()
suppressMessages({library(MuSiC); library(SingleCellExperiment); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
OUT <- "results/music_t2"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

bulk    <- readRDS("data/processed/music/bulk_counts.rds")
sinfo   <- readRDS("data/processed/music/bulk_sample_info.rds")
sce     <- readRDS("data/processed/music_t2/reference_sce.rds")
markers <- readRDS("data/processed/music_t2/markers.rds")
shared  <- fread("data/processed/shared_genes.tsv")
groups  <- levels(droplevels(colData(sce)$group))
stopifnot(identical(rownames(bulk), rownames(sce)), length(groups) == 14)
step("bulk ", nrow(bulk), " x ", ncol(bulk), "   reference ", nrow(sce), " x ", ncol(sce))

## ---- deconvolve ---------------------------------------------------------
step("running music_prop (slow) ...")
fit <- music_prop(bulk.mtx = bulk, sc.sce = sce, clusters = "group", samples = "donor",
                  select.ct = groups, markers = markers, verbose = FALSE)
saveRDS(fit, file.path(OUT, "gtex_suprapubic_fit.rds"))
step("fit saved")

P  <- fit$Est.prop.weighted[, groups]
r2 <- fit$r.squared.full

## ---- description ----------------------------------------------------------
cat("\n--- mean estimated fraction and samples at exactly zero ---\n")
desc <- data.table(group = groups, mean = colMeans(P), median = apply(P, 2, median),
                   zeros = colSums(P == 0))
print(desc[order(-mean)], digits = 3)
cat("\nper-sample R-squared:\n"); print(summary(r2))
imm <- c("T/NK lymphocyte", "Myeloid", "Langerhans cell", "Mast cell", "B lineage")
cat("\ntotal immune fraction:\n"); print(summary(rowSums(P[, imm])))

## ---- external marker check ------------------------------------------------
cpm <- sweep(bulk, 2, colSums(bulk), "/") * 1e6
sym2id <- setNames(shared$gene_id, shared$symbol)
mscore <- function(genes) { id <- sym2id[genes]; id <- id[!is.na(id)]; colSums(cpm[id, , drop = FALSE]) }
rho <- function(g, genes) suppressWarnings(cor(P[, g], mscore(genes)[rownames(P)], method = "spearman"))

## ---- criteria -------------------------------------------------------------
a_mast <- mean(P[, "Mast cell"] > 0); a_mye <- mean(P[, "Myeloid"] > 0)
big    <- setdiff(groups, c("Interfollicular Epidermis", "Fibroblast"))
b_max  <- max(colMeans(P[, big])); b_who <- big[which.max(colMeans(P[, big]))]
c_med  <- median(r2)
d_mast <- rho("Mast cell", c("TPSAB1", "CPA3"))
d_mye  <- rho("Myeloid",   c("CD68", "CD163"))

crit <- data.table(
  criterion = c("(a) Mast > 0, share of samples", "(a) Myeloid > 0, share of samples",
                paste0("(b) largest other group mean (", b_who, ")"),
                "(c) median R-squared",
                "(d) Spearman Mast vs TPSAB1+CPA3", "(d) Spearman Myeloid vs CD68+CD163"),
  value = c(a_mast, a_mye, b_max, c_med, d_mast, d_mye),
  threshold = c(">= 0.90", ">= 0.90", "<= 0.30", "> 0.20", ">= 0.50", ">= 0.50"),
  pass = c(a_mast >= .90, a_mye >= .90, b_max <= .30, c_med > .20,
           !is.na(d_mast) & d_mast >= .50, !is.na(d_mye) & d_mye >= .50))
cat("\n--- Amendment 9 criteria ---\n"); print(crit, digits = 3)

cat("\n--- descriptive only, not criteria ---\n")
cat(sprintf("Spearman Langerhans vs CD207+CD1A      : %+.3f\n", rho("Langerhans cell", c("CD207", "CD1A"))))
cat(sprintf("Spearman T/NK vs CD3E+CD2+NKG7         : %+.3f\n", rho("T/NK lymphocyte", c("CD3E", "CD2", "NKG7"))))
cat(sprintf("Spearman B lineage vs MS4A1+CD79A      : %+.3f\n", rho("B lineage", c("MS4A1", "CD79A"))))

verdict <- all(crit$pass)
cat("\nSTEP 2 VERDICT:", if (verdict) "PASS - estimates usable (exploratory, Amendment 9)"
                        else "FAIL - see criteria above", "\n")

out <- data.table(SAMPID = rownames(P), as.data.table(P), immune_total = rowSums(P[, imm]), r2 = r2)
out <- merge(out, sinfo, by = "SAMPID", sort = FALSE)
fwrite(out, "results/tables/music_t2_suprapubic_proportions.csv")
fwrite(crit, "results/tables/49_gtex_t2_criteria.csv")
step("done")
