# R/66_papret_specificity.R - Amendment 13: fibroblast specificity of papillary/reticular genes.
suppressMessages({library(SingleCellExperiment); library(Matrix); library(data.table)})
PAP <- c("DCN","COL18A1","APCDD1","HSPB3","NPTX2","ROBO2","COL23A1","AXIN2","PTGDS","PDPN","NTF3",
         "COL7A1","CSPG4","TGFB2","PLXNC1","COLEC12","LOXL3","COL10A1","S100A8","IL15","INHBB","CTSC")
RET <- c("MFAP5","TGM2","MGP","SFRP4","FGF7","ADAMTSL1","ACAN","BMP6","COL14A1","A2M","ANGPTL1","COMP",
         "COL11A1","IGF1","PCOLCE2","EFEMP1","GPC4","CRLF1","PCSK5","TAGLN","MAP1B","PPP1R14A","CDH2")
GREEN_PAP <- c("APCDD1","AXIN2","COLEC12","PTGDS","COL18A1")
GREEN_RET <- c("MFAP5","MGP","FGF7","COL14A1","ANGPTL1","COMP","COL11A1","IGF1","EFEMP1","MAP1B")
sce <- readRDS("data/processed/music_t2/reference_sce.rds")
sh  <- fread("data/processed/shared_genes.tsv")
cand <- sh[symbol %in% c(PAP, RET), .(gene_id, symbol)]
cat("candidates found:", nrow(cand), "of", length(c(PAP, RET)), "\n")
X <- counts(sce); lib <- Matrix::colSums(X); grp <- as.character(colData(sce)$group)
C <- X[cand$gene_id, ] %*% Diagonal(x = 1e6 / lib)
mean_by <- sapply(split(seq_along(grp), grp), function(i) Matrix::rowMeans(C[, i, drop = FALSE]))
fib <- grp == "Fibroblast"
cand[, fib_share := mean_by[gene_id, "Fibroblast"] / rowSums(mean_by[gene_id, ])]
cand[, top_other := apply(mean_by[gene_id, colnames(mean_by) != "Fibroblast"], 1,
                          function(v) names(v)[which.max(v)])]
cand[, fib_detect := Matrix::rowMeans(X[gene_id, fib] > 0)]
cand[, set := ifelse(symbol %in% PAP, "papillary", "reticular")]
cand[, green := symbol %in% c(GREEN_PAP, GREEN_RET)]
pass <- function(th) cand$fib_share >= th & cand$fib_detect >= 0.10
th <- 0.50
if (min(table(factor(cand$set[pass(th)], levels = c("papillary", "reticular")))) < 4) th <- 1/3
cand[, keep := pass(th)]
options(width = 200)
print(cand[order(set, -fib_share), .(set, symbol, green, fib_share = round(fib_share, 2),
                                     fib_detect = round(fib_detect, 2), top_other, keep)])
cat("\nthreshold used:", round(th, 2), "  kept:", paste(names(table(cand[keep == TRUE, set])),
    table(cand[keep == TRUE, set]), collapse = ", "), "\n")
fwrite(cand, "results/tables/66_papret_gene_specificity.csv")
