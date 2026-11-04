# R/60_lower_leg.R - Amendment 12: same two methods on GTEx sun-exposed lower
# leg, same references, held-out genes and model; then side by side with
# suprapubic (R/59 output).
# Needs data/raw/gene_reads_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz
# Run with: Rscript R/60_lower_leg.R   (in tmux; ~15 min)
t0 <- Sys.time()
suppressMessages({library(data.table); library(Matrix); library(MuSiC); library(SingleCellExperiment)
                  library(BisqueRNA); library(Biobase)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
source("R/heldout_genes.R")
shared <- fread("data/processed/shared_genes.tsv")
ho_id  <- shared[symbol %in% unlist(HELDOUT), gene_id]

## ---- bulk, same genes and order as suprapubic (R/13) --------------------
GCT <- "data/raw/gene_reads_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz"
g <- fread(cmd = paste("zcat", GCT), skip = 2, showProgress = FALSE)
idx <- match(shared$gtex_name, g$Name); stopifnot(!anyNA(idx))
samp <- setdiff(names(g), c("Name", "Description"))
bulk <- as.matrix(g[idx, ..samp]); rownames(bulk) <- shared$gene_id; storage.mode(bulk) <- "double"
rm(g); invisible(gc())
step("lower-leg bulk: ", nrow(bulk), " genes x ", ncol(bulk), " samples")

## ---- metadata, as R/01 --------------------------------------------------
subj <- fread("data/raw/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt")
sa   <- fread("data/raw/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt")
meta <- sa[SMTSD == "Skin - Sun Exposed (Lower leg)" & SMAFRZE == "RNASEQ"]
meta[, SUBJID := sub("^([^-]+-[^-]+).*$", "\\1", SAMPID)]
meta <- merge(meta, subj, by = "SUBJID")
meta[, AGE_MID := { p <- tstrsplit(as.character(AGE), "-", fixed = TRUE); (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2 }]
meta[, SEXF := factor(SEX, levels = c(2, 1), labels = c("female", "male"))]
meta[, HARDY := factor(DTHHRDY)]
meta <- meta[SAMPID %in% colnames(bulk)]
cat("samples with metadata:", nrow(meta), "of", ncol(bulk), "\n"); print(table(meta$SEXF))
fwrite(meta, "data/processed/lower_leg_metadata.csv")
bulk <- bulk[, meta$SAMPID]

## ---- MuSiC (T2, held out) -------------------------------------------------
sce <- readRDS("data/processed/music_t2/reference_sce.rds")
mk  <- setdiff(readRDS("data/processed/music_t2/markers.rds"), ho_id)
groups <- levels(droplevels(colData(sce)$group))
step("MuSiC ...")
fm <- music_prop(bulk.mtx = bulk, sc.sce = sce, clusters = "group", samples = "donor",
                 select.ct = groups, markers = mk, verbose = FALSE)
Pm <- fm$Est.prop.weighted[, groups]; rm(sce); invisible(gc())
fwrite(data.table(SAMPID = rownames(Pm), as.data.table(Pm)), "results/tables/60_music_lowerleg_props.csv")

## ---- Bisque (full-thickness, held out) ----------------------------------
IN <- "data/processed/bisque"
X <- as(readMM(gzfile(file.path(IN, "sc_marker_counts.mtx.gz"))), "CsparseMatrix")
genes <- fread(file.path(IN, "sc_genes.tsv")); cells <- fread(file.path(IN, "sc_cells.csv"))
rownames(X) <- genes$gene_id; colnames(X) <- cells$cell
bm <- setdiff(unique(fread(file.path(IN, "markers.tsv"))$gene_id), ho_id)
X <- X[bm, ]; keep <- Matrix::colSums(X) > 0; X <- X[, keep]; cells <- cells[keep]
sc <- ExpressionSet(assayData = as.matrix(X),
                    phenoData = AnnotatedDataFrame(data.frame(cellType = cells$group, SubjectName = cells$donor, row.names = cells$cell)))
rm(X); invisible(gc())
step("Bisque ...")
fb <- ReferenceBasedDecomposition(ExpressionSet(assayData = bulk), sc, markers = bm,
                                  use.overlap = FALSE, old.cpm = TRUE, verbose = FALSE)
Pb <- t(fb$bulk.props)[, groups]
fwrite(data.table(SAMPID = rownames(Pb), as.data.table(Pb)), "results/tables/60_bisque_lowerleg_props.csv")

## ---- checks and age slopes (same model as R/59) ---------------------------
cpm <- sweep(bulk, 2, colSums(bulk), "/") * 1e6
sym2id <- setNames(shared$gene_id, shared$symbol)
check <- sapply(HELDOUT, function(gs) colSums(cpm[sym2id[gs], , drop = FALSE]))
slope <- function(y, ids) {
  if (!is.finite(sd(y)) || sd(y) == 0) return(c(slope = NA, lo = NA, hi = NA, p = NA))
  d <- meta[match(ids, SAMPID)]; d$Y <- as.numeric(scale(y))
  d <- d[complete.cases(d[, .(Y, AGE_MID, SEXF, HARDY, SMTSISCH, SMRIN)])]
  contrasts(d$SEXF) <- contr.sum(2)
  m <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = d)
  ci <- confint(m)["AGE_MID", ] * 10
  c(slope = unname(coef(m)["AGE_MID"]) * 10, lo = ci[[1]], hi = ci[[2]], p = summary(m)$coefficients["AGE_MID", 4])
}
res <- rbindlist(lapply(list(MuSiC = Pm, Bisque = Pb), function(P) {
  ids <- rownames(P)
  rbindlist(lapply(names(HELDOUT), function(gr) {
    y <- P[, gr]; s <- slope(y, ids)
    data.table(group = gr, mean = mean(y), zeros = sum(y == 0),
               rho = suppressWarnings(cor(y, check[ids, gr], method = "spearman")),
               slope10 = s[["slope"]], lo = s[["lo"]], hi = s[["hi"]], p = s[["p"]])
  }))
}), idcol = "method")
res[, tissue := "lower leg (exposed)"]
fwrite(res, "results/tables/60_lowerleg_comparison.csv")

sup <- fread("results/tables/59_method_comparison.csv")[, tissue := "suprapubic (protected)"]
both <- rbind(sup[, .(tissue, method, group, rho, slope10, lo, hi, p)],
              res[, .(tissue, method, group, rho, slope10, lo, hi, p)])
both[, change := fifelse(is.na(lo), "-", fifelse(hi < 0, "down", fifelse(lo > 0, "up", "stable")))]
w <- dcast(both, group + method ~ tissue, value.var = c("rho", "slope10", "change"))
cat("\n--- protected vs exposed, per method (slope = SD per 10 years) ---\n")
print(w[order(group, method)], digits = 2)
fwrite(both, "results/tables/60_protected_vs_exposed.csv")
step("done")
