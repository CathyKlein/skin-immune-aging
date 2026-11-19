# R/77_pbmc_reference.R - Amendment 15: PBMC reference (Hao et al. 2021, GSE164378).
# 10x 3' v3, day-0 cells only; groups T/NK lymphocyte, Myeloid, B lineage;
# <= 1,500 cells per group spread across donors (seed 42).
# Also saves the lower-leg bulk as an .rds so R/78 can read both tissues the same way.
# Needs data/raw/hao2021/ (see download step). Run with: Rscript R/77_pbmc_reference.R
suppressMessages({library(data.table); library(Matrix); library(SingleCellExperiment)})
source("R/heldout_genes.R")
RAW <- "data/raw/hao2021"; OUT <- "data/processed/pbmc"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
CAP <- 1500; set.seed(42)
f <- function(p) { x <- list.files(RAW, pattern = p, full.names = TRUE); stopifnot(length(x) == 1); x }

## ---- metadata ---------------------------------------------------------------
meta <- fread(f("meta.data_3P.csv.gz"))
setnames(meta, 1, "barcode")
cat("metadata columns:", paste(names(meta), collapse = ", "), "\n")
cat("cells in 3' metadata:", nrow(meta), "\n")
tcol <- intersect(c("time", "Time", "timepoint"), names(meta))[1]
stopifnot(!is.na(tcol), all(c("donor", "celltype.l1") %in% names(meta)))
cat("time values:\n"); print(table(meta[[tcol]]))
cat("level-1 types:\n"); print(table(meta$celltype.l1))
meta <- meta[as.character(get(tcol)) == "0"]
stopifnot(nrow(meta) > 0)
MAP <- c("CD4 T" = "T/NK lymphocyte", "CD8 T" = "T/NK lymphocyte", "other T" = "T/NK lymphocyte",
         "NK" = "T/NK lymphocyte", "Mono" = "Myeloid", "DC" = "Myeloid", "B" = "B lineage")
unmapped <- setdiff(unique(meta$celltype.l1), c(names(MAP), "other"))
if (length(unmapped)) stop("level-1 labels not in the mapping: ", paste(unmapped, collapse = ", "))
meta <- meta[celltype.l1 %in% names(MAP)]
meta[, group := MAP[celltype.l1]]
cat("\nday-0 cells by group and donor:\n"); print(dcast(meta[, .N, by = .(group, donor)], group ~ donor, value.var = "N"))

## ---- cap: equal share per donor, top up at random ----------------------------
pick <- function(d) {
  if (nrow(d) <= CAP) return(d$barcode)
  q <- floor(CAP / uniqueN(d$donor))
  first <- d[, .(barcode = if (.N <= q) barcode else sample(barcode, q)), by = donor]$barcode
  rest <- setdiff(d$barcode, first)
  c(first, sample(rest, CAP - length(first)))
}
keep <- unlist(lapply(split(meta, meta$group), pick))
meta <- meta[barcode %in% keep]
cat("\ncells kept by group and donor:\n"); print(dcast(meta[, .N, by = .(group, donor)], group ~ donor, value.var = "N"))

## ---- counts: stream the matrix and keep only the selected cells --------------
bc <- fread(f("RNA_3P-barcodes.tsv.gz"), header = FALSE)$V1
ft <- fread(f("RNA_3P-features.tsv.gz"), header = FALSE)
cat("\nbarcodes:", length(bc), " features:", nrow(ft), " first feature row:", paste(unlist(ft[1]), collapse = " | "), "\n")
col <- match(meta$barcode, bc)
if (anyNA(col)) stop(sum(is.na(col)), " metadata barcodes not found in barcodes.tsv (check the barcode format)")
kf <- tempfile(); writeLines(as.character(col), kf)
cmd <- sprintf("zcat %s | grep -v '^%%' | tail -n +2 | awk 'NR==FNR{k[$1];next} ($2 in k)' %s -",
               shQuote(f("RNA_3P-matrix.mtx.gz")), kf)
cat("reading matrix (streaming, several minutes) ...\n")
tr <- fread(cmd = cmd, header = FALSE, col.names = c("i", "j", "x"))
M <- sparseMatrix(i = tr$i, j = match(tr$j, col), x = tr$x, dims = c(nrow(ft), length(col)))
rm(tr); invisible(gc())

## ---- genes: match by symbol to the shared gene set ---------------------------
shared <- fread("data/processed/shared_genes.tsv")
sym_pb <- if (ncol(ft) >= 2) ft$V2 else ft$V1
ok_pb  <- !(sym_pb %in% sym_pb[duplicated(sym_pb)])
ok_sh  <- !(shared$symbol %in% shared$symbol[duplicated(shared$symbol)])
sh <- shared[ok_sh & symbol %in% sym_pb[ok_pb]]
REF <- M[match(sh$symbol, sym_pb), ]
rownames(REF) <- sh$gene_id; colnames(REF) <- meta$barcode
cat("genes matched to the shared set:", nrow(REF), "of", nrow(shared),
    "  (non-integer counts:", any(REF@x != round(REF@x)), ")\n")
z <- Matrix::colSums(REF) == 0
cat("cells with zero counts removed:", sum(z), "\n")
REF <- REF[, !z]; meta <- meta[!z]
meta[, lib := Matrix::colSums(REF)]
cat("median counts per cell by group:\n"); print(meta[, .(cells = .N, median_counts = median(lib)), by = group])

sce <- SingleCellExperiment(assays = list(counts = REF),
                            colData = DataFrame(cell = meta$barcode, group = factor(meta$group),
                                                donor = factor(meta$donor), row.names = meta$barcode))

## ---- gene sets ---------------------------------------------------------------
SEX <- c("XIST","TSIX","RPS4Y1","RPS4Y2","DDX3Y","UTY","USP9Y","KDM5D","EIF1AY","NLGN4Y","ZFY","TXLNGY")
DISSOC <- c("FOS","FOSB","JUN","JUNB","JUND","EGR1","ATF3","IER2","IER3","HSPA1A","HSPA1B","HSPA8",
            "HSPB1","DNAJB1","DUSP1","ZFP36","NR4A1","KLF2","KLF4","KLF6","SOCS3","PPP1R15A")
s <- sh$symbol
base_excl <- grepl("^MT-", s) | grepl("^RP[LS]P?[0-9]", s) | s %in% DISSOC | s %in% unlist(HELDOUT)
music_genes <- sh$gene_id[!base_excl]

cpm <- REF %*% Diagonal(x = 1e6 / Matrix::colSums(REF))
grp <- meta$group; G <- sort(unique(grp))
mean_g <- sapply(G, function(g) Matrix::rowMeans(cpm[, grp == g]))
det_g  <- sapply(G, function(g) Matrix::rowMeans(REF[, grp == g] > 0))
excl <- base_excl | s %in% SEX
mk <- rbindlist(lapply(G, function(g) {
  m_out <- rowMeans(mean_g[, setdiff(G, g), drop = FALSE])
  lfc <- log2((mean_g[, g] + 1) / (m_out + 1))
  cand <- which(det_g[, g] >= 0.25 & !excl)
  cand <- cand[order(-lfc[cand])][1:min(50, length(cand))]
  data.table(group = g, rank = seq_along(cand), gene_id = sh$gene_id[cand], symbol = s[cand],
             logFC = round(lfc[cand], 3), detect = round(det_g[cand, g], 3))
}))
cat("\nmarkers per group:\n"); print(mk[, .N, by = group])
cat("union of marker genes:", uniqueN(mk$gene_id), "\n")
cat("top 10 per group:\n"); print(mk[rank <= 10, .(genes = paste(symbol, collapse = " ")), by = group])
cat("MuSiC genes:", length(music_genes), "\n")
stopifnot(!any(mk$symbol %in% unlist(HELDOUT)))

saveRDS(sce, file.path(OUT, "reference_sce.rds"))
saveRDS(music_genes, file.path(OUT, "music_genes.rds"))
fwrite(mk, file.path(OUT, "markers.tsv"), sep = "\t")
fwrite(meta[, .N, by = .(group, donor)], "results/tables/77_pbmc_reference_cells.csv")

## ---- lower-leg bulk as .rds (same genes and samples as R/58b) ---------------
LL <- "data/processed/music/bulk_counts_lowerleg.rds"
if (!file.exists(LL)) {
  g <- fread(cmd = "zcat data/raw/gene_reads_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz", skip = 2, showProgress = FALSE)
  idx <- match(shared$gtex_name, g$Name); stopifnot(!anyNA(idx))
  smp <- setdiff(names(g), c("Name", "Description"))
  b <- as.matrix(g[idx, ..smp]); rownames(b) <- shared$gene_id; storage.mode(b) <- "double"
  b <- b[, intersect(fread("data/processed/lower_leg_metadata.csv")$SAMPID, colnames(b))]
  saveRDS(b, LL); cat("written:", LL, ncol(b), "samples\n")
}
cat("\nwritten:", OUT, "(reference_sce.rds, music_genes.rds, markers.tsv)\n")
