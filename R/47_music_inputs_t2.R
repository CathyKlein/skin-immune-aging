# R/47_music_inputs_t2.R  -  Amendment 9
# Reference SingleCellExperiment for tier T2 and the markers gene list.
# Bulk is unchanged: data/processed/music/bulk_counts.rds is reused.
# Run with: Rscript R/47_music_inputs_t2.R   (from the repository root)

suppressMessages({
  library(data.table); library(Matrix); library(SingleCellExperiment)
})
REFDIR <- "data/processed/reference_t2"
OUTDIR <- "data/processed/music_t2"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

shared <- fread("data/processed/shared_genes.tsv",
                colClasses = list(character = c("gene_id", "gtex_name", "symbol", "ref_rows")))
bulk   <- readRDS("data/processed/music/bulk_counts.rds")
stopifnot(identical(rownames(bulk), shared$gene_id))

## ---- reference, summing split gene rows exactly as in R/13 -------------
M    <- as(readMM(gzfile(file.path(REFDIR, "matrix.mtx.gz"))), "CsparseMatrix")
meta <- fread(file.path(REFDIR, "cell_metadata.csv"))
stopifnot(nrow(M) == 40300, ncol(M) == nrow(meta))
rr <- strsplit(shared$ref_rows, ",", fixed = TRUE)
j  <- as.integer(unlist(rr)) + 1L
i  <- rep.int(seq_len(nrow(shared)), lengths(rr))
A  <- sparseMatrix(i = i, j = j, x = 1, dims = c(nrow(shared), nrow(M)))
REF <- A %*% M
rownames(REF) <- shared$gene_id; colnames(REF) <- meta$cell
stopifnot(isTRUE(all.equal(sum(M[j, ]), sum(REF))))
stopifnot(identical(rownames(REF), rownames(bulk)))

cd <- DataFrame(cell = meta$cell, group = factor(meta$group), donor = factor(meta$donor),
                compartment = factor(meta$compartment), chemistry = factor(meta$chemistry),
                dataset = factor(meta$dataset), row.names = meta$cell)
sce <- SingleCellExperiment(assays = list(counts = REF), colData = cd)

## ---- markers: shared genes minus MT, ribosomal, dissociation ----------
DISSOC <- c("FOS","FOSB","JUN","JUNB","JUND","EGR1","ATF3","IER2","IER3","HSPA1A",
            "HSPA1B","HSPA8","HSPB1","DNAJB1","DUSP1","ZFP36","NR4A1","KLF2","KLF4",
            "KLF6","SOCS3","PPP1R15A")
sym <- shared$symbol
drop_mt   <- grepl("^MT-", sym)
drop_ribo <- grepl("^RP[LS]P?[0-9]", sym)
drop_diss <- sym %in% DISSOC
markers   <- shared$gene_id[!(drop_mt | drop_ribo | drop_diss)]

cat("--- checks ---\n")
cat("reference                 :", nrow(sce), "x", ncol(sce), "\n")
cat("genes identical to bulk   :", identical(rownames(sce), rownames(bulk)), "\n")
cat("excluded mitochondrial    :", sum(drop_mt), "\n")
cat("excluded ribosomal        :", sum(drop_ribo), "\n")
cat("excluded dissociation     :", sum(drop_diss), "of", length(DISSOC), "listed\n")
cat("markers retained          :", length(markers), "\n")

lib <- colSums(REF)
cat("\nchemistry by group (percent v3) and median counts per cell\n")
tab <- data.table(group = meta$group, chem = meta$chemistry, lib = lib)
print(tab[, .(cells = .N,
              pct_v3 = round(100 * mean(chem == "10X 3' v3")),
              median_lib_v2 = round(median(lib[chem == "10X 3' v2"])),
              median_lib_v3 = round(median(lib[chem == "10X 3' v3"]))),
          by = group][order(-pct_v3)])

saveRDS(sce,     file.path(OUTDIR, "reference_sce.rds"))
saveRDS(markers, file.path(OUTDIR, "markers.rds"))
cat("\nwritten:", file.path(OUTDIR, "reference_sce.rds"), "and markers.rds\n")
