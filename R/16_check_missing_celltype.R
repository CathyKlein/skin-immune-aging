# R/16_check_missing_celltype.R
# Is a dominant cell type present in the bulk but absent from the reference?
# MuSiC Supplementary Note 3: no deconvolution method is accurate when a
# dominant cell type is missing from the reference.
# Adipocytes were excluded from the reference (56 cells in the atlas), yet
# suprapubic punch biopsies commonly include subcutaneous fat.
#
# Run with: Rscript R/16_check_missing_celltype.R

suppressMessages(library(data.table))

bulk   <- readRDS("data/processed/music/bulk_counts.rds")
shared <- fread("data/processed/shared_genes.tsv")
sym2id <- setNames(shared$gene_id, shared$symbol)

cpm <- sweep(bulk, 2, colSums(bulk), "/") * 1e6

SETS <- list(
  "Adipocyte"      = c("ADIPOQ","PLIN1","PLIN4","LEP","FABP4","CIDEC","CFD","GPD1"),
  "Keratinocyte"   = c("KRT1","KRT10","KRT14","KRT5","FLG","LOR"),
  "Fibroblast"     = c("COL1A1","COL1A2","COL3A1","DCN","LUM"),
  "Schwann/neural" = c("PLP1","MBP","MPZ","S100B","PMP22"),
  "Muscle"         = c("ACTA2","DES","MYH11"),
  "Endothelial"    = c("PECAM1","VWF","CDH5"),
  "Melanocyte"     = c("TYR","PMEL","DCT"),
  "Immune (all)"   = c("PTPRC"),
  "T cell"         = c("CD3D","CD3E","CD2"),
  "Macrophage"     = c("CD68","CD163","C1QA"),
  "Langerhans"     = c("CD207","CD1A"),
  "Mast cell"      = c("TPSAB1","CPA3"),
  "Sebaceous"      = c("PLIN2","AWAT2","MGST1"),
  "Eccrine gland"  = c("DCD","SCGB2A2","MUCL1")
)

cat(sprintf("%-16s %8s %12s %12s %10s\n",
            "marker set", "found", "mean CPM", "median CPM", "max CPM"))
for (nm in names(SETS)) {
  ids <- sym2id[SETS[[nm]]]
  ids <- ids[!is.na(ids) & ids %in% rownames(cpm)]
  if (!length(ids)) { cat(sprintf("%-16s %8s\n", nm, "0")); next }
  v <- colSums(cpm[ids, , drop = FALSE])
  cat(sprintf("%-16s %4d/%-3d %12.0f %12.0f %10.0f\n",
              nm, length(ids), length(SETS[[nm]]),
              mean(v), median(v), max(v)))
}

ad <- sym2id[SETS$Adipocyte]; ad <- ad[!is.na(ad) & ad %in% rownames(cpm)]
v  <- colSums(cpm[ad, , drop = FALSE]) / 1e4
cat("\nadipocyte markers as % of library, per sample\n")
print(round(summary(v), 2))
cat("samples above 1% :", sum(v > 1), "of", length(v), "\n")
cat("samples above 5% :", sum(v > 5), "of", length(v), "\n")
