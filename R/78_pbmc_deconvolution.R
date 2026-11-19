# R/78_pbmc_deconvolution.R - Amendment 15: MuSiC, Bisque or BayesPrism with the PBMC reference.
# Usage: Rscript R/78_pbmc_deconvolution.R <music|bisque|bayesprism> <protected|exposed>
# BayesPrism in tmux.
t0 <- Sys.time()
args <- commandArgs(trailingOnly = TRUE)
METHOD <- match.arg(args[1], c("music", "bisque", "bayesprism"))
TISSUE <- match.arg(args[2], c("protected", "exposed"))
suppressMessages({library(data.table); library(Matrix); library(SingleCellExperiment)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
IN <- "data/processed/pbmc"
sce <- readRDS(file.path(IN, "reference_sce.rds"))
bulk <- readRDS(c(protected = "data/processed/music/bulk_counts.rds",
                  exposed   = "data/processed/music/bulk_counts_lowerleg.rds")[[TISSUE]])
groups <- levels(colData(sce)$group)
step(METHOD, " | ", TISSUE, " | bulk ", ncol(bulk), " samples | reference ", ncol(sce), " cells, ", length(groups), " groups")

if (METHOD == "music") {
  suppressMessages(library(MuSiC))
  genes <- intersect(readRDS(file.path(IN, "music_genes.rds")), rownames(bulk))
  step("genes used: ", length(genes))
  fit <- music_prop(bulk.mtx = bulk[genes, ], sc.sce = sce[genes, ], clusters = "group", samples = "donor",
                    select.ct = groups, markers = genes, verbose = FALSE)
  P <- fit$Est.prop.weighted[, groups]
}

if (METHOD == "bisque") {
  suppressMessages({library(BisqueRNA); library(Biobase)})
  genes <- intersect(unique(fread(file.path(IN, "markers.tsv"))$gene_id), rownames(bulk))
  X <- counts(sce)[genes, ]
  keep <- Matrix::colSums(X) > 0
  step("genes used: ", length(genes), " | cells with zero marker counts removed: ", sum(!keep))
  X <- X[, keep]; cd <- colData(sce)[keep, ]
  sc <- ExpressionSet(assayData = as.matrix(X),
                      phenoData = AnnotatedDataFrame(data.frame(cellType = as.character(cd$group),
                                                                SubjectName = as.character(cd$donor),
                                                                row.names = colnames(X))))
  fit <- ReferenceBasedDecomposition(ExpressionSet(assayData = bulk), sc, markers = genes,
                                     use.overlap = FALSE, old.cpm = TRUE, verbose = TRUE)
  P <- t(fit$bulk.props)[, groups]
}

if (METHOD == "bayesprism") {
  suppressMessages(library(BayesPrism))
  genes <- intersect(unique(fread(file.path(IN, "markers.tsv"))$gene_id), rownames(bulk))
  ref <- t(as.matrix(counts(sce)[genes, ]))
  keep <- rowSums(ref) > 0
  step("genes used: ", length(genes), " | cells with zero counts removed: ", sum(!keep))
  ref <- ref[keep, ]; lab <- as.character(colData(sce)$group)[keep]
  prism <- new.prism(reference = ref, mixture = t(bulk[genes, ]), input.type = "count.matrix",
                     cell.type.labels = lab, cell.state.labels = lab, key = NULL,
                     outlier.cut = 0.01, outlier.fraction = 0.1)
  step("running BayesPrism ...")
  fit <- run.prism(prism = prism, n.cores = 2)
  P <- get.fraction(bp = fit, which.theta = "final", state.or.type = "type")[, groups]
}

dir.create("results/exploratory", showWarnings = FALSE)
tag <- sprintf("78_pbmc_%s_%s", METHOD, TISSUE)
saveRDS(fit, file.path("results/exploratory", paste0(tag, "_fit.rds")))
fwrite(data.table(SAMPID = rownames(P), as.data.table(P)), file.path("results/tables", paste0(tag, "_props.csv")))
cat("\nmean composition:\n"); print(round(colMeans(P), 4))
cat("samples with each group at zero:\n"); print(colSums(P < 1e-6))
step("done -> results/tables/", tag, "_props.csv")
