# R/58_bayesprism.R - Amendment 12: BayesPrism on GTEx suprapubic.
# Capped T2 reference; Bisque markers minus held-out genes; 4 cores.
# Run with: Rscript R/58_bayesprism.R   (in tmux; expect hours)
t0 <- Sys.time()
suppressMessages({library(BayesPrism); library(SingleCellExperiment); library(Matrix); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
cat("BayesPrism version:", as.character(packageVersion("BayesPrism")), "\n")
source("R/heldout_genes.R")
bulk   <- readRDS("data/processed/music/bulk_counts.rds")
sce    <- readRDS("data/processed/music_t2/reference_sce.rds")
shared <- fread("data/processed/shared_genes.tsv")
genes  <- setdiff(unique(fread("data/processed/bisque/markers.tsv")$gene_id),
                  shared[symbol %in% unlist(HELDOUT), gene_id])
genes  <- intersect(genes, rownames(sce))
cat("genes used:", length(genes), "\n")
ref <- t(as.matrix(counts(sce)[genes, ]))            # cells x genes
keep <- rowSums(ref) > 0
cat("cells with zero counts removed:", sum(!keep), "\n")
ref <- ref[keep, ]; lab <- as.character(colData(sce)$group)[keep]
mix <- t(bulk[genes, ])                               # samples x genes
step("reference ", nrow(ref), " cells; mixture ", nrow(mix), " samples")
prism <- new.prism(reference = ref, mixture = mix, input.type = "count.matrix",
                   cell.type.labels = lab, cell.state.labels = lab, key = NULL,
                   outlier.cut = 0.01, outlier.fraction = 0.1)
step("running BayesPrism (slow) ...")
res <- run.prism(prism = prism, n.cores = 4)
dir.create("results/exploratory", showWarnings = FALSE)
saveRDS(res, "results/exploratory/58_bayesprism_fit.rds")
theta <- get.fraction(bp = res, which.theta = "final", state.or.type = "type")
fwrite(data.table(SAMPID = rownames(theta), as.data.table(theta)), "results/tables/58_bayesprism_props.csv")
print(round(sort(colMeans(theta), decreasing = TRUE), 4))
step("done")
