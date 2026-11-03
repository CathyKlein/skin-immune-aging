# R/56_music_heldout.R - Amendment 12: MuSiC T2 with check genes held out.
# Run with: Rscript R/56_music_heldout.R   (in tmux)
t0 <- Sys.time()
suppressMessages({library(MuSiC); library(SingleCellExperiment); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
source("R/heldout_genes.R")
bulk    <- readRDS("data/processed/music/bulk_counts.rds")
sce     <- readRDS("data/processed/music_t2/reference_sce.rds")
markers <- readRDS("data/processed/music_t2/markers.rds")
shared  <- fread("data/processed/shared_genes.tsv")
ho_id   <- shared[symbol %in% unlist(HELDOUT), gene_id]
cat("held-out genes found:", length(ho_id), "of", length(unlist(HELDOUT)), "\n")
markers <- setdiff(markers, ho_id)
cat("markers after hold-out:", length(markers), "\n")
groups <- levels(droplevels(colData(sce)$group))
step("running music_prop ...")
fit <- music_prop(bulk.mtx = bulk, sc.sce = sce, clusters = "group", samples = "donor",
                  select.ct = groups, markers = markers, verbose = FALSE)
dir.create("results/exploratory", showWarnings = FALSE)
saveRDS(fit, "results/exploratory/56_music_heldout_fit.rds")
P <- fit$Est.prop.weighted[, groups]
fwrite(data.table(SAMPID = rownames(P), as.data.table(P)), "results/tables/56_music_heldout_props.csv")
print(round(sort(colMeans(P), decreasing = TRUE), 4))
step("done")
