# R/63_bayesprism_pseudobulk.R - Amendment 12: BayesPrism on the R/48 pseudobulk design.
t0 <- Sys.time()
suppressMessages({library(BayesPrism); library(SingleCellExperiment); library(Matrix); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
source("R/heldout_genes.R")
sce    <- readRDS("data/processed/music_t2/reference_sce.rds")
shared <- fread("data/processed/shared_genes.tsv")
genes  <- intersect(setdiff(unique(fread("data/processed/bisque/markers.tsv")$gene_id),
                            shared[symbol %in% unlist(HELDOUT), gene_id]), rownames(sce))
groups <- levels(droplevels(colData(sce)$group))

## ---- identical to R/48: donor split and Dirichlet design (seed 42) ----
set.seed(42)
donors <- sort(unique(as.character(colData(sce)$donor)))
A <- sample(donors, floor(length(donors) / 2))
inA <- as.character(colData(sce)$donor) %in% A
poolB <- sce[, !inA]
base <- c("Interfollicular Epidermis" = .34, "Fibroblast" = .25, "Vascular EC" = .08,
          "Pilosebaceous Unit" = .06, "Eccrine sweat Gland" = .05, "Muscle" = .04,
          "Melanocyte" = .03, "Lymphatic EC" = .02, "Schwann cell" = .015,
          "Myeloid" = .03, "T/NK lymphocyte" = .03, "Langerhans cell" = .02,
          "Mast cell" = .02, "B lineage" = .015)
N <- 100; NCELL <- 2000
rdir <- function(a) { x <- rgamma(length(a), shape = a); x / sum(x) }
P_design <- t(replicate(N, rdir(base * 100))); colnames(P_design) <- names(base)
gB <- as.character(colData(poolB)$group); idx_by_group <- split(seq_len(ncol(poolB)), gB)
W <- Matrix(0, nrow = ncol(poolB), ncol = N, sparse = TRUE)
P_true <- matrix(0, N, length(groups), dimnames = list(NULL, groups))
for (s in seq_len(N)) {
  n_ct <- as.vector(rmultinom(1, NCELL, P_design[s, ])); names(n_ct) <- colnames(P_design)
  for (g in names(n_ct)) if (n_ct[g] > 0) {
    pick <- sample(idx_by_group[[g]], n_ct[g], replace = TRUE)
    tt <- table(pick); W[as.integer(names(tt)), s] <- W[as.integer(names(tt)), s] + as.numeric(tt)
  }
  P_true[s, names(n_ct)] <- n_ct / NCELL
}
PB <- as.matrix(counts(poolB)[genes, ] %*% W)
colnames(PB) <- rownames(P_true) <- sprintf("PB%03d", seq_len(N))
step("pseudobulk built: ", length(genes), " genes x ", N, " samples")

## ---- BayesPrism, reference from half A --------------------------------
ref <- t(as.matrix(counts(sce)[genes, inA])); lab <- as.character(colData(sce)$group)[inA]
keep <- rowSums(ref) > 0; ref <- ref[keep, ]; lab <- lab[keep]
prism <- new.prism(reference = ref, mixture = t(PB), input.type = "count.matrix",
                   cell.type.labels = lab, cell.state.labels = lab, key = NULL,
                   outlier.cut = 0.01, outlier.fraction = 0.1)
step("running BayesPrism ...")
res <- run.prism(prism = prism, n.cores = 2)
E <- get.fraction(bp = res, which.theta = "final", state.or.type = "type")[rownames(P_true), groups]

out <- data.table(group = groups, true_mean = colMeans(P_true), est_mean = colMeans(E),
                  pearson_r = sapply(groups, function(g) cor(P_true[, g], E[, g])),
                  rmse = sapply(groups, function(g) sqrt(mean((P_true[, g] - E[, g])^2))))
out[, meets_r := true_mean < 0.01 | pearson_r >= 0.70]
cat("\n--- BayesPrism pseudobulk (R/48 design) ---\n"); print(out[order(-true_mean)], digits = 3)
cat(sprintf("\noverall RMSE: %.4f\n", sqrt(mean((P_true - E)^2))))
fwrite(out, "results/tables/63_bayesprism_pseudobulk.csv")
saveRDS(list(E = E, P_true = P_true), "results/exploratory/63_bayesprism_pseudobulk.rds")
step("done")
