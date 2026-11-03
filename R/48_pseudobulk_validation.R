# R/48_pseudobulk_validation.R  -  Amendment 9, Step 1
# Donors split in half (seed 42). Reference from half A; 100 pseudobulk
# samples of 2,000 cells from half B with known proportions. Deconvolved
# with the GTEx settings (14 groups, same markers).
# Pass: Pearson r >= 0.70 for every group with true mean >= 1%,
#       and overall RMSE <= 0.05.
# Run with: Rscript R/48_pseudobulk_validation.R   (in tmux)

t0 <- Sys.time()
suppressMessages({library(MuSiC); library(SingleCellExperiment); library(Matrix); library(data.table)})
step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
IN <- "data/processed/music_t2"; OUT <- "results/music_t2"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

sce     <- readRDS(file.path(IN, "reference_sce.rds"))
markers <- readRDS(file.path(IN, "markers.rds"))
groups  <- levels(droplevels(colData(sce)$group))
stopifnot(length(groups) == 14)

## ---- 1. donor split ----------------------------------------------------
donors <- sort(unique(as.character(colData(sce)$donor)))
A <- sample(donors, floor(length(donors) / 2))
inA <- as.character(colData(sce)$donor) %in% A
refA <- sce[, inA]; poolB <- sce[, !inA]
colData(refA)$group <- droplevels(colData(refA)$group)
chk <- data.table(group = as.character(colData(sce)$group),
                  donor = as.character(colData(sce)$donor), half = ifelse(inA, "A", "B"))
split_tab <- chk[, .(cells = .N, donors = uniqueN(donor)), by = .(group, half)]
cat("cells / donors per group and half\n")
print(dcast(split_tab, group ~ half, value.var = c("cells", "donors")))
stopifnot(all(split_tab$donors >= 5), all(split_tab$cells >= 30))

## ---- 2. true proportions (Dirichlet around a plausible skin mix) ------
base <- c("Interfollicular Epidermis" = .34, "Fibroblast" = .25, "Vascular EC" = .08,
          "Pilosebaceous Unit" = .06, "Eccrine sweat Gland" = .05, "Muscle" = .04,
          "Melanocyte" = .03, "Lymphatic EC" = .02, "Schwann cell" = .015,
          "Myeloid" = .03, "T/NK lymphocyte" = .03, "Langerhans cell" = .02,
          "Mast cell" = .02, "B lineage" = .015)
stopifnot(setequal(names(base), groups), abs(sum(base) - 1) < 1e-9)
N <- 100; NCELL <- 2000
rdir <- function(a) { x <- rgamma(length(a), shape = a); x / sum(x) }
P_design <- t(replicate(N, rdir(base * 100)))
colnames(P_design) <- names(base)

## ---- 3. build pseudobulk from half B ----------------------------------
gB <- as.character(colData(poolB)$group)
idx_by_group <- split(seq_len(ncol(poolB)), gB)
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
PB <- as.matrix(counts(poolB) %*% W)
colnames(PB) <- rownames(P_true) <- sprintf("PB%03d", seq_len(N))
step("pseudobulk built: ", nrow(PB), " genes x ", ncol(PB), " samples")

## ---- 4. deconvolve -----------------------------------------------------
step("running music_prop on pseudobulk ...")
fit <- music_prop(bulk.mtx = PB, sc.sce = refA, clusters = "group", samples = "donor",
                  select.ct = groups, markers = markers, verbose = FALSE)
saveRDS(list(fit = fit, P_true = P_true, donors_A = A), file.path(OUT, "pseudobulk_fit.rds"))
step("fit saved")

## ---- 5. evaluate against Amendment 9 ----------------------------------
E <- fit$Est.prop.weighted[rownames(P_true), groups]
res <- data.table(group = groups,
                  true_mean = colMeans(P_true[, groups]),
                  est_mean  = colMeans(E),
                  pearson_r = sapply(groups, function(g) suppressWarnings(cor(P_true[, g], E[, g]))),
                  rmse      = sapply(groups, function(g) sqrt(mean((P_true[, g] - E[, g])^2))),
                  zeros     = colSums(E == 0))
res[, judged := true_mean >= 0.01]
res[, pass := !judged | (!is.na(pearson_r) & pearson_r >= 0.70)]
cat("\n--- per group (Est.prop.weighted vs true) ---\n")
print(res[order(-true_mean)], digits = 3)
rmse_all <- sqrt(mean((P_true[, groups] - E)^2))
cat(sprintf("\noverall RMSE: %.4f  (criterion <= 0.05)\n", rmse_all))
cat("groups failing r >= 0.70:", if (any(!res$pass)) paste(res[pass == FALSE, group], collapse = ", ") else "none", "\n")
verdict <- all(res$pass) && rmse_all <= 0.05
cat("\nSTEP 1 VERDICT:", if (verdict) "PASS - proceed to GTEx (Step 2)" else "FAIL - GTEx not run (Amendment 9)", "\n")
fwrite(res, "results/tables/48_pseudobulk_validation.csv")
step("done")
