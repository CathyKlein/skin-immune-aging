# R/59_compare_methods.R - Amendment 12: three-method comparison.
# Per method and cell type: mean estimate, Spearman rho with held-out check
# genes, age slope (Amendment 5 model, sex as sum-to-zero contrast so the
# AGE_MID coefficient is the mean of female and male slopes). Estimates are
# z-scored within method; slopes are SD per 10 years. Signature-score slopes
# (Amendment 5 marker sets) are added for reference where names match.
# Run with: Rscript R/59_compare_methods.R   (works with 2 or 3 methods)
suppressMessages(library(data.table))
source("R/heldout_genes.R")
FILES <- c(MuSiC = "results/tables/56_music_heldout_props.csv",
           Bisque = "results/tables/57_bisque_heldout_props.csv",
           BayesPrism = "results/tables/58_bayesprism_props.csv")
FILES <- FILES[file.exists(FILES)]
cat("methods found:", paste(names(FILES), collapse = ", "), "\n")

bulk   <- readRDS("data/processed/music/bulk_counts.rds")
shared <- fread("data/processed/shared_genes.tsv")
cpm    <- sweep(bulk, 2, colSums(bulk), "/") * 1e6
sym2id <- setNames(shared$gene_id, shared$symbol)
check  <- sapply(HELDOUT, function(g) colSums(cpm[sym2id[g], , drop = FALSE]))  # samples x groups

meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
meta <- meta[, .(SAMPID, SEX, AGE, DTHHRDY, SMTSISCH, SMRIN)]
meta[, AGE_MID := { p <- tstrsplit(as.character(AGE), "-", fixed = TRUE)
                    (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2 }]
meta[, SEXF := factor(tolower(trimws(SEX)), levels = c("female", "male"))]
meta[, HARDY := factor(DTHHRDY)]

slope <- function(y, ids) {
  if (!is.finite(sd(y)) || sd(y) == 0) return(c(slope = NA, lo = NA, hi = NA, p = NA, n = 0))  # constant estimate (e.g. all zero)
  d <- meta[match(ids, SAMPID)]; d$Y <- as.numeric(scale(y))
  d <- d[complete.cases(d[, .(Y, AGE_MID, SEXF, HARDY, SMTSISCH, SMRIN)])]
  contrasts(d$SEXF) <- contr.sum(2)
  m <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = d)
  ci <- confint(m)["AGE_MID", ] * 10
  c(slope = unname(coef(m)["AGE_MID"]) * 10, lo = ci[[1]], hi = ci[[2]],
    p = summary(m)$coefficients["AGE_MID", 4], n = nrow(d))
}

res <- rbindlist(lapply(names(FILES), function(meth) {
  P <- fread(FILES[[meth]]); ids <- P$SAMPID
  rbindlist(lapply(names(HELDOUT), function(g) {
    if (!g %in% names(P)) return(NULL)
    y <- P[[g]]; s <- slope(y, ids)
    data.table(method = meth, group = g, mean = mean(y), zeros = sum(y == 0),
               rho = suppressWarnings(cor(y, check[ids, g], method = "spearman")),
               slope10 = s[["slope"]], lo = s[["lo"]], hi = s[["hi"]], p = s[["p"]])
  }))
}))

# signature-score reference (same model), where group names match
S <- fread("results/tables/signature_scores_50.csv")
sig <- rbindlist(lapply(intersect(names(HELDOUT), names(S)), function(g) {
  s <- slope(S[[g]], S$SAMPID)
  data.table(group = g, sig_slope10 = s[["slope"]], sig_lo = s[["lo"]], sig_hi = s[["hi"]])
}))

# support labels (Amendment 12)
lab <- res[, {
  good <- rho >= 0.50 & !is.na(rho)
  dirs <- sign(slope10[good])
  lvl <- if (sum(good) >= 2 && length(unique(dirs)) == 1) "Supported"
         else if (isTRUE(max(c(rho, -1), na.rm = TRUE) >= 0.30) || (sum(good) >= 2)) "Weak"
         else "Not measurable"
  list(support = lvl, n_methods_rho50 = sum(good),
       direction = if (sum(good) && length(unique(dirs)) == 1) c("down", "flat", "up")[dirs[1] + 2] else "-")
}, by = group]

cat("\n--- per method and cell type (slope = SD of estimate per 10 years) ---\n")
print(res[order(group, method)], digits = 3)
cat("\n--- support per cell type ---\n")
print(merge(lab, sig, by = "group", all.x = TRUE)[order(support, group)], digits = 3)

cat("\n--- positive control: melanocyte age slope (expected negative) ---\n")
mel <- res[group == "Melanocyte", .(method, rho, slope10, lo, hi, p)]
mel[, recovers_decline := hi < 0]
print(mel, digits = 3)
print(sig[group == "Melanocyte"], digits = 3)

fwrite(res, "results/tables/59_method_comparison.csv")
fwrite(merge(lab, sig, by = "group", all.x = TRUE), "results/tables/59_support_by_group.csv")
cat("\nwritten: results/tables/59_method_comparison.csv, 59_support_by_group.csv\n")
