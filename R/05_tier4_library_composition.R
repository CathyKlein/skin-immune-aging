# R/05_tier4_library_composition.R
# Tier 4: profile the library-composition QC variables.
# Purpose is description, not inference: establish type, scale, missingness,
# redundancy, and whether any of them track age or sex.
# Run with: source("R/05_tier4_library_composition.R")

library(data.table)

vars <- c("SM3PBMD","SMRRNART","SMEXNCRT","SMNTRNRT","SMNTERRT",
          "SMGNSDTC","SMMFLGTH","SMMAPRT","SMDPMPRT")

meta <- fread("data/processed/suprapubic_metadata.csv")

## ---- 1. Which of them exist in the v11 release file ------------------------
present <- vars[vars %in% names(meta)]
absent  <- setdiff(vars, names(meta))
cat("Present:", length(present), "of", length(vars), "\n")
if (length(absent)) cat("NOT in release file:", paste(absent, collapse = ", "), "\n")
cat("\n")

## ---- 2. Official definitions from the GTEx data dictionary -----------------
dd_path <- list.files("data/raw", pattern = "SampleAttributesDD.*[.]xlsx$",
                      full.names = TRUE)[1]
if (!is.na(dd_path) && requireNamespace("readxl", quietly = TRUE)) {
  dd <- as.data.table(readxl::read_excel(dd_path))
  setnames(dd, 1, "VARNAME")
  cat("=== DEFINITIONS (from", basename(dd_path), ") ===\n")
  print(dd[VARNAME %in% vars], width = 250)
  cat("\n")
} else {
  cat("Definitions skipped: install readxl, or DD file not found in data/raw/\n\n")
}

## ---- 3. Type, scale, missingness -------------------------------------------
profile <- rbindlist(lapply(present, function(v) {
  x <- meta[[v]]
  n <- is.numeric(x)
  data.table(
    variable  = v,
    class     = class(x)[1],
    n_missing = sum(is.na(x)),
    n_unique  = uniqueN(x),
    min    = if (n) as.numeric(min(x, na.rm = TRUE))           else NA_real_,
    q25    = if (n) as.numeric(quantile(x, .25, na.rm = TRUE)) else NA_real_,
    median = if (n) as.numeric(median(x, na.rm = TRUE))        else NA_real_,
    q75    = if (n) as.numeric(quantile(x, .75, na.rm = TRUE)) else NA_real_,
    max    = if (n) as.numeric(max(x, na.rm = TRUE))           else NA_real_,
    sd     = if (n) as.numeric(sd(x, na.rm = TRUE))            else NA_real_
  )
}))
cat("=== TYPE AND DISTRIBUTION ===\n")
print(profile)
cat("\n")

## keep only numeric, non-constant, sufficiently observed variables
num <- present[sapply(present, function(v) {
  x <- meta[[v]]
  is.numeric(x) && sum(!is.na(x)) > 10 && sd(x, na.rm = TRUE) > 0
})]
cat("Usable numeric metrics:", paste(num, collapse = ", "), "\n\n")

## ---- 4. Redundancy between metrics -----------------------------------------
cm <- cor(meta[, ..num], use = "pairwise.complete.obs", method = "spearman")
cat("=== SPEARMAN CORRELATION ===\n")
print(round(cm, 2))
cat("\n")

pr <- as.data.table(as.table(cm))
setnames(pr, c("v1", "v2", "rho"))
pr <- pr[as.character(v1) != as.character(v2)]
pr[, key := paste(pmin(as.character(v1), as.character(v2)),
                  pmax(as.character(v1), as.character(v2)))]
pr <- unique(pr, by = "key")
cat("Redundant pairs, |rho| >= 0.7 (never put both in one model):\n")
print(pr[abs(rho) >= 0.7][order(-abs(rho)), .(v1, v2, rho = round(rho, 2))])
cat("\n")

## ---- 5. How many independent dimensions are really present -----------------
cc <- complete.cases(meta[, ..num])
if (sum(cc) > 10) {
  pca <- prcomp(meta[cc, ..num], center = TRUE, scale. = TRUE)
  ve  <- summary(pca)$importance[2, ]
  k   <- min(5, length(ve))
  cat("=== PCA ON QC METRICS (", sum(cc), "complete samples ) ===\n")
  cat("Variance explained:", paste(round(ve[1:k], 3), collapse = "  "), "\n")
  cat("Cumulative:        ", paste(round(cumsum(ve)[1:k], 3), collapse = "  "), "\n\n")
  cat("PC1 loadings:\n"); print(round(sort(pca$rotation[, 1]), 2)); cat("\n")
  cat("PC2 loadings:\n"); print(round(sort(pca$rotation[, 2]), 2)); cat("\n")
} else {
  cat("Too few complete cases for PCA.\n\n")
}

## ---- 6. Exposure-side check: do these track age or sex? --------------------
mid <- c("20-29"=25,"30-39"=35,"40-49"=45,"50-59"=55,"60-69"=65,"70-79"=75)
if (!"AGE_MID" %in% names(meta)) meta[, AGE_MID := mid[AGE]]
meta[, SEX := factor(SEX)]

hedges_g <- function(x, g) {
  ok <- !is.na(x)
  x <- x[ok]; g <- droplevels(g[ok])
  a <- x[g == levels(g)[1]]; b <- x[g == levels(g)[2]]
  n1 <- length(a); n2 <- length(b)
  sp <- sqrt(((n1-1)*var(a) + (n2-1)*var(b)) / (n1+n2-2))
  ((mean(a) - mean(b)) / sp) * (1 - 3 / (4*(n1+n2) - 9))
}

expo <- rbindlist(lapply(num, function(v) {
  x  <- meta[[v]]
  tt <- t.test(x ~ meta$SEX)
  ct <- cor.test(x, meta$AGE_MID, method = "pearson")
  data.table(variable = v,
             g_sex = hedges_g(x, meta$SEX), p_sex = tt$p.value,
             r_age = as.numeric(ct$estimate), p_age = ct$p.value)
}))
expo[, p_sex_adj := p.adjust(p_sex, "BH")]
expo[, p_age_adj := p.adjust(p_age, "BH")]
expo[, confounder_candidate := fifelse(
  (p_sex_adj < 0.05 & abs(g_sex) >= 0.2) | (p_age_adj < 0.05 & abs(r_age) >= 0.1),
  "YES", "no")]

cat("=== EXPOSURE-SIDE CHECK: association with age or sex ===\n")
cat("A metric unrelated to both cannot confound; it can only add precision.\n\n")
print(expo[, .(variable,
               g_sex = round(g_sex, 3), p_sex_adj = signif(p_sex_adj, 3),
               r_age = round(r_age, 3), p_age_adj = signif(p_age_adj, 3),
               confounder_candidate)])
cat("\n")

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(profile, "results/tables/tier4_profile.csv")
fwrite(as.data.table(cm, keep.rownames = "variable"),
       "results/tables/tier4_correlations.csv")
fwrite(expo, "results/tables/tier4_exposure_side.csv")
cat("Wrote 3 tables to results/tables/\n")
