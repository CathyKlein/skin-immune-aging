# R/19_primary_models.R
# Primary models for the two pre-specified outcomes.
#
# Model, fixed in Amendment 4 and carried unchanged into Amendment 5:
#   score ~ AGE_MID * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN
# All 651 samples. Outcomes: TOTAL_immune and Langerhans cell.
#
# Nothing is adjusted for multiple testing here: these are the two
# pre-specified primaries. Correction applies to the secondary signatures.
#
# Run with: Rscript R/19_primary_models.R

suppressMessages(library(data.table))

S    <- fread("results/tables/signature_scores_50.csv")
meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]

cat("scores   :", nrow(S), "rows\n")
cat("metadata :", nrow(meta), "rows\n")

## ---- join and verify -------------------------------------------------
keep <- c("SAMPID", "SUBJID", "SEX", "AGE", "DTHHRDY", "SMTSISCH", "SMRIN")
keep <- intersect(keep, names(meta))
d <- merge(S, meta[, ..keep], by = "SAMPID", all.x = TRUE)

cat("joined   :", nrow(d), "rows\n")
cat("unmatched:", sum(is.na(d$SEX)), "\n")
stopifnot(nrow(d) == nrow(S))

## ---- covariates ------------------------------------------------------
# GTEx AGE is a ten-year bracket such as "50-59"; AGE_MID is its midpoint
d[, AGE_MID := {
  p <- tstrsplit(as.character(AGE), "-", fixed = TRUE)
  (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2
}]
# SEX is held as text ("Female" / "Male") in this file, not as a 1/2 code
d[, SEXF := factor(tolower(trimws(SEX)), levels = c("female", "male"))]
stopifnot(!anyNA(d$SEXF))
stopifnot(sum(d$SEXF == "female") == 206, sum(d$SEXF == "male") == 445)
d[, HARDY := factor(DTHHRDY)]

cat("\nsex\n");          print(table(d$SEXF, useNA = "ifany"))
cat("\nage bracket\n");  print(table(d$AGE, useNA = "ifany"))
cat("\nHardy\n");        print(table(d$HARDY, useNA = "ifany"))
cat("\nmissing per covariate\n")
for (v in c("AGE_MID", "SEXF", "HARDY", "SMTSISCH", "SMRIN"))
  cat(sprintf("  %-10s %d\n", v, sum(is.na(d[[v]]))))

complete <- complete.cases(d[, .(AGE_MID, SEXF, HARDY, SMTSISCH, SMRIN)])
cat("\ncomplete cases for the model:", sum(complete), "of", nrow(d), "\n")

## ---- model helper ----------------------------------------------------
fit_one <- function(dt, outcome) {
  dt <- copy(dt)
  setnames(dt, outcome, "Y")
  m <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = dt)
  s <- summary(m)
  V <- vcov(m)

  cat("\n", strrep("=", 68), "\n", outcome, "\n", strrep("=", 68), "\n", sep = "")
  cat("n =", length(m$residuals),
      "   residual SD =", signif(s$sigma, 3),
      "   adj R2 =", signif(s$adj.r.squared, 3), "\n\n")
  print(round(s$coefficients, 5))

  # age slope within each sex, expressed per decade
  b <- coef(m)
  iname <- "AGE_MID:SEXFmale"
  slope <- function(add) {
    est <- b["AGE_MID"] + if (add) b[iname] else 0
    se  <- if (add)
      sqrt(V["AGE_MID","AGE_MID"] + 2*V["AGE_MID",iname] + V[iname,iname])
    else sqrt(V["AGE_MID","AGE_MID"])
    c(est = est*10, lo = (est - 1.96*se)*10, hi = (est + 1.96*se)*10,
      p = 2*pt(abs(est/se), df = m$df.residual, lower.tail = FALSE))
  }
  f <- slope(FALSE); mm <- slope(TRUE)
  cat("\nage slope per decade\n")
  cat(sprintf("  female  %+.5f  [%+.5f, %+.5f]  p = %.4g\n", f[1], f[2], f[3], f[4]))
  cat(sprintf("  male    %+.5f  [%+.5f, %+.5f]  p = %.4g\n", mm[1], mm[2], mm[3], mm[4]))
  cat(sprintf("\ninteraction (age x sex) p = %.4g\n",
              s$coefficients[iname, "Pr(>|t|)"]))

  data.table(outcome = outcome, n = length(m$residuals),
             term = rownames(s$coefficients),
             estimate = s$coefficients[, 1], se = s$coefficients[, 2],
             t = s$coefficients[, 3], p = s$coefficients[, 4])
}

out <- rbindlist(list(
  fit_one(d, "TOTAL_immune"),
  fit_one(d, "Langerhans cell")
))

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(out, "results/tables/primary_models_50.csv")
cat("\nwritten: results/tables/primary_models_50.csv\n")
