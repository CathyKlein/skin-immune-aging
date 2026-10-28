# R/27_covariate_decomposition.R
# Yesterday's observation: senescence scores rise across age brackets in the
# raw data, and the rise disappears in the adjusted model. This script
# identifies which covariate is responsible, by adding them one at a time.
#
# Immune signatures are included because the same confounding may explain
# part of the apparent inflammaging reported elsewhere in bulk tissue.
#
# Run with: Rscript R/27_covariate_decomposition.R

suppressMessages(library(data.table))

d <- fread("results/tables/poster_data.csv")
d[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
d[, SEXF  := factor(tolower(trimws(SEX)), levels = c("female", "male"))]
d[, HARDY := factor(DTHHRDY)]
stopifnot(sum(d$SEXF == "female") == 206, sum(d$SEXF == "male") == 445)

TARGETS <- c("TOTAL_immune", "Mast cell", "Langerhans cell", "Melanocyte",
             "SAUL_SEN_MAYO__full", "REACTOME_CELLULAR_SENESCENCE__full",
             "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP__full",
             "FRIDMAN_SENESCENCE_UP__full")

MODELS <- list(
  "age alone"        = "Y ~ AGE_MID",
  "+ sex"            = "Y ~ AGE_MID + SEXF",
  "+ Hardy"          = "Y ~ AGE_MID + SEXF + HARDY",
  "+ ischemic time"  = "Y ~ AGE_MID + SEXF + HARDY + SMTSISCH",
  "+ RIN (full)"     = "Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN"
)

out <- list()
for (k in TARGETS) {
  dd <- copy(d)
  dd[, Y := as.numeric(scale(dd[[k]]))]
  cat("\n", strrep("=", 72), "\n", k, "\n", strrep("=", 72), "\n", sep = "")
  cat(sprintf("%-18s %10s %18s %10s\n", "model", "age/dec", "95% CI", "p"))
  for (nm in names(MODELS)) {
    m <- lm(as.formula(MODELS[[nm]]), data = dd)
    s <- summary(m)$coefficients["AGE_MID", ]
    est <- s[1] * 10; se <- s[2] * 10
    cat(sprintf("%-18s %+10.3f  [%+6.3f,%+6.3f] %10.3g\n",
                nm, est, est - 1.96 * se, est + 1.96 * se, s[4]))
    out[[length(out) + 1]] <- data.table(outcome = k, model = nm,
      age = est, lo = est - 1.96 * se, hi = est + 1.96 * se, p = s[4])
  }
  r <- rbindlist(out)[outcome == k]
  drop <- r[model == "age alone", age] - r[model == "+ RIN (full)", age]
  cat(sprintf("\n  change from unadjusted to fully adjusted: %+.3f SD per decade\n",
              -drop))
}

res <- rbindlist(out)
fwrite(res, "results/tables/covariate_decomposition.csv")

cat("\n", strrep("=", 72), "\n", sep = "")
cat("summary: age slope unadjusted vs fully adjusted\n")
w <- dcast(res[model %in% c("age alone", "+ RIN (full)")],
           outcome ~ model, value.var = c("age", "p"))
print(w)
cat("\nwritten: results/tables/covariate_decomposition.csv\n")
