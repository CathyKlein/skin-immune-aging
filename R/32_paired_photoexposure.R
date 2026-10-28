# R/32_paired_photoexposure.R
# Paired comparison of sun-exposed (lower leg) against sun-protected
# (suprapubic) skin in the 559 donors who contributed both.
#
# Design fixed in Amendment 8 (2026-10-28), committed before scoring.
#
# For each donor:  delta = score(exposed) - score(protected)
# Donor-level covariates (age, sex, Hardy) cancel in the difference. The two
# samples of a donor can still differ in RNA integrity and ischemic time, so
# those differences enter as covariates.
#
#   primary    delta ~ 1 + d_RIN + d_ischemic        intercept = tissue effect
#   secondary  delta ~ AGE_MID + SEXF + d_RIN + d_ischemic
#              a positive age term means the gap widens with age, which is
#              what cumulative photodamage predicts
#
# Scores are standardised across all 1118 paired samples before differencing,
# so effects are in SD units and comparable between signatures.
#
# Run with: Rscript R/32_paired_photoexposure.R

suppressMessages(library(data.table))

d <- fread("results/tables/skin_both_scores.csv")
d <- d[PAIRED == TRUE]
cat("paired samples:", nrow(d), "   donors:", uniqueN(d$SUBJID), "\n")
stopifnot(nrow(d) == 2 * uniqueN(d$SUBJID))
stopifnot(d[, .N, by = .(SUBJID, TISSUE)][N != 1, .N] == 0)

SKIP <- c("SAMPID","TISSUE","SUBJID","PAIRED","SMTSD","AGE","SEX","SEXF",
          "DTHHRDY","SMTSISCH","SMRIN","SMEXNCRT","SMRRNART","SMDPMPRT",
          "SMMAPRT","SM3PBMD","SMGNSDTC","AGE_MID")
SCORES <- setdiff(names(d), SKIP)
cat("outcomes:", length(SCORES), "\n")

# standardise across all paired samples, then difference
for (k in SCORES) {
  v <- d[[k]]
  if (all(is.na(v))) next
  set(d, j = k, value = (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))
}

ex <- d[TISSUE == "exposed"]
pr <- d[TISSUE == "protected"]
setkey(ex, SUBJID); setkey(pr, SUBJID)
stopifnot(identical(ex$SUBJID, pr$SUBJID))

D <- data.table(SUBJID = ex$SUBJID,
                AGE_MID = ex$AGE_MID,
                SEXF = factor(ifelse(ex$SEX == 2, "female", "male"),
                              levels = c("female", "male")),
                d_RIN = ex$SMRIN - pr$SMRIN,
                d_isch = ex$SMTSISCH - pr$SMTSISCH)
for (k in SCORES) D[[k]] <- ex[[k]] - pr[[k]]

cat("\nwithin-donor differences in technical covariates\n")
cat(sprintf("  RIN      median %+.2f   IQR %.2f\n",
            median(D$d_RIN, na.rm = TRUE), IQR(D$d_RIN, na.rm = TRUE)))
cat(sprintf("  ischemic median %+.1f   IQR %.1f  (minutes)\n",
            median(D$d_isch, na.rm = TRUE), IQR(D$d_isch, na.rm = TRUE)))

IMMUNE <- c("TOTAL_immune","B lineage","CD4+ T cell","CD8+ T cell","cDC",
            "Langerhans cell","Macrophage","Mast cell","Monocyte","NK cell",
            "Other T cell")
GROUP19 <- setdiff(SCORES, c("TOTAL_immune","TOTAL_structural",
                             grep("__full$|^gene_", SCORES, value = TRUE)))
SENSETS <- grep("__full$", SCORES, value = TRUE)
GENES   <- grep("^gene_", SCORES, value = TRUE)

one <- function(k) {
  dd <- copy(D); dd[, Y := dd[[k]]]
  m0 <- lm(Y ~ 1 + d_RIN + d_isch, data = dd)
  m1 <- lm(Y ~ AGE_MID + SEXF + d_RIN + d_isch, data = dd)
  s0 <- summary(m0)$coefficients; s1 <- summary(m1)$coefficients
  data.table(outcome = k, n = length(m0$residuals),
             delta = s0["(Intercept)", 1], se = s0["(Intercept)", 2],
             p = s0["(Intercept)", 4],
             age_slope = s1["AGE_MID", 1] * 10, p_agemod = s1["AGE_MID", 4],
             sex_diff = s1["SEXFmale", 1], p_sexmod = s1["SEXFmale", 4])
}
res <- rbindlist(lapply(SCORES, one))
res[, `:=`(lo = delta - 1.96 * se, hi = delta + 1.96 * se)]
res[, q := NA_real_]
res[outcome %in% GROUP19, q := p.adjust(p, "BH")]
res[outcome %in% SENSETS, q := p.adjust(p, "BH")]
res[outcome %in% GENES,   q := p.adjust(p, "BH")]
res[, q_agemod := NA_real_]
res[outcome %in% GROUP19, q_agemod := p.adjust(p_agemod, "BH")]

show <- function(rows, title) {
  cat("\n", strrep("=", 92), "\n", title, "\n", strrep("=", 92), "\n", sep = "")
  cat(sprintf("%-28s %9s %18s %10s %9s\n",
              "outcome", "exp-prot", "95% CI", "p", "q(BH)"))
  r <- res[outcome %in% rows][order(-abs(delta))]
  for (i in seq_len(nrow(r))) {
    x <- r[i]
    cat(sprintf("%-28s %+9.3f  [%+6.3f,%+6.3f] %10.3g %9s\n",
                x$outcome, x$delta, x$lo, x$hi, x$p,
                ifelse(is.na(x$q), "-", sprintf("%.3g", x$q))))
  }
}

show(c("TOTAL_immune", "TOTAL_structural"), "PRIMARY: total compartments")
show(GENES,   "PRIMARY: individual genes")
show(GROUP19, "SECONDARY: the 19 cell-type signatures")
show(SENSETS, "SECONDARY: senescence sets")

cat("\n", strrep("=", 92), "\n", sep = "")
cat("Does the exposed-protected gap widen with age? (SD per decade)\n")
cat(sprintf("%-28s %+10s %10s %10s\n", "outcome", "age slope", "p", "q(BH)"))
r <- res[outcome %in% c("TOTAL_immune", GENES, "Mast cell",
                        "Langerhans cell", "Melanocyte")][order(p_agemod)]
for (i in seq_len(nrow(r))) {
  x <- r[i]
  cat(sprintf("%-28s %+10.4f %10.3g %10s\n", x$outcome, x$age_slope,
              x$p_agemod, ifelse(is.na(x$q_agemod), "-",
                                 sprintf("%.3g", x$q_agemod))))
}

cat("\nAmendment 8 designated Pilosebaceous Unit in advance as the illustration\n")
cat("of the site confound (hair follicle density differs between leg and pubis\n")
cat("for reasons unrelated to sun):\n")
print(res[outcome == "Pilosebaceous Unit",
          .(delta = round(delta, 3), p = signif(p, 3))])

fwrite(res, "results/tables/paired_photoexposure.csv")
cat("\nwritten: results/tables/paired_photoexposure.csv\n")
