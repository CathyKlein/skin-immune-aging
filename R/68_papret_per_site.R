# R/68_papret_per_site.R - Amendment 13 (exploratory): adjusted age slope of the
# papillary/reticular scores within each site (model of Amendment 5, as R/59):
#   score ~ AGE_MID * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN, sex as sum-to-zero
#   contrast, so the AGE_MID coefficient is the mean of female and male slopes.
# Scores standardised across all samples of both sites (same scale). Run for the
# 559 paired donors and, as a check, for all samples of each site.
suppressMessages(library(data.table)); options(width = 200)
S <- fread("results/tables/67_papret_scores.csv")
M <- fread("data/processed/skin_both_metadata.csv")
d <- merge(S, M[, .(SAMPID, SUBJID, PAIRED, AGE, SEX, DTHHRDY, SMTSISCH, SMRIN)], by = "SAMPID")
d[, AGE_MID := { p <- tstrsplit(as.character(AGE), "-", fixed = TRUE); (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2 }]
d[, SEXF := factor(SEX, levels = c(2, 1), labels = c("female", "male"))]
d[, HARDY := factor(DTHHRDY)]
OUT <- c(balance = "balance", papillary = "pap_filtered", reticular = "ret_filtered")
for (k in OUT) set(d, j = k, value = as.numeric(scale(d[[k]])))

slope <- function(dd, k) {
  dd <- copy(dd); dd$Y <- dd[[k]]
  dd <- dd[complete.cases(dd[, .(Y, AGE_MID, SEXF, HARDY, SMTSISCH, SMRIN)])]
  contrasts(dd$SEXF) <- contr.sum(2)
  m <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  ci <- confint(m)["AGE_MID", ] * 10
  data.table(n = nrow(dd), slope10 = coef(m)[["AGE_MID"]] * 10, lo = ci[[1]], hi = ci[[2]],
             p = summary(m)$coefficients["AGE_MID", 4])
}
res <- rbindlist(lapply(c("paired donors", "all samples"), function(set) {
  dd <- if (set == "paired donors") d[PAIRED == TRUE] else d
  rbindlist(lapply(c("protected", "exposed"), function(t)
    rbindlist(lapply(names(OUT), function(o)
      cbind(data.table(samples = set, site = t, outcome = o), slope(dd[TISSUE == t], OUT[[o]]))))))
}))
res[, call := fifelse(lo > 0, "rises with age", fifelse(hi < 0, "falls with age", "no clear change"))]
cat("--- adjusted age slope within each site (SD per decade) ---\n")
print(res[, .(samples, site, outcome, n, slope10 = round(slope10, 3), lo = round(lo, 3),
              hi = round(hi, 3), p = signif(p, 2), call)])
fwrite(res, "results/tables/68_papret_per_site.csv")
