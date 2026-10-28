# R/33_photoexposure_subgroups.R
# EXPLORATORY. Follows the subgroup figures of 2026-10-28.
#
# Four parts:
#   A. the same 11 immune signatures in all four subgroups
#      (women/men x exposed/protected), with Benjamini-Hochberg applied
#      ACROSS ALL FOUR RUNS rather than within each, since the subgroups
#      were examined together.
#   B. formal interaction tests. A significant slope in one subgroup and a
#      non-significant slope in another is not evidence that they differ;
#      only the interaction tests that.
#   C. per-bracket adjusted means, so the age range is described rather
#      than summarised by one slope. No bracket is removed.
#   D. leave-one-bracket-out, applied to every bracket in turn, to show
#      whether any single bracket carries the slope.
#
# Run with: Rscript R/33_photoexposure_subgroups.R

suppressMessages(library(data.table))

SHOW <- c("TOTAL_immune","CD4+ T cell","CD8+ T cell","Other T cell",
          "B lineage","NK cell","Monocyte","Macrophage","cDC",
          "Langerhans cell","Mast cell")
BRACKETS <- c("20-29","30-39","40-49","50-59","60-69","70-79")

d <- fread("results/tables/skin_both_scores.csv")
d[, SEXF := factor(ifelse(SEX == 2, "Women", "Men"), levels = c("Women","Men"))]
d[, HARDY := factor(DTHHRDY)]
d[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
d[, AGEF := factor(AGE, levels = BRACKETS)]

zadj <- function(dat, k) {
  f <- lm(as.formula(sprintf("`%s` ~ HARDY + SMTSISCH + SMRIN", k)),
          data = dat, na.action = na.exclude)
  as.numeric(scale(residuals(f) + mean(dat[[k]], na.rm = TRUE)))
}

## ================================================== A. four subgroups
cat("\n", strrep("=", 86), "\nA. age slope in each subgroup, BH across all 44 tests\n",
    strrep("=", 86), "\n", sep = "")

grid <- CJ(who = c("Women","Men"), site = c("protected","exposed"),
           k = SHOW, sorted = FALSE)
A <- rbindlist(lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i]
  dd <- d[SEXF == g$who & TISSUE == g$site]
  dd[, Y := zadj(dd, g$k)]
  s <- summary(lm(Y ~ AGE_MID + HARDY + SMTSISCH + SMRIN,
                  data = dd))$coefficients["AGE_MID", ]
  data.table(who = g$who, site = g$site, outcome = g$k, n = nrow(dd),
             slope = s[1] * 10, se = s[2] * 10, p = s[4])
}))
A[, q_all := p.adjust(p, "BH")]          # across all 44
A[, q_within := p.adjust(p, "BH"), by = .(who, site)]

for (w in c("Women","Men")) for (s in c("protected","exposed")) {
  cat(sprintf("\n--- %s, %s skin (n = %d) ---\n", w, s,
              A[who == w & site == s, n][1]))
  cat(sprintf("%-16s %9s %18s %9s %9s %9s\n",
              "signature","slope","95% CI","p","q within","q all 44"))
  r <- A[who == w & site == s][order(p)]
  for (i in seq_len(nrow(r))) {
    x <- r[i]
    cat(sprintf("%-16s %+9.3f  [%+6.3f,%+6.3f] %9.3g %9.3g %9.3g\n",
                x$outcome, x$slope, x$slope - 1.96*x$se,
                x$slope + 1.96*x$se, x$p, x$q_within, x$q_all))
  }
}
cat("\nsignificant at q(within each subgroup) < 0.05:", A[q_within < 0.05, .N], "\n")
cat("significant at q(across all 44)      < 0.05:", A[q_all    < 0.05, .N], "\n")

## ================================================== B. interactions
cat("\n", strrep("=", 86), "\nB. formal interaction tests\n",
    strrep("=", 86), "\n", sep = "")

cat("\nB1. age x sex, within sun-exposed skin\n")
cat(sprintf("%-16s %+12s %12s %10s\n", "signature",
            "women-men", "interaction p", "q(BH)"))
B1 <- rbindlist(lapply(SHOW, function(k) {
  dd <- d[TISSUE == "exposed"]; dd[, Y := zadj(dd, k)]
  s <- summary(lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN,
                  data = dd))$coefficients
  data.table(outcome = k, diff = -s["AGE_MID:SEXFMen", 1] * 10,
             p = s["AGE_MID:SEXFMen", 4])
}))
B1[, q := p.adjust(p, "BH")]
for (i in seq_len(nrow(B1[order(p)]))) {
  x <- B1[order(p)][i]
  cat(sprintf("%-16s %+12.3f %12.3g %10.3g\n", x$outcome, x$diff, x$p, x$q))
}

cat("\nB2. age x tissue, within women (paired donors, within-donor difference)\n")
pd <- d[PAIRED == TRUE]
ex <- pd[TISSUE == "exposed"]; pr <- pd[TISSUE == "protected"]
setkey(ex, SUBJID); setkey(pr, SUBJID)
stopifnot(identical(ex$SUBJID, pr$SUBJID))
DD <- data.table(SEXF = ex$SEXF, AGE_MID = ex$AGE_MID,
                 d_RIN = ex$SMRIN - pr$SMRIN,
                 d_isch = ex$SMTSISCH - pr$SMTSISCH)
for (k in SHOW) {
  v <- c(ex[[k]], pr[[k]]); mu <- mean(v, na.rm = TRUE); sg <- sd(v, na.rm = TRUE)
  DD[[k]] <- (ex[[k]] - mu)/sg - (pr[[k]] - mu)/sg
}
cat(sprintf("%-16s %12s %10s %10s %10s\n", "signature",
            "women/decade", "p", "men/decade", "p"))
B2 <- rbindlist(lapply(SHOW, function(k) {
  out <- lapply(c("Women","Men"), function(w) {
    dd <- DD[SEXF == w]; dd[, Y := dd[[k]]]
    s <- summary(lm(Y ~ AGE_MID + d_RIN + d_isch,
                    data = dd))$coefficients["AGE_MID", ]
    c(s[1] * 10, s[4])
  })
  data.table(outcome = k, w_slope = out[[1]][1], w_p = out[[1]][2],
             m_slope = out[[2]][1], m_p = out[[2]][2])
}))
for (i in seq_len(nrow(B2))) {
  x <- B2[i]
  cat(sprintf("%-16s %+12.3f %10.3g %+10.3f %10.3g\n",
              x$outcome, x$w_slope, x$w_p, x$m_slope, x$m_p))
}

## ================================================== C. per-bracket means
cat("\n", strrep("=", 86), "\nC. adjusted mean per age bracket, women in sun-exposed skin\n",
    "    (every bracket estimated; none removed)\n", strrep("=", 86), "\n", sep = "")
dw <- d[SEXF == "Women" & TISSUE == "exposed"]
cat(sprintf("%-16s %s\n", "signature",
            paste(sprintf("%9s", BRACKETS), collapse = "")))
cat(sprintf("%-16s %s\n", "n",
            paste(sprintf("%9d", dw[, .N, by = AGEF][match(BRACKETS, AGEF), N]),
                  collapse = "")))
for (k in SHOW) {
  dd <- copy(dw); dd[, Y := zadj(dd, k)]
  m <- lm(Y ~ 0 + AGEF + HARDY + SMTSISCH + SMRIN, data = dd)
  b <- coef(m)[paste0("AGEF", BRACKETS)]
  cat(sprintf("%-16s %s\n", k, paste(sprintf("%+9.2f", b), collapse = "")))
}

## ================================================== D. leave one bracket out
cat("\n", strrep("=", 86),
    "\nD. leave-one-bracket-out, women in sun-exposed skin\n",
    "    each bracket removed in turn, so no group is singled out\n",
    strrep("=", 86), "\n", sep = "")
cat(sprintf("%-16s %9s %s\n", "signature", "all",
            paste(sprintf("%9s", paste0("-", BRACKETS)), collapse = "")))
for (k in SHOW) {
  dd <- copy(dw); dd[, Y := zadj(dd, k)]
  full <- summary(lm(Y ~ AGE_MID + HARDY + SMTSISCH + SMRIN,
                     data = dd))$coefficients["AGE_MID", 1] * 10
  outs <- sapply(BRACKETS, function(b) {
    sub <- dd[AGEF != b]
    tryCatch(summary(lm(Y ~ AGE_MID + HARDY + SMTSISCH + SMRIN,
                        data = sub))$coefficients["AGE_MID", 1] * 10,
             error = function(e) NA_real_)
  })
  cat(sprintf("%-16s %+9.3f %s\n", k, full,
              paste(sprintf("%+9.3f", outs), collapse = "")))
}

fwrite(A,  "results/tables/subgroup_age_slopes.csv")
fwrite(B1, "results/tables/exposed_age_by_sex.csv")
fwrite(B2, "results/tables/paired_delta_by_sex.csv")
cat("\nwritten: three tables in results/tables/\n")
