# 04_tier1_confounders.R
# Tier 1 candidacy analysis: are DTHHRDY (manner of death) and SMTSISCH
# (ischemic time) associated with the two exposures, age and sex?
#
# NOTE ON DISTRIBUTIONAL ASSUMPTIONS
# Parametric tests are used by design. At n = 206 / 445 the central limit
# theorem makes the sampling distribution of the mean approximately normal
# even though ischemic time is right-skewed, so the p-values are valid.
# The skew still affects how well the MEAN describes the data, so medians
# and IQRs are reported alongside, and the ischemic-time tests are repeated
# on the log scale as a sensitivity check.
#
# Confounding cannot be assessed yet: there is no outcome. This establishes
# CANDIDACY only (association with the exposure).

library(data.table)

slim <- fread("data/processed/suprapubic_slim.csv")

mid <- c("20-29"=25, "30-39"=35, "40-49"=45, "50-59"=55, "60-69"=65, "70-79"=75)
if (!"AGE_MID" %in% names(slim)) slim[, AGE_MID := mid[AGE]]

slim[, SEX   := factor(SEX, levels = c("Female", "Male"))]
slim[, HARDY := factor(DTHHRDY, levels = 0:4,
                       labels = c("0 Ventilator", "1 Violent/fast", "2 Fast natural",
                                  "3 Intermediate", "4 Slow"))]
slim[, LOG_ISCH := log(SMTSISCH)]

cat("Samples:", nrow(slim), "| Women:", sum(slim$SEX == "Female"),
    "| Men:", sum(slim$SEX == "Male"), "\n\n")

# ---------------------------------------------------------------- helpers ----

cohens_d <- function(x, g) {                    # pooled SD, Hedges-corrected
  a <- x[g == levels(g)[1]]; b <- x[g == levels(g)[2]]
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  n1 <- length(a); n2 <- length(b)
  sp <- sqrt(((n1-1)*var(a) + (n2-1)*var(b)) / (n1+n2-2))
  d  <- (mean(a) - mean(b)) / sp
  d * (1 - 3 / (4*(n1+n2) - 9))                 # Hedges' g
}

cramers_v <- function(tb) {
  chi <- suppressWarnings(chisq.test(tb)$statistic)
  sqrt(as.numeric(chi) / (sum(tb) * min(dim(tb) - 1)))
}

eta_squared <- function(fit) {
  s <- summary(fit)[[1]]
  s[["Sum Sq"]][1] / sum(s[["Sum Sq"]])
}

label_magnitude <- function(value, kind) {
  v <- abs(value)
  cut_at <- switch(kind,
                   d    = c(0.20, 0.50, 0.80),
                   r    = c(0.10, 0.30, 0.50),
                   V    = c(0.10, 0.30, 0.50),
                   eta2 = c(0.01, 0.06, 0.14))
  if (v < cut_at[1]) "negligible"
  else if (v < cut_at[2]) "small"
  else if (v < cut_at[3]) "medium"
  else "large"
}

results <- list()
record <- function(exposure, covariate, test, statistic, df, p,
                   es_name, es_value, es_kind, note = "") {
  results[[length(results) + 1]] <<- data.table(
    exposure = exposure, covariate = covariate, test = test,
    statistic = round(statistic, 3), df = df,
    p_value = p,
    effect_size = es_name, effect_value = round(es_value, 3),
    magnitude = label_magnitude(es_value, es_kind), note = note)
}

# ------------------------------------------------------------ descriptives ----

cat("=== DESCRIPTIVES: ischemic time (minutes) ===\n")
desc_sex <- slim[, .(n = .N,
                     mean = round(mean(SMTSISCH, na.rm = TRUE), 1),
                     sd   = round(sd(SMTSISCH,   na.rm = TRUE), 1),
                     median = as.numeric(median(SMTSISCH, na.rm = TRUE)),
                     q25 = as.numeric(quantile(SMTSISCH, .25, na.rm = TRUE)),
                     q75 = as.numeric(quantile(SMTSISCH, .75, na.rm = TRUE))), by = SEX]
print(desc_sex)

cat("\nBy age bracket:\n")
desc_age <- slim[, .(n = .N,
                     mean = round(mean(SMTSISCH, na.rm = TRUE), 1),
                     sd   = round(sd(SMTSISCH,   na.rm = TRUE), 1),
                     median = as.numeric(median(SMTSISCH, na.rm = TRUE))), by = AGE][order(AGE)]
print(desc_age)

cat("\nBy manner of death:\n")
desc_hardy <- slim[, .(n = .N,
                       mean = round(mean(SMTSISCH, na.rm = TRUE), 1),
                       median = as.numeric(median(SMTSISCH, na.rm = TRUE))), by = HARDY][order(HARDY)]
print(desc_hardy)

# ---------------------------------------------------- TEST 1: Hardy ~ Sex ----

cat("\n\n=== TEST 1 · Manner of death vs SEX ===\n")
tb1 <- table(slim$HARDY, slim$SEX)
print(tb1)
cat("\nColumn proportions:\n"); print(round(prop.table(tb1, margin = 2), 3))
ct1 <- chisq.test(tb1)
v1  <- cramers_v(tb1)
print(ct1)
cat("Cramer's V =", round(v1, 3), "\n")
record("Sex", "DTHHRDY", "Chi-squared", as.numeric(ct1$statistic),
       as.numeric(ct1$parameter), ct1$p.value, "Cramer's V", v1, "V")

# ---------------------------------------------------- TEST 2: Hardy ~ Age ----

cat("\n=== TEST 2 · Manner of death vs AGE ===\n")
cat("One-way ANOVA: age (bracket midpoint) by manner of death\n\n")
fit2 <- aov(AGE_MID ~ HARDY, data = slim)
print(summary(fit2))
s2 <- summary(fit2)[[1]]
e2 <- eta_squared(fit2)
cat("Mean age by group:\n")
print(slim[, .(n = .N, mean_age = round(mean(AGE_MID), 1)), by = HARDY][order(HARDY)])
cat("\nEta-squared =", round(e2, 3), "\n")
record("Age", "DTHHRDY", "One-way ANOVA", s2[["F value"]][1],
       paste0(s2[["Df"]][1], ",", s2[["Df"]][2]), s2[["Pr(>F)"]][1],
       "Eta-squared", e2, "eta2")

# ------------------------------------------------ TEST 3: Ischemic ~ Sex ----

cat("\n=== TEST 3 · Ischemic time vs SEX ===\n")
t3 <- t.test(SMTSISCH ~ SEX, data = slim)
d3 <- cohens_d(slim$SMTSISCH, slim$SEX)
print(t3)
cat("Hedges' g =", round(d3, 3), "  (Female minus Male)\n")
record("Sex", "SMTSISCH", "Welch t-test", as.numeric(t3$statistic),
       round(as.numeric(t3$parameter), 1), t3$p.value, "Hedges' g", d3, "d")

cat("\n-- sensitivity: same test on log scale --\n")
t3L <- t.test(LOG_ISCH ~ SEX, data = slim)
d3L <- cohens_d(slim$LOG_ISCH, slim$SEX)
cat("t =", round(as.numeric(t3L$statistic), 3),
    " p =", signif(t3L$p.value, 3),
    " Hedges' g =", round(d3L, 3), "\n")
record("Sex", "SMTSISCH (log)", "Welch t-test", as.numeric(t3L$statistic),
       round(as.numeric(t3L$parameter), 1), t3L$p.value, "Hedges' g", d3L, "d",
       "sensitivity")

# ------------------------------------------------ TEST 4: Ischemic ~ Age ----

cat("\n=== TEST 4 · Ischemic time vs AGE ===\n")
c4 <- cor.test(slim$AGE_MID, slim$SMTSISCH, method = "pearson")
print(c4)
cat("r =", round(as.numeric(c4$estimate), 3),
    " R-squared =", round(as.numeric(c4$estimate)^2, 3), "\n")
record("Age", "SMTSISCH", "Pearson correlation", as.numeric(c4$statistic),
       as.numeric(c4$parameter), c4$p.value, "Pearson r",
       as.numeric(c4$estimate), "r")

cat("\n-- sensitivity: same test on log scale --\n")
c4L <- cor.test(slim$AGE_MID, slim$LOG_ISCH, method = "pearson")
cat("r =", round(as.numeric(c4L$estimate), 3),
    " p =", signif(c4L$p.value, 3), "\n")
record("Age", "SMTSISCH (log)", "Pearson correlation", as.numeric(c4L$statistic),
       as.numeric(c4L$parameter), c4L$p.value, "Pearson r",
       as.numeric(c4L$estimate), "r", "sensitivity")

# ------------------------------- TEST 5: Ischemic ~ Hardy (the mediation) ----

cat("\n=== TEST 5 · Ischemic time vs MANNER OF DEATH ===\n")
cat("Tests whether ischemic time is downstream of manner of death.\n\n")
fit5 <- aov(SMTSISCH ~ HARDY, data = slim)
print(summary(fit5))
s5 <- summary(fit5)[[1]]
e5 <- eta_squared(fit5)
cat("Eta-squared =", round(e5, 3), "\n")
record("(Hardy)", "SMTSISCH", "One-way ANOVA", s5[["F value"]][1],
       paste0(s5[["Df"]][1], ",", s5[["Df"]][2]), s5[["Pr(>F)"]][1],
       "Eta-squared", e5, "eta2", "mediation check")

# ------------------------------------------------------------ THE TABLE ----

tab <- rbindlist(results)
primary <- tab$note != "sensitivity"
tab[, p_adj := NA_real_]
tab[primary, p_adj := p.adjust(p_value, method = "BH")]

tab[, `:=`(p_value = signif(p_value, 3),
           p_adj   = signif(p_adj, 3))]

cat("\n\n=====================================================================\n")
cat("SUMMARY TABLE — Tier 1 covariate candidacy\n")
cat("Benjamini-Hochberg applied across the 4 primary tests only.\n")
cat("Pre-specified relevance thresholds: |g| >= 0.2, |r| >= 0.1, V >= 0.1, eta2 >= 0.01\n")
cat("=====================================================================\n\n")
print(tab[, .(exposure, covariate, test, statistic, df,
              p_value, p_adj, effect_size, effect_value, magnitude, note)])

tab[, candidate := fifelse(note == "sensitivity", "",
                    fifelse(!is.na(p_adj) & p_adj < 0.05 & magnitude != "negligible",
                            "YES - adjust for this", "no"))]

cat("\n--- Verdict ---\n")
print(tab[note != "sensitivity", .(exposure, covariate, p_adj, magnitude, candidate)])

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(tab,        "results/tables/tier1_confounder_tests.csv")
fwrite(desc_sex,   "results/tables/tier1_ischemic_by_sex.csv")
fwrite(desc_age,   "results/tables/tier1_ischemic_by_age.csv")
fwrite(desc_hardy, "results/tables/tier1_ischemic_by_hardy.csv")

cat("\nWrote 4 tables to results/tables/\n")
