# R/20_all_signatures.R
# The pre-specified model applied to every signature.
#
# Two purposes:
#   1. The secondary analysis of Amendment 5, with BH correction across the
#      19 group signatures.
#   2. A positive control. Both primary outcomes were null. If no signature
#      moves with age - including the structural ones, where age-related
#      change in skin is well established - then the measurement cannot
#      detect change in anything and the null is uninformative.
#
# Scores are standardised (mean 0, SD 1) so slopes are comparable across
# signatures and read as SD per decade. This is a rescaling only; p-values
# are unchanged.
#
# Run with: Rscript R/20_all_signatures.R

suppressMessages(library(data.table))

S    <- fread("results/tables/signature_scores_50.csv")
meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]

keep <- intersect(c("SAMPID","SUBJID","SEX","AGE","DTHHRDY","SMTSISCH","SMRIN"),
                  names(meta))
d <- merge(S, meta[, ..keep], by = "SAMPID", all.x = TRUE)
stopifnot(nrow(d) == nrow(S))

d[, AGE_MID := {
  p <- tstrsplit(as.character(AGE), "-", fixed = TRUE)
  (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2
}]
d[, SEXF := factor(tolower(trimws(SEX)), levels = c("female", "male"))]
d[, HARDY := factor(DTHHRDY)]
stopifnot(sum(d$SEXF == "female") == 206, sum(d$SEXF == "male") == 445)

sig <- setdiff(names(S), c("SAMPID", "QC_FAIL", "QC_REASON"))
cat("signatures:", length(sig), "   n =", nrow(d), "\n")

IN <- "AGE_MID:SEXFmale"

one <- function(k) {
  dd <- copy(d)
  dd[, Y := as.numeric(scale(dd[[k]]))]
  m1 <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  m0 <- lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  s1 <- summary(m1)$coefficients
  s0 <- summary(m0)$coefficients
  V  <- vcov(m1); b <- coef(m1)
  sl <- function(add) {
    est <- b["AGE_MID"] + if (add) b[IN] else 0
    se  <- if (add) sqrt(V["AGE_MID","AGE_MID"] + 2*V["AGE_MID",IN] + V[IN,IN])
           else sqrt(V["AGE_MID","AGE_MID"])
    c(est * 10, se * 10)
  }
  f <- sl(FALSE); m <- sl(TRUE)
  data.table(
    signature  = k,
    age_slope  = s0["AGE_MID", 1] * 10,
    age_lo     = (s0["AGE_MID", 1] - 1.96 * s0["AGE_MID", 2]) * 10,
    age_hi     = (s0["AGE_MID", 1] + 1.96 * s0["AGE_MID", 2]) * 10,
    p_age      = s0["AGE_MID", 4],
    sex_diff   = s0["SEXFmale", 1],
    p_sex      = s0["SEXFmale", 4],
    slope_f    = f[1],
    slope_m    = m[1],
    p_inter    = s1[IN, 4],
    adjR2      = summary(m0)$adj.r.squared)
}

res <- rbindlist(lapply(sig, one))

# BH across the 19 group signatures only; the two TOTAL_ outcomes are primaries
grp <- !grepl("^TOTAL_", res$signature)
res[, q_age   := NA_real_][grp, q_age   := p.adjust(p_age,   "BH")]
res[, q_sex   := NA_real_][grp, q_sex   := p.adjust(p_sex,   "BH")]
res[, q_inter := NA_real_][grp, q_inter := p.adjust(p_inter, "BH")]

setorder(res, p_age)
cat("\n--- AGE, pooled across sex (SD per decade) ---\n")
cat(sprintf("%-28s %8s %18s %9s %9s\n",
            "signature", "slope", "95% CI", "p", "q(BH)"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-28s %+8.3f  [%+6.3f,%+6.3f] %9.4g %9s\n",
              r$signature, r$age_slope, r$age_lo, r$age_hi, r$p_age,
              ifelse(is.na(r$q_age), "-", sprintf("%.4g", r$q_age))))
}

setorder(res, p_inter)
cat("\n--- AGE x SEX interaction ---\n")
cat(sprintf("%-28s %10s %10s %9s %9s\n",
            "signature", "slope F", "slope M", "p", "q(BH)"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-28s %+10.3f %+10.3f %9.4g %9s\n",
              r$signature, r$slope_f, r$slope_m, r$p_inter,
              ifelse(is.na(r$q_inter), "-", sprintf("%.4g", r$q_inter))))
}

setorder(res, p_sex)
cat("\n--- SEX main effect (male minus female, SD) ---\n")
cat(sprintf("%-28s %10s %9s %9s\n", "signature", "diff", "p", "q(BH)"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-28s %+10.3f %9.4g %9s\n",
              r$signature, r$sex_diff, r$p_sex,
              ifelse(is.na(r$q_sex), "-", sprintf("%.4g", r$q_sex))))
}

setorder(res, signature)
fwrite(res, "results/tables/all_signature_models_50.csv")
cat("\nwritten: results/tables/all_signature_models_50.csv\n")

cat("\nsignatures with q(BH) < 0.05\n")
cat("  age        :", sum(res$q_age   < 0.05, na.rm = TRUE), "\n")
cat("  sex        :", sum(res$q_sex   < 0.05, na.rm = TRUE), "\n")
cat("  interaction:", sum(res$q_inter < 0.05, na.rm = TRUE), "\n")
