# R/21_menopause_exploratory.R
# EXPLORATORY. Design and power fixed in docs/analysis_protocol.md,
# Amendment 6 (2026-10-25), committed before this script was run.
#
#   score ~ POST50 * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN
#
# The menopause-specific quantity is the POST50 effect in women minus the
# POST50 effect in men, i.e. the negative of the POST50 x male interaction.
# Scores are standardised, so all effects are in SD units.
#
# Detectable effect at 80% power is about 0.50 SD. Confidence intervals are
# the output; p-values are secondary.
#
# Run with: Rscript R/21_menopause_exploratory.R

suppressMessages(library(data.table))

TARGETS <- c("TOTAL_immune", "Langerhans cell", "Mast cell")

S    <- fread("results/tables/signature_scores_50.csv")
meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]

keep <- intersect(c("SAMPID","AGE","SEX","DTHHRDY","SMTSISCH","SMRIN"), names(meta))
d <- merge(S, meta[, ..keep], by = "SAMPID", all.x = TRUE)
stopifnot(nrow(d) == nrow(S))

d[, SEXF  := factor(tolower(trimws(SEX)), levels = c("female", "male"))]
d[, HARDY := factor(DTHHRDY)]
d[, BRACKET := as.numeric(substr(AGE, 1, 2))]
d[, POST50 := as.integer(BRACKET >= 50)]
stopifnot(sum(d$SEXF == "female") == 206, sum(d$SEXF == "male") == 445)

cat("cell sizes (rows = POST50)\n")
print(table(d$POST50, d$SEXF))

run <- function(dt, tag) {
  cat("\n", strrep("=", 70), "\n", tag, "\n", strrep("=", 70), "\n", sep = "")
  out <- list()
  for (k in TARGETS) {
    dd <- copy(dt)
    dd[, Y := as.numeric(scale(dd[[k]]))]
    m <- lm(Y ~ POST50 * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
    s <- summary(m)$coefficients
    V <- vcov(m); b <- coef(m)
    IN <- "POST50:SEXFmale"

    # POST50 effect within each sex
    ef_f  <- b["POST50"]
    se_f  <- sqrt(V["POST50","POST50"])
    ef_m  <- b["POST50"] + b[IN]
    se_m  <- sqrt(V["POST50","POST50"] + 2*V["POST50",IN] + V[IN,IN])
    # menopause-specific contrast: women minus men
    meno  <- -b[IN]
    se_me <- s[IN, 2]
    p_me  <- s[IN, 4]

    cat(sprintf("\n%s   (n = %d)\n", k, length(m$residuals)))
    cat(sprintf("  POST50 in women      %+6.3f  [%+6.3f, %+6.3f]\n",
                ef_f, ef_f - 1.96*se_f, ef_f + 1.96*se_f))
    cat(sprintf("  POST50 in men        %+6.3f  [%+6.3f, %+6.3f]\n",
                ef_m, ef_m - 1.96*se_m, ef_m + 1.96*se_m))
    cat(sprintf("  menopause-specific   %+6.3f  [%+6.3f, %+6.3f]   p = %.3g\n",
                meno, meno - 1.96*se_me, meno + 1.96*se_me, p_me))
    cat(sprintf("  SE of contrast       %6.3f   (Amendment 6 predicted 0.18)\n",
                se_me))
    cat(sprintf("  exceeds 0.50 SD      %s\n",
                ifelse(abs(meno) > 0.5, "YES", "no")))

    out[[k]] <- data.table(analysis = tag, signature = k,
                           post50_women = ef_f, post50_men = ef_m,
                           meno_specific = meno, se = se_me,
                           lo = meno - 1.96*se_me, hi = meno + 1.96*se_me,
                           p = p_me)
  }
  res <- rbindlist(out)
  res[, q := p.adjust(p, "BH")]
  res
}

main <- run(d, "all brackets")
sens <- run(d[BRACKET != 40], "sensitivity: 40-49 bracket removed")

cat("\nBH-adjusted p across the three targets (main analysis)\n")
print(main[, .(signature, p = signif(p, 3), q = signif(q, 3))])

fwrite(rbind(main, sens), "results/tables/menopause_exploratory.csv")
cat("\nwritten: results/tables/menopause_exploratory.csv\n")
cat("\nReminder (Amendment 6): effects below 0.50 SD are not reliably\n")
cat("detectable here. A null does not exclude them, and a nominally\n")
cat("significant result is hypothesis-generating only.\n")
