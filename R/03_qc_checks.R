# 03_qc_checks.R
# Checks whether technical variables could impersonate an age x sex effect.

library(data.table)

slim <- fread("data/processed/suprapubic_slim.csv")

mid <- c("20-29"=25, "30-39"=35, "40-49"=45, "50-59"=55, "60-69"=65, "70-79"=75)
slim[, AGE_MID := mid[AGE]]

cat("=== AGE SPREAD ===\n")
cat("Between-donor SD, all:   ", round(sd(slim$AGE_MID), 2), "years\n")
cat("Between-donor SD, women: ", round(sd(slim$AGE_MID[slim$SEX == "Female"]), 2), "years\n")
cat("Within-bracket SD:       ", round(10/sqrt(12), 2), "years\n")

cat("\n=== AUTOLYSIS (SMATSSCR) ===\n")
print(table(slim$SMATSSCR, useNA = "ifany"))
cat("Severe (score 3):", sum(slim$SMATSSCR == 3, na.rm = TRUE), "samples\n")
cat("\nBy sex (column proportions):\n")
print(round(prop.table(table(slim$SMATSSCR, slim$SEX), margin = 2), 3))

cat("\n=== HARDY SCALE (DTHHRDY) ===\n")
cat("0=Ventilator 1=Violent/fast 2=Fast natural 3=Intermediate 4=Slow\n")
cat("\nCounts by sex:\n")
print(table(slim$DTHHRDY, slim$SEX, useNA = "ifany"))
cat("\nColumn proportions by sex:\n")
print(round(prop.table(table(slim$DTHHRDY, slim$SEX), margin = 2), 3))
cat("\nChi-square, Hardy vs sex:\n")
print(chisq.test(table(slim$DTHHRDY, slim$SEX)))
cat("\nHardy by age bracket (column proportions):\n")
print(round(prop.table(table(slim$DTHHRDY, slim$AGE), margin = 2), 3))

cat("\n=== COLLECTION CENTRE ===\n")
print(table(slim$SMCENTER, slim$SEX))
cat("\nCentre by age bracket:\n")
print(table(slim$SMCENTER, slim$AGE))

cat("\n=== BATCH GRANULARITY ===\n")
cat("Expression batches (SMGEBTCH):", length(unique(slim$SMGEBTCH)), "\n")
if ("SMNABTCH" %in% names(slim)) {
  cat("Nucleic acid batches (SMNABTCH):", length(unique(slim$SMNABTCH)), "\n")
  cat("Samples per SMNABTCH:\n"); print(summary(as.numeric(table(slim$SMNABTCH))))
}

cat("\n=== ISCHEMIC TIME AND RIN ===\n")
cat("By sex:\n")
print(slim[, .(n = .N,
               ischemic_median = as.numeric(median(SMTSISCH, na.rm = TRUE)),
               ischemic_mean   = as.numeric(mean(SMTSISCH, na.rm = TRUE)),
               rin_mean        = as.numeric(mean(SMRIN, na.rm = TRUE))), by = SEX])

cat("\nBy age bracket:\n")
print(slim[, .(n = .N,
               ischemic_median = as.numeric(median(SMTSISCH, na.rm = TRUE)),
               rin_mean        = as.numeric(mean(SMRIN, na.rm = TRUE))),
           by = AGE][order(AGE)])

cat("\nBy Hardy scale:\n")
print(slim[, .(n = .N,
               ischemic_median = as.numeric(median(SMTSISCH, na.rm = TRUE)),
               rin_mean        = as.numeric(mean(SMRIN, na.rm = TRUE))),
           by = DTHHRDY][order(DTHHRDY)])

cat("\nIschemic time, women vs men (t-test):\n")
print(t.test(SMTSISCH ~ SEX, data = slim))

cat("\nIschemic time vs age (correlation):\n")
print(cor.test(slim$AGE_MID, slim$SMTSISCH, use = "complete.obs"))

cat("\nRIN vs age (correlation):\n")
print(cor.test(slim$AGE_MID, slim$SMRIN, use = "complete.obs"))

fwrite(slim, "data/processed/suprapubic_slim.csv")
cat("\nRe-wrote slim file with AGE_MID added.\n")
