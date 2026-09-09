# 01_explore_metadata.R
# Builds the sample-level metadata table for GTEx suprapubic skin
# and reports the age x sex design.

library(data.table)

subj <- fread("data/raw/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt")
samp <- fread("data/raw/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt")

cat("--- column names ---\n")
print(names(subj))
print(head(names(samp), 30))

skin <- samp[SMTSD == "Skin - Not Sun Exposed (Suprapubic)" & SMAFRZE == "RNASEQ"]
cat("\nRNA-seq samples, suprapubic skin:", nrow(skin), "\n")

skin[, SUBJID := sub("^([^-]+-[^-]+).*$", "\\1", SAMPID)]

meta <- merge(skin, subj, by = "SUBJID")
cat("After joining phenotypes:", nrow(meta), "\n")

meta[, SEX := factor(SEX, levels = c(1, 2), labels = c("Male", "Female"))]

cat("\n--- Sex ---\n");         print(table(meta$SEX))
cat("\n--- Age bracket ---\n"); print(table(meta$AGE))
cat("\n--- THE TABLE: age x sex ---\n")
print(table(meta$AGE, meta$SEX))

cat("\n--- Quality and post-mortem covariates ---\n")
print(summary(meta[, .(SMRIN, SMTSISCH)]))
cat("\nAutolysis score:\n");  print(table(meta$SMATSSCR, useNA = "ifany"))
cat("\nDeath classification (Hardy):\n"); print(table(meta$DTHHRDY, useNA = "ifany"))

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
fwrite(meta, "data/processed/suprapubic_metadata.csv")

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(table(meta$AGE, meta$SEX), "results/tables/age_by_sex.csv")

cat("\nWrote data/processed/suprapubic_metadata.csv and results/tables/age_by_sex.csv\n")
