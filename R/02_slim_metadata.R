# 02_slim_metadata.R
# Reduces the full GTEx metadata to the columns this project uses.

library(data.table)

meta <- fread("data/processed/suprapubic_metadata.csv")
cat("Full table:", nrow(meta), "rows x", ncol(meta), "columns\n")

keep <- c("SAMPID", "SUBJID", "SEX", "AGE", "DTHHRDY",
          "SMTSD", "SMAFRZE", "SMRIN", "SMTSISCH", "SMATSSCR",
          "SMCENTER", "SMGEBTCH")

missing <- setdiff(keep, names(meta))
if (length(missing)) cat("NOT FOUND:", paste(missing, collapse = ", "), "\n")

slim <- meta[, intersect(keep, names(meta)), with = FALSE]
cat("Slim table:", nrow(slim), "rows x", ncol(slim), "columns\n\n")

print(head(slim))

cat("\n--- Design: age x sex ---\n")
print(table(slim$AGE, slim$SEX))

fwrite(slim, "data/processed/suprapubic_slim.csv")
cat("\nWrote data/processed/suprapubic_slim.csv\n")
