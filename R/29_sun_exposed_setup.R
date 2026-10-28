# R/29_sun_exposed_setup.R
# Build the metadata table for both skin tissues and establish how many
# donors contributed each one, which decides whether the photoexposure
# comparison can be paired within donor.
#
# Run with: Rscript R/29_sun_exposed_setup.R

suppressMessages(library(data.table))

PROT <- "Skin - Not Sun Exposed (Suprapubic)"
EXPO <- "Skin - Sun Exposed (Lower leg)"

a <- fread("data/raw/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt", sep = "\t")
p <- fread("data/raw/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt", sep = "\t")

cat("subject phenotype columns:", paste(names(p), collapse = ", "), "\n")
cat("SEX values in phenotype file:\n"); print(table(p$SEX, useNA = "ifany"))
cat("\n")

sk <- a[SMTSD %in% c(PROT, EXPO) & SMAFRZE == "RNASEQ"]
# SAMPID looks like GTEX-1117F-3226-SM-5N9CT; the donor is the first two fields
parts <- tstrsplit(sk$SAMPID, "-", fixed = TRUE)
sk[, SUBJID := paste(parts[[1]], parts[[2]], sep = "-")]

cat("example SAMPID -> SUBJID:\n")
print(head(sk[, .(SAMPID, SUBJID)], 3))

print(table(sk$SMTSD))
ex <- unique(sk[SMTSD == EXPO,  SUBJID])
pr <- unique(sk[SMTSD == PROT,  SUBJID])
both <- intersect(ex, pr)
cat("\ndonors, sun exposed :", length(ex), "\n")
cat("donors, protected   :", length(pr), "\n")
cat("donors with BOTH    :", length(both), "\n")
dup <- sk[, .N, by = .(SUBJID, SMTSD)][N > 1]
cat("donor-tissue pairs with >1 sample:", nrow(dup), "\n")
if (nrow(dup)) print(head(dup))

## ---- join phenotypes -------------------------------------------------
stopifnot(all(c("SUBJID", "SEX", "AGE") %in% names(p)))
m <- merge(sk, p, by = "SUBJID", all.x = TRUE)
cat("\nunmatched donors after phenotype join:", sum(is.na(m$SEX)), "\n")
m[, TISSUE := fifelse(SMTSD == EXPO, "exposed", "protected")]
m[, PAIRED := SUBJID %in% both]

cat("\nsamples by tissue and paired status\n")
print(table(m$TISSUE, m$PAIRED))

cat("\nage bracket by tissue, paired donors only\n")
print(table(m[PAIRED == TRUE, AGE], m[PAIRED == TRUE, TISSUE]))

keep <- intersect(c("SAMPID","SUBJID","TISSUE","PAIRED","SMTSD","AGE","SEX",
                    "DTHHRDY","SMTSISCH","SMRIN","SMEXNCRT","SMRRNART",
                    "SMDPMPRT","SMMAPRT","SM3PBMD","SMGNSDTC"), names(m))
out <- m[, ..keep]
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
fwrite(out, "data/processed/skin_both_metadata.csv")
cat("\nwritten: data/processed/skin_both_metadata.csv  (", nrow(out), "rows )\n")
