# R/28_targets.R
# Three questions, all at gene level, on the TPM matrix.
#
#  1. Does CDKN2A survive the Hardy adjustment, step by step? The set-level
#     senescence signal did not. If CDKN2A collapses too, the senescence
#     direction weakens sharply.
#  2. Does CDKN2A differ by sex?
#  3. Do the genes targeted by current senolytic and senomorphic compounds
#     change with age in sun-protected skin? A flat target gene is a
#     substantive negative; a rising one is a concrete link.
#
# Run with: Rscript R/28_targets.R

suppressMessages(library(data.table))
GCT <- "data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"

TARGETS <- list(
  "CDKN2A"   = "p16 - reference marker",
  "CDKN1A"   = "p21 - reference marker",
  "TP53"     = "reference",
  "LMNB1"    = "reference, expected down",
  "BCL2"     = "navitoclax / ABT-737",
  "BCL2L1"   = "Bcl-xL - navitoclax, A1331852",
  "BCL2L2"   = "Bcl-w - navitoclax",
  "MCL1"     = "BH3 family",
  "MDM2"     = "UBX0101, nutlins",
  "FOXO4"    = "FOXO4-DRI",
  "HSP90AA1" = "HSP90 inhibitors",
  "HSP90AB1" = "HSP90 inhibitors",
  "PIK3CD"   = "dasatinib + quercetin",
  "EFNB1"    = "ephrin - dasatinib + quercetin",
  "EFNB3"    = "ephrin - dasatinib + quercetin",
  "SERPINE1" = "PAI-1 - senomorphic",
  "IL6"      = "SASP - senomorphic",
  "IL1B"     = "SASP - senomorphic",
  "NFKB1"    = "SASP - senomorphic",
  "ATP1A1"   = "cardiac glycosides",
  "GLS"      = "glutaminase inhibitors"
)

cat("reading TPM matrix ...\n")
g <- fread(cmd = paste("gunzip -c", shQuote(GCT)), skip = 2, showProgress = FALSE)
sel <- g[Description %in% names(TARGETS)]
samp <- setdiff(names(g), c("Name", "Description"))
sel[, mu := rowMeans(as.matrix(.SD)), .SDcols = samp]
setorder(sel, Description, -mu)
sel <- sel[, .SD[1], by = Description]
E <- log2(as.matrix(sel[, ..samp]) + 1); rownames(E) <- sel$Description
rm(g); gc()
cat("genes found:", nrow(E), "of", length(TARGETS), "\n")
miss <- setdiff(names(TARGETS), rownames(E))
if (length(miss)) cat("not found:", paste(miss, collapse = ", "), "\n")

meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
meta <- meta[match(colnames(E), SAMPID)]
meta[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
meta[, SEXF := factor(tolower(trimws(SEX)), levels = c("female","male"))]
meta[, HARDY := factor(DTHHRDY)]
stopifnot(sum(meta$SEXF == "female") == 206)

## ---- 1. does CDKN2A survive the Hardy adjustment? ---------------------
MODELS <- list(
  "age alone"       = "Y ~ AGE_MID",
  "+ sex"           = "Y ~ AGE_MID + SEXF",
  "+ Hardy"         = "Y ~ AGE_MID + SEXF + HARDY",
  "+ ischemic time" = "Y ~ AGE_MID + SEXF + HARDY + SMTSISCH",
  "+ RIN (full)"    = "Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN"
)
for (k in c("CDKN2A", "MDM2", "LMNB1")) {
  if (!(k %in% rownames(E))) next
  dd <- copy(meta); dd[, Y := E[k, ]]
  cat("\n", strrep("=", 60), "\n", k, " - covariate decomposition\n",
      strrep("=", 60), "\n", sep = "")
  cat(sprintf("%-18s %10s %10s\n", "model", "age/dec", "p"))
  for (nm in names(MODELS)) {
    s <- summary(lm(as.formula(MODELS[[nm]]), data = dd))$coefficients["AGE_MID", ]
    cat(sprintf("%-18s %+10.4f %10.3g\n", nm, s[1] * 10, s[4]))
  }
}

## ---- 2 and 3. the panel, fully adjusted -------------------------------
IN <- "AGE_MID:SEXFmale"
res <- rbindlist(lapply(rownames(E), function(k) {
  dd <- copy(meta); dd[, Y := E[k, ]]
  m0 <- lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  m1 <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  s0 <- summary(m0)$coefficients; s1 <- summary(m1)$coefficients
  data.table(gene = k, target = TARGETS[[k]],
             mean_log2tpm = mean(E[k, ]),
             age = s0["AGE_MID", 1] * 10, p_age = s0["AGE_MID", 4],
             sex = s0["SEXFmale", 1], p_sex = s0["SEXFmale", 4],
             p_int = s1[IN, 4])
}))
res[, q_age := p.adjust(p_age, "BH")]
res[, q_sex := p.adjust(p_sex, "BH")]
setorder(res, p_age)

cat("\n", strrep("=", 92), "\n", sep = "")
cat("fully adjusted: age and sex effects on senotherapeutic target genes\n")
cat(sprintf("%-10s %8s %9s %9s %9s %9s  %s\n",
            "gene", "mean", "age/dec", "q(age)", "sex M-F", "q(sex)", "compound class"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-10s %8.2f %+9.4f %9.3g %+9.4f %9.3g  %s\n",
              r$gene, r$mean_log2tpm, r$age, r$q_age, r$sex, r$q_sex, r$target))
}

fwrite(res, "results/tables/senotherapeutic_targets.csv")
cat("\nwritten: results/tables/senotherapeutic_targets.csv\n")
