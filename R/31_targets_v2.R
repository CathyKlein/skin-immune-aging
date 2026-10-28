# R/31_targets_v2.R
# Senolytic and senomorphic target genes, full panel.
#
# Compound classes taken from two recent reviews rather than from recall:
#   Haykal et al., GeroScience 2026 (Kirkland group) - dermatology-specific
#   Thau et al., Ageing Res Rev 2025 (Iske group) - senescence in skin
#
# This supersedes R/28_targets.R. The earlier 21 genes are re-tested here
# inside the full panel so that Benjamini-Hochberg covers every gene tested,
# rather than correcting twice over overlapping sets.
#
# Model as pre-specified: log2(TPM+1) ~ age * sex + Hardy + ischemic + RIN
#
# Run with: Rscript R/31_targets_v2.R

suppressMessages(library(data.table))
GCT <- "data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"

PANEL <- list(
  # --- BH3 / anti-apoptotic: navitoclax, ABT-737, fisetin, quercetin
  "BCL2"     = "BCL-2 family (navitoclax, ABT-737, fisetin)",
  "BCL2L1"   = "BCL-2 family (navitoclax, A1331852)",
  "BCL2L2"   = "BCL-2 family (navitoclax; BCL-W, skin-specific)",
  "MCL1"     = "BCL-2 family",
  "BAX"      = "BCL-2 family (pro-apoptotic)",
  # --- Src / ephrin: dasatinib
  "SRC"      = "Src kinases (dasatinib)",
  "LYN"      = "Src kinases (dasatinib)",
  "FYN"      = "Src kinases (dasatinib)",
  "EPHA2"    = "ephrin receptor (dasatinib)",
  "EFNB1"    = "ephrin (dasatinib)",
  "EFNB3"    = "ephrin (dasatinib)",
  # --- PI3K / AKT / mTOR: quercetin, fisetin, rapamycin
  "PIK3CA"   = "PI3K/AKT (quercetin, fisetin)",
  "PIK3CD"   = "PI3K/AKT (quercetin, fisetin)",
  "AKT1"     = "PI3K/AKT",
  "MTOR"     = "mTOR (rapamycin)",
  "RPTOR"    = "mTORC1 (rapamycin)",
  "RICTOR"   = "mTORC2",
  "RPS6KB1"  = "mTOR effector (rapamycin)",
  "EIF4EBP1" = "mTOR effector (rapamycin)",
  # --- AMPK: metformin
  "PRKAA1"   = "AMPK (metformin)",
  "PRKAA2"   = "AMPK (metformin)",
  # --- JAK / STAT: ruxolitinib and related
  "JAK1"     = "JAK/STAT (JAK inhibitors)",
  "JAK2"     = "JAK/STAT (JAK inhibitors)",
  "STAT1"    = "JAK/STAT",
  "STAT3"    = "JAK/STAT (JAK inhibitors)",
  # --- p53 axis: FOXO4-DRI, UBX0101
  "FOXO4"    = "FOXO4-p53 (FOXO4-DRI)",
  "MDM2"     = "FOXO4-p53 (UBX0101, nutlins)",
  "TP53"     = "p53 axis",
  # --- chaperone, ion pump, metabolism
  "HSP90AA1" = "HSP90 inhibitors",
  "HSP90AB1" = "HSP90 inhibitors",
  "ATP1A1"   = "cardiac glycosides",
  "GLS"      = "glutaminase inhibitors",
  "SIRT1"    = "sirtuin (resveratrol)",
  # --- SASP suppression: senomorphics
  "NFKB1"    = "NF-kB (senomorphic)",
  "RELA"     = "NF-kB (senomorphic)",
  "MAPK14"   = "p38 MAPK (senomorphic)",
  "IL1A"     = "SASP (senomorphic)",
  "IL1B"     = "SASP (senomorphic)",
  "IL6"      = "SASP (senomorphic)",
  "CXCL8"    = "SASP (senomorphic)",
  "SERPINE1" = "SASP, PAI-1 (senomorphic)",
  "MMP1"     = "SASP, matrix (senomorphic)",
  "MMP3"     = "SASP, matrix (senomorphic)",
  # --- reference markers
  "CDKN2A"   = "reference marker (p16)",
  "CDKN1A"   = "reference marker (p21)",
  "LMNB1"    = "reference marker (lamin B1)"
)

cat("panel size:", length(PANEL), "genes\n")
cat("reading TPM matrix ...\n")
g <- fread(cmd = paste("gunzip -c", shQuote(GCT)), skip = 2, showProgress = FALSE)
sel <- g[Description %in% names(PANEL)]
samp <- setdiff(names(g), c("Name", "Description"))
sel[, mu := rowMeans(as.matrix(.SD)), .SDcols = samp]
setorder(sel, Description, -mu)
sel <- sel[, .SD[1], by = Description]
E <- log2(as.matrix(sel[, ..samp]) + 1); rownames(E) <- sel$Description
rm(g); gc()
cat("found:", nrow(E), "of", length(PANEL), "\n")
miss <- setdiff(names(PANEL), rownames(E))
if (length(miss)) cat("not found:", paste(miss, collapse = ", "), "\n")

meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
meta <- meta[match(colnames(E), SAMPID)]
meta[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
meta[, SEXF := factor(tolower(trimws(SEX)), levels = c("female", "male"))]
meta[, HARDY := factor(DTHHRDY)]
stopifnot(sum(meta$SEXF == "female") == 206, sum(meta$SEXF == "male") == 445)

IN <- "AGE_MID:SEXFmale"
res <- rbindlist(lapply(rownames(E), function(k) {
  dd <- copy(meta); dd[, Y := E[k, ]]
  m0 <- lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  m1 <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  s0 <- summary(m0)$coefficients; s1 <- summary(m1)$coefficients
  data.table(gene = k, target = PANEL[[k]],
             mean_log2tpm = mean(E[k, ]),
             age = s0["AGE_MID", 1] * 10, age_se = s0["AGE_MID", 2] * 10,
             p_age = s0["AGE_MID", 4],
             sex = s0["SEXFmale", 1], sex_se = s0["SEXFmale", 2],
             p_sex = s0["SEXFmale", 4], p_int = s1[IN, 4])
}))
res[, q_age := p.adjust(p_age, "BH")]
res[, q_sex := p.adjust(p_sex, "BH")]
setorder(res, p_age)

cat("\n", strrep("=", 100), "\n", sep = "")
cat(sprintf("%-10s %8s %9s %9s %9s %9s  %s\n",
            "gene", "mean", "age/dec", "q(age)", "sex M-F", "q(sex)", "class"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-10s %8.2f %+9.4f %9.3g %+9.4f %9.3g  %s\n",
              r$gene, r$mean_log2tpm, r$age, r$q_age, r$sex, r$q_sex, r$target))
}
cat("\ngenes with q(age) < 0.05:", res[q_age < 0.05, .N], "of", nrow(res), "\n")
cat("genes with q(sex) < 0.05:", res[q_sex < 0.05, .N], "of", nrow(res), "\n")

fwrite(res, "results/tables/senotherapeutic_targets_v2.csv")
cat("\nwritten: results/tables/senotherapeutic_targets_v2.csv\n")
