# R/22_gene_level_control.R
# Gene-level positive control, and a direct test of two literature claims.
#
# The signature scores produced a null for every immune outcome. This script
# asks whether individual genes with documented age trends in skin behave as
# expected in these same 651 samples. If they do, the immune null is a
# property of the biology. If nothing moves, the pipeline is insensitive.
#
# Model as pre-specified: log2(TPM+1) ~ AGE_MID * SEX + Hardy + ischemic
# time + RIN.
#
# Run with: Rscript R/22_gene_level_control.R

suppressMessages(library(data.table))

GCT <- "data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"

GENES <- list(
  "TYR"    = "melanocyte - expect decline",
  "DCT"    = "melanocyte - expect decline",
  "PMEL"   = "melanocyte - expect decline",
  "MLANA"  = "melanocyte - expect decline",
  "COL1A1" = "dermal collagen - literature says decline",
  "COL1A2" = "dermal collagen - literature says decline",
  "COL3A1" = "dermal collagen - literature says decline",
  "ELN"    = "elastin - literature says decline",
  "CDKN2A" = "p16, senescence - expect increase",
  "CDKN1A" = "p21, senescence - expect increase",
  "LMNB1"  = "lamin B1 - expect decrease with senescence",
  "PTPRC"  = "pan-leukocyte - flat in the signature analysis",
  "CD3E"   = "T cell - flat in the signature analysis",
  "CD68"   = "macrophage - flat in the signature analysis",
  "CD207"  = "Langerhans - flat in the signature analysis",
  "TPSAB1" = "mast cell",
  "ACTB"   = "housekeeping - expect flat",
  "GAPDH"  = "housekeeping - expect flat"
)

cat("reading TPM matrix (slow) ...\n")
g <- fread(cmd = paste("gunzip -c", shQuote(GCT)), skip = 2, showProgress = FALSE)
cat("gct:", nrow(g), "x", ncol(g), "\n")
stopifnot(all(c("Name", "Description") %in% names(g)))

sel <- g[Description %in% names(GENES)]
# a symbol can appear on more than one row; keep the most expressed
samp <- setdiff(names(g), c("Name", "Description"))
sel[, mu := rowMeans(as.matrix(.SD)), .SDcols = samp]
setorder(sel, Description, -mu)
sel <- sel[, .SD[1], by = Description]
cat("genes found:", nrow(sel), "of", length(GENES), "\n")
missing <- setdiff(names(GENES), sel$Description)
if (length(missing)) cat("not found:", paste(missing, collapse = ", "), "\n")

E <- as.matrix(sel[, ..samp])
rownames(E) <- sel$Description
E <- log2(E + 1)
rm(g); gc()

meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
meta <- meta[match(colnames(E), SAMPID)]
stopifnot(!anyNA(meta$SAMPID), identical(meta$SAMPID, colnames(E)))

meta[, AGE_MID := {
  p <- tstrsplit(as.character(AGE), "-", fixed = TRUE)
  (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2
}]
meta[, SEXF := factor(tolower(trimws(SEX)), levels = c("female", "male"))]
meta[, HARDY := factor(DTHHRDY)]
stopifnot(sum(meta$SEXF == "female") == 206, sum(meta$SEXF == "male") == 445)
cat("samples:", ncol(E), "\n\n")

IN <- "AGE_MID:SEXFmale"
res <- rbindlist(lapply(rownames(E), function(k) {
  d <- copy(meta); d[, Y := E[k, ]]
  m1 <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = d)
  m0 <- lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN, data = d)
  s0 <- summary(m0)$coefficients; s1 <- summary(m1)$coefficients
  data.table(gene = k, expectation = GENES[[k]],
             mean_log2tpm = mean(E[k, ]),
             age_per_decade = s0["AGE_MID", 1] * 10,
             se = s0["AGE_MID", 2] * 10,
             p_age = s0["AGE_MID", 4],
             rin = s0["SMRIN", 1],
             p_inter = s1[IN, 4])
}))
res[, q_age := p.adjust(p_age, "BH")]
setorder(res, p_age)

cat(sprintf("%-8s %9s %9s %10s %9s %9s %9s\n",
            "gene", "mean", "age/dec", "p(age)", "q(BH)", "RIN", "p(int)"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-8s %9.2f %+9.4f %10.3g %9.3g %+9.4f %9.3g\n",
              r$gene, r$mean_log2tpm, r$age_per_decade,
              r$p_age, r$q_age, r$rin, r$p_inter))
}

cat("\nexpectations\n")
for (i in seq_len(nrow(res)))
  cat(sprintf("  %-8s %s\n", res$gene[i], res$expectation[i]))

fwrite(res, "results/tables/gene_level_control.csv")
cat("\nwritten: results/tables/gene_level_control.csv\n")
