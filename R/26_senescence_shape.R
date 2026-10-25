# R/26_senescence_shape.R
# Two questions raised by the Amendment 7 result:
#   1. Is the flat set-level result an artefact of modelling age linearly?
#      Tested with age as a 6-level factor against the linear model, which
#      uses all 651 samples rather than discarding the middle brackets.
#   2. How many genes in each senescence set actually move with age?
#      A census, not a selection: every gene in the union of the five sets
#      is tested and BH-corrected together.
#
# Run with: Rscript R/26_senescence_shape.R

suppressMessages({ library(data.table); library(msigdbr) })

GCT <- "data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
SETS <- c("SAUL_SEN_MAYO","FRIDMAN_SENESCENCE_UP","REACTOME_CELLULAR_SENESCENCE",
          "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
          "FRIDMAN_SENESCENCE_DN")

m <- msigdbr(species = "Homo sapiens")
gs <- lapply(SETS, function(s) unique(m$gene_symbol[m$gs_name == s]))
names(gs) <- SETS
rm(m); gc()
universe <- unique(unlist(gs))
cat("genes across the five sets:", length(universe), "\n")

shared <- fread("data/processed/shared_genes.tsv")
cat("reading TPM matrix ...\n")
g <- fread(cmd = paste("gunzip -c", shQuote(GCT)), skip = 2, showProgress = FALSE)
g[, stem := sub("\\..*$", "", Name)]
g <- g[stem %in% shared$gene_id]
g[, symbol := shared$symbol[match(stem, shared$gene_id)]]
g <- g[symbol %in% c(universe, "CDKN2A", "CDKN1A", "LMNB1")]
samp <- setdiff(names(g), c("Name","Description","stem","symbol"))
E <- log2(as.matrix(g[, ..samp]) + 1); rownames(E) <- g$symbol
rm(g); gc()
cat("genes tested:", nrow(E), "\n")

meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
meta <- meta[match(colnames(E), SAMPID)]
meta[, AGE_MID := {
  p <- tstrsplit(as.character(AGE), "-", fixed = TRUE)
  (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2
}]
meta[, SEXF := factor(tolower(trimws(SEX)), levels = c("female","male"))]
meta[, HARDY := factor(DTHHRDY)]
meta[, AGEF  := factor(AGE)]
stopifnot(sum(meta$SEXF == "female") == 206)

## ---- 1. is the age relationship linear? -------------------------------
cat("\n--- linear vs factor age ---\n")
S <- fread("results/tables/senescence_scores.csv")
S <- S[match(meta$SAMPID, SAMPID)]
targets <- c(grep("__full$", names(S), value = TRUE))
check <- function(y, lab) {
  d <- copy(meta); d[, Y := as.numeric(scale(y))]
  m0 <- lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN, data = d)
  m1 <- lm(Y ~ AGEF    + SEXF + HARDY + SMTSISCH + SMRIN, data = d)
  a <- anova(m0, m1)
  cat(sprintf("%-58s F = %5.2f  p = %.3g\n", lab, a$F[2], a$`Pr(>F)`[2]))
  mu <- tapply(d$Y, d$AGEF, mean)
  cat("    bracket means: ",
      paste(sprintf("%s %+0.2f", names(mu), mu), collapse = "  "), "\n")
}
for (t in targets) check(S[[t]], sub("__full$", "", t))
check(E["CDKN2A", ], "CDKN2A (gene)")

## ---- 2. gene census ----------------------------------------------------
cat("\n--- how many genes in each set move with age ---\n")
res <- rbindlist(lapply(rownames(E), function(k) {
  d <- copy(meta); d[, Y := E[k, ]]
  s <- summary(lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN, data = d))$coefficients
  data.table(gene = k, slope = s["AGE_MID",1]*10, p = s["AGE_MID",4])
}))
res[, q := p.adjust(p, "BH")]

for (s in SETS) {
  r <- res[gene %in% gs[[s]]]
  cat(sprintf("%-58s tested %3d   up %2d   down %2d  (q<0.05)\n",
              s, nrow(r), r[q < 0.05 & slope > 0, .N], r[q < 0.05 & slope < 0, .N]))
}

cat("\ntop 15 senescence-set genes by age association\n")
setorder(res, p)
for (i in 1:15) {
  r <- res[i]
  cat(sprintf("  %-12s %+8.4f  p = %-10.3g q = %.3g\n", r$gene, r$slope, r$p, r$q))
}

fwrite(res, "results/tables/senescence_gene_census.csv")
cat("\nwritten: results/tables/senescence_gene_census.csv\n")
