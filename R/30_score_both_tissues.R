# R/30_score_both_tissues.R
# Score both skin tissues with the Amendment 5 marker sets and the
# Amendment 7 senescence sets, for the paired comparison of Amendment 8.
#
# Scores are rank-based and computed within each sample, so the two tissues
# are scored on the same ruler without any cross-tissue normalisation.
# Gene identity between the two expression files is verified; the script
# stops if it differs, because scoring over different gene universes would
# produce differences that look biological and are not.
#
# Run with: Rscript R/30_score_both_tissues.R

t0 <- Sys.time()
suppressMessages({
  library(data.table); library(singscore); library(msigdbr)
})
step <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(
  difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

PROT <- "data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
EXPO <- "data/raw/gene_tpm_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz"
GENES_OF_INTEREST <- c("CDKN2A", "MDM2", "LMNB1", "CDKN1A", "TP53")

shared <- fread("data/processed/shared_genes.tsv")
mk <- fread("results/tables/marker_sets_50.csv")
cat("marker sets:", uniqueN(mk$set), "   genes:", nrow(mk), "\n")

SEN <- c("SAUL_SEN_MAYO", "FRIDMAN_SENESCENCE_UP",
         "REACTOME_CELLULAR_SENESCENCE",
         "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
         "FRIDMAN_SENESCENCE_DN")
m <- msigdbr(species = "Homo sapiens")
sen <- lapply(SEN, function(s) unique(m$gene_symbol[m$gs_name == s]))
names(sen) <- SEN
rm(m); gc()
stopifnot(all(lengths(sen) > 0))

read_tissue <- function(path, label) {
  step("reading ", label, " ...")
  g <- fread(cmd = paste("gunzip -c", shQuote(path)), skip = 2,
             showProgress = FALSE)
  g[, stem := sub("\\..*$", "", Name)]
  g <- g[stem %in% shared$gene_id]
  g[, symbol := shared$symbol[match(stem, shared$gene_id)]]
  setorder(g, stem)
  samp <- setdiff(names(g), c("Name", "Description", "stem", "symbol"))
  E <- as.matrix(g[, ..samp])
  rownames(E) <- g$symbol
  list(E = E, stems = g$stem, n = length(samp))
}

A <- read_tissue(PROT, "sun-protected")
B <- read_tissue(EXPO, "sun-exposed")
cat("protected:", nrow(A$E), "x", A$n, "   exposed:", nrow(B$E), "x", B$n, "\n")

## ---- the verification that matters -----------------------------------
stopifnot(identical(A$stems, B$stems))
stopifnot(identical(rownames(A$E), rownames(B$E)))
cat("gene identifiers identical across both files: TRUE\n")
if (A$n != 651) cat("NOTE: protected sample count is", A$n, "not 651\n")
if (B$n != 754) cat("NOTE: exposed sample count is", B$n, "not 754\n")

## ---- score -------------------------------------------------------------
score_one <- function(E, label) {
  step("scoring ", label, " ...")
  rk <- rankGenes(E)
  out <- data.table(SAMPID = colnames(E))
  for (k in unique(mk$set)) {
    ids <- intersect(mk[set == k, symbol], rownames(E))
    out[[k]] <- simpleScore(rk, upSet = ids)$TotalScore
  }
  for (s in SEN) {
    ids <- intersect(sen[[s]], rownames(E))
    out[[paste0(s, "__full")]] <- simpleScore(rk, upSet = ids)$TotalScore
  }
  for (gg in GENES_OF_INTEREST) {
    out[[paste0("gene_", gg)]] <-
      if (gg %in% rownames(E)) log2(E[gg, ] + 1) else NA_real_
  }
  out[, TISSUE := label][]
}

S <- rbind(score_one(A$E, "protected"), score_one(B$E, "exposed"))
rm(A, B); gc()

## ---- join metadata -----------------------------------------------------
meta <- fread("data/processed/skin_both_metadata.csv")
d <- merge(S, meta, by = c("SAMPID", "TISSUE"), all.x = TRUE)
stopifnot(nrow(d) == nrow(S))
cat("\nunmatched after metadata join:", sum(is.na(d$SUBJID)), "\n")

# SEX is 1/2 in the GTEx phenotype file; verify against the known split
d[, SEXF := factor(ifelse(SEX == 2, "female", "male"),
                   levels = c("female", "male"))]
chk <- d[TISSUE == "protected", .N, by = SEXF][order(SEXF)]
print(chk)
stopifnot(chk[SEXF == "female", N] == 206, chk[SEXF == "male", N] == 445)
cat("sex coding verified against the 206 / 445 split\n")

d[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
print(table(d$TISSUE, d$PAIRED))

fwrite(d, "results/tables/skin_both_scores.csv")
cat("\nwritten: results/tables/skin_both_scores.csv  (", nrow(d), "rows )\n")
step("done")
