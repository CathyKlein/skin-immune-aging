# R/25_senescence.R
# EXPLORATORY. Gene sets and de-confounding rule fixed in Amendment 7,
# committed before this script was run.
#
# Scores five MSigDB senescence sets against the 651 bulk samples, each in
# three versions: all genes; immune-overlapping genes removed; all
# marker-overlapping genes removed. Reports the correlation with the total
# immune signature before any model is interpreted.
#
# Run with: Rscript R/25_senescence.R

suppressMessages({
  if (!requireNamespace("singscore", quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install("singscore", ask = FALSE, update = FALSE)
  }
  library(data.table); library(msigdbr); library(singscore)
})

GCT <- "data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"

SETS <- c("SAUL_SEN_MAYO",
          "FRIDMAN_SENESCENCE_UP",
          "REACTOME_CELLULAR_SENESCENCE",
          "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
          "FRIDMAN_SENESCENCE_DN")

IMMUNE_SETS <- c("TOTAL_immune", "CD4+ T cell", "CD8+ T cell", "Other T cell",
                 "NK cell", "B lineage", "Monocyte", "Macrophage", "cDC",
                 "Langerhans cell", "Mast cell")

## ---- gene sets --------------------------------------------------------
m <- msigdbr(species = "Homo sapiens")
gs <- lapply(SETS, function(s) unique(m$gene_symbol[m$gs_name == s]))
names(gs) <- SETS
rm(m); gc()
for (s in SETS) cat(sprintf("%-58s %4d\n", s, length(gs[[s]])))
stopifnot(all(lengths(gs) > 0))

## ---- expression, restricted to the analysis gene set ------------------
shared <- fread("data/processed/shared_genes.tsv")
cat("\nreading TPM matrix (slow) ...\n")
g <- fread(cmd = paste("gunzip -c", shQuote(GCT)), skip = 2, showProgress = FALSE)
g[, stem := sub("\\..*$", "", Name)]
g <- g[stem %in% shared$gene_id]
g[, symbol := shared$symbol[match(stem, shared$gene_id)]]
samp <- setdiff(names(g), c("Name", "Description", "stem", "symbol"))
E <- as.matrix(g[, ..samp]); rownames(E) <- g$symbol
rm(g); gc()
cat("expression matrix:", nrow(E), "x", ncol(E), "\n")

## ---- immune marker genes ---------------------------------------------
mk <- fread("results/tables/marker_sets_50.csv")
mk[, set := sub("^TOTAL_", "TOTAL_", set)]
imm_genes <- unique(mk[set %in% c("TOTAL_immune", setdiff(IMMUNE_SETS, "TOTAL_immune")),
                       symbol])
all_genes <- unique(mk$symbol)
cat("immune marker genes:", length(imm_genes),
    "  all marker genes:", length(all_genes), "\n\n")

## ---- score ------------------------------------------------------------
rk <- rankGenes(E)
score <- function(genes) {
  ids <- intersect(genes, rownames(E))
  if (length(ids) < 5) return(NULL)
  simpleScore(rk, upSet = ids)$TotalScore
}

S <- data.table(SAMPID = colnames(E))
info <- list()
for (s in SETS) {
  full <- gs[[s]]
  noi  <- setdiff(full, imm_genes)
  nom  <- setdiff(full, all_genes)
  S[[paste0(s, "__full")]]   <- score(full)
  S[[paste0(s, "__no_imm")]] <- score(noi)
  S[[paste0(s, "__no_mk")]]  <- score(nom)
  info[[s]] <- data.table(set = s,
      n_set = length(full),
      n_mapped = length(intersect(full, rownames(E))),
      n_immune_overlap = length(intersect(full, imm_genes)),
      n_after_immune = length(intersect(noi, rownames(E))),
      n_after_marker = length(intersect(nom, rownames(E))))
}
print(rbindlist(info))

# TPM-based total immune score, for the comparability check in Amendment 7
S[["TPM_TOTAL_immune"]] <- score(mk[set == "TOTAL_immune", symbol])

## ---- comparability and circularity checks -----------------------------
prev <- fread("results/tables/signature_scores_50.csv")
S <- merge(S, prev[, .(SAMPID, counts_TOTAL_immune = TOTAL_immune)],
           by = "SAMPID", sort = FALSE)
cat("\nTPM vs counts total immune score, Spearman: ",
    round(cor(S$TPM_TOTAL_immune, S$counts_TOTAL_immune, method = "spearman"), 3),
    "\n", sep = "")

cat("\ncorrelation of each senescence score with total immune (counts basis)\n")
for (s in SETS) for (v in c("full", "no_imm", "no_mk")) {
  k <- paste0(s, "__", v)
  if (!is.null(S[[k]]))
    cat(sprintf("  %-58s %-7s %+6.3f\n", s, v,
        cor(S[[k]], S$counts_TOTAL_immune, method = "spearman")))
}

## ---- models ------------------------------------------------------------
meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
keep <- intersect(c("SAMPID","AGE","SEX","DTHHRDY","SMTSISCH","SMRIN"), names(meta))
d <- merge(S, meta[, ..keep], by = "SAMPID", all.x = TRUE)
d[, AGE_MID := {
  p <- tstrsplit(as.character(AGE), "-", fixed = TRUE)
  (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2
}]
d[, SEXF := factor(tolower(trimws(SEX)), levels = c("female","male"))]
d[, HARDY := factor(DTHHRDY)]
stopifnot(sum(d$SEXF == "female") == 206, sum(d$SEXF == "male") == 445)

IN <- "AGE_MID:SEXFmale"
cols <- grep("__", names(d), value = TRUE)
res <- rbindlist(lapply(cols, function(k) {
  dd <- copy(d); dd[, Y := as.numeric(scale(dd[[k]]))]
  m1 <- lm(Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  m0 <- lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  s0 <- summary(m0)$coefficients; s1 <- summary(m1)$coefficients
  data.table(score = k,
             age = s0["AGE_MID",1]*10,
             lo = (s0["AGE_MID",1]-1.96*s0["AGE_MID",2])*10,
             hi = (s0["AGE_MID",1]+1.96*s0["AGE_MID",2])*10,
             p_age = s0["AGE_MID",4],
             sex = s0["SEXFmale",1], p_sex = s0["SEXFmale",4],
             p_int = s1[IN,4])
}))
res[, variant := sub("^.*__", "", score)]
res[, set := sub("__.*$", "", score)]
res[, q_age := NA_real_]
for (v in unique(res$variant))
  res[variant == v, q_age := p.adjust(p_age, "BH")]

setorder(res, variant, p_age)
cat("\n--- AGE effect (SD per decade) ---\n")
cat(sprintf("%-58s %-7s %+8s %16s %10s %9s\n",
            "set", "variant", "age", "95% CI", "p", "q(BH)"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-58s %-7s %+8.3f [%+6.3f,%+6.3f] %10.3g %9.3g\n",
              r$set, r$variant, r$age, r$lo, r$hi, r$p_age, r$q_age))
}

cat("\n--- SEX and interaction ---\n")
cat(sprintf("%-58s %-7s %+8s %10s %10s\n", "set","variant","sex M-F","p(sex)","p(int)"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-58s %-7s %+8.3f %10.3g %10.3g\n",
              r$set, r$variant, r$sex, r$p_sex, r$p_int))
}

fwrite(res, "results/tables/senescence_models.csv")
fwrite(S,   "results/tables/senescence_scores.csv")
cat("\nwritten: results/tables/senescence_models.csv\n")
