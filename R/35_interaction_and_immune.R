# R/35_interaction_and_immune.R
# EXPLORATORY. Two questions raised by the exposed-skin census.
#
#  A. Within each tissue, does each gene's age association survive
#     adjustment for the total immune signature? Immune content rises with
#     age in exposed skin, so genes that are also immune markers may be
#     re-measuring that. NOTE: immune content may be a mediator rather than
#     a confounder, in which case this adjustment removes real signal. The
#     question is separability, not validity.
#
#  B. Does the age slope DIFFER between tissues? Counting significant genes
#     in two differently-sized samples is not a valid comparison. Within the
#     559 paired donors, delta = exposed - protected per donor, and the age
#     coefficient on delta IS the tissue-by-age interaction.
#
# Run with: Rscript R/35_interaction_and_immune.R

suppressMessages({ library(data.table); library(msigdbr) })

PROT <- "data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
EXPO <- "data/raw/gene_tpm_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz"
SETS <- c("SAUL_SEN_MAYO","FRIDMAN_SENESCENCE_UP","REACTOME_CELLULAR_SENESCENCE",
          "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
          "FRIDMAN_SENESCENCE_DN")

m <- msigdbr(species = "Homo sapiens")
sen <- unique(unlist(lapply(SETS, function(s) m$gene_symbol[m$gs_name == s])))
rm(m); gc()
tg  <- fread("results/tables/senotherapeutic_targets_v2.csv")$gene
WANT <- unique(c(sen, tg))
cat("genes to test:", length(WANT), "\n")

shared <- fread("data/processed/shared_genes.tsv")
read_one <- function(path, lab) {
  cat("reading", lab, "...\n")
  g <- fread(cmd = paste("gunzip -c", shQuote(path)), skip = 2,
             showProgress = FALSE)
  g[, stem := sub("\\..*$", "", Name)]
  g <- g[stem %in% shared$gene_id]
  g[, symbol := shared$symbol[match(stem, shared$gene_id)]]
  g <- g[symbol %in% WANT]
  s <- setdiff(names(g), c("Name","Description","stem","symbol"))
  g[, mu := rowMeans(as.matrix(.SD)), .SDcols = s]
  setorder(g, symbol, -mu); g <- g[, .SD[1], by = symbol]
  E <- log2(as.matrix(g[, ..s]) + 1); rownames(E) <- g$symbol
  E
}
Ep <- read_one(PROT, "sun-protected")
Ee <- read_one(EXPO, "sun-exposed")
GEN <- intersect(rownames(Ep), rownames(Ee))
Ep <- Ep[GEN, ]; Ee <- Ee[GEN, ]
cat("genes present in both:", length(GEN), "\n")

sc <- fread("results/tables/skin_both_scores.csv")
meta <- fread("data/processed/skin_both_metadata.csv")
meta <- merge(meta, sc[, .(SAMPID, TOTAL_immune)], by = "SAMPID")
meta[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
meta[, SEXF := factor(ifelse(SEX == 2, "female", "male"),
                      levels = c("female","male"))]
meta[, HARDY := factor(DTHHRDY)]
meta[, IMM := as.numeric(scale(TOTAL_immune))]

## ================================================= A. immune adjustment
partA <- function(E, lab) {
  md <- meta[TISSUE == lab][match(colnames(E), SAMPID)]
  stopifnot(!anyNA(md$SAMPID))
  r <- rbindlist(lapply(GEN, function(k) {
    dd <- copy(md); dd[, Y := E[k, ]]
    a <- summary(lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN,
                    data = dd))$coefficients["AGE_MID", ]
    b <- summary(lm(Y ~ AGE_MID + IMM + SEXF + HARDY + SMTSISCH + SMRIN,
                    data = dd))$coefficients["AGE_MID", ]
    data.table(gene = k, tissue = lab,
               age_raw = a[1]*10, p_raw = a[4],
               age_adj = b[1]*10, p_adj = b[4])
  }))
  r[, q_raw := p.adjust(p_raw, "BH")]
  r[, q_adj := p.adjust(p_adj, "BH")]
  cat(sprintf("\n--- %s skin (n = %d) ---\n", lab, nrow(md)))
  cat("significant before immune adjustment :", r[q_raw < 0.05, .N], "\n")
  cat("significant after                    :", r[q_adj < 0.05, .N], "\n")
  cat("lost on adjustment                   :",
      r[q_raw < 0.05 & q_adj >= 0.05, .N], "\n")
  cat("gained                               :",
      r[q_raw >= 0.05 & q_adj < 0.05, .N], "\n")
  lost <- r[q_raw < 0.05 & q_adj >= 0.05][order(p_raw)]
  if (nrow(lost)) {
    cat("\nfirst 15 genes that lose significance:\n")
    for (i in 1:min(15, nrow(lost)))
      cat(sprintf("   %-12s raw %+6.3f (q %.3g)  adjusted %+6.3f (q %.3g)\n",
                  lost$gene[i], lost$age_raw[i], lost$q_raw[i],
                  lost$age_adj[i], lost$q_adj[i]))
  }
  kept <- r[q_raw < 0.05 & q_adj < 0.05][order(p_raw)]
  cat("\nfirst 15 genes that survive:\n")
  for (i in 1:min(15, nrow(kept)))
    cat(sprintf("   %-12s raw %+6.3f  adjusted %+6.3f (q %.3g)\n",
                kept$gene[i], kept$age_raw[i], kept$age_adj[i], kept$q_adj[i]))
  r
}
cat("\n", strrep("=",76),
    "\nA. age association before and after adjusting for total immune score\n",
    strrep("=",76), "\n", sep = "")
A <- rbind(partA(Ep, "protected"), partA(Ee, "exposed"))
fwrite(A, "results/tables/senescence_immune_adjusted.csv")

## ================================================= B. tissue x age
cat("\n", strrep("=",76),
    "\nB. tissue-by-age interaction, within the 559 paired donors\n",
    "   delta = exposed - protected; the age coefficient is the interaction\n",
    strrep("=",76), "\n", sep = "")

pd <- meta[PAIRED == TRUE]
mp <- pd[TISSUE == "protected"][match(colnames(Ep), SAMPID)]
me <- pd[TISSUE == "exposed"][match(colnames(Ee), SAMPID)]
kp <- !is.na(mp$SAMPID); ke <- !is.na(me$SAMPID)
Pp <- Ep[, kp]; Pe <- Ee[, ke]
mp <- mp[kp]; me <- me[ke]
setkey(mp, SUBJID); setkey(me, SUBJID)
Pp <- Pp[, match(mp$SAMPID, colnames(Ep)[kp])]
Pe <- Pe[, match(me$SAMPID, colnames(Ee)[ke])]
stopifnot(identical(mp$SUBJID, me$SUBJID))
cat("paired donors used:", ncol(Pp), "\n")

DD <- data.table(AGE_MID = me$AGE_MID, SEXF = me$SEXF,
                 d_RIN = me$SMRIN - mp$SMRIN,
                 d_isch = me$SMTSISCH - mp$SMTSISCH)
B <- rbindlist(lapply(GEN, function(k) {
  dd <- copy(DD); dd[, Y := Pe[k, ] - Pp[k, ]]
  s <- summary(lm(Y ~ AGE_MID + SEXF + d_RIN + d_isch,
                  data = dd))$coefficients
  data.table(gene = k, mean_delta = mean(dd$Y),
             inter = s["AGE_MID",1]*10, p = s["AGE_MID",4])
}))
B[, q := p.adjust(p, "BH")]
setorder(B, p)
cat("genes whose age slope differs between tissues (q < 0.05):",
    B[q < 0.05, .N], "of", nrow(B), "\n")
cat("  of these, steeper in exposed:", B[q < 0.05 & inter > 0, .N], "\n")
cat("  steeper in protected        :", B[q < 0.05 & inter < 0, .N], "\n\n")
cat(sprintf("%-12s %12s %12s %10s %10s\n",
            "gene","mean delta","interaction","p","q"))
for (i in 1:min(25, nrow(B))) {
  x <- B[i]
  cat(sprintf("%-12s %+12.3f %+12.4f %10.3g %10.3g\n",
              x$gene, x$mean_delta, x$inter, x$p, x$q))
}
cat("\nkey genes:\n")
for (k in c("CDKN2A","MDM2","CDKN1A","LMNB1","TP53","BCL2","LYN","FYN",
            "PRKAA1","STAT1","C3","CCL5","CCL4","IL15","CSF1")) {
  if (k %in% B$gene) {
    x <- B[gene == k]
    cat(sprintf("   %-10s interaction %+8.4f   p = %-10.3g q = %.3g\n",
                k, x$inter, x$p, x$q))
  }
}
fwrite(B, "results/tables/tissue_age_interaction.csv")
cat("\nwritten: two tables in results/tables/\n")
