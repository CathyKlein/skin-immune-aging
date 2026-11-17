# R/34_senescence_exposed.R
# EXPLORATORY. Senescence genes and senotherapeutic targets in sun-exposed
# skin, for comparison with the sun-protected results of 2026-10-25/27.
#
# Both analyses read the same expression matrix, so they run together.
# Model as pre-specified: log2(TPM+1) ~ age + sex + Hardy + ischemic + RIN
#
# Run with: Rscript R/34_senescence_exposed.R

suppressMessages({ library(data.table); library(msigdbr) })

GCT  <- "data/raw/gene_tpm_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz"
SETS <- c("SAUL_SEN_MAYO","FRIDMAN_SENESCENCE_UP","REACTOME_CELLULAR_SENESCENCE",
          "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
          "FRIDMAN_SENESCENCE_DN")

m <- msigdbr(species = "Homo sapiens")
sen <- unique(unlist(lapply(SETS, function(s) m$gene_symbol[m$gs_name == s])))
rm(m); gc()
cat("senescence-set genes:", length(sen), "\n")

targets <- fread("results/tables/senotherapeutic_targets_v2.csv")
WANT <- unique(c(sen, targets$gene, "CDKN2A","CDKN1A","LMNB1","MDM2","TP53"))

shared <- fread("data/processed/shared_genes.tsv")
cat("reading sun-exposed TPM ...\n")
g <- fread(cmd = paste("gunzip -c", shQuote(GCT)), skip = 2, showProgress = FALSE)
g[, stem := sub("\\..*$", "", Name)]
g <- g[stem %in% shared$gene_id]
g[, symbol := shared$symbol[match(stem, shared$gene_id)]]
g <- g[symbol %in% WANT]
samp <- setdiff(names(g), c("Name","Description","stem","symbol"))
g[, mu := rowMeans(as.matrix(.SD)), .SDcols = samp]
setorder(g, symbol, -mu); g <- g[, .SD[1], by = symbol]
E <- log2(as.matrix(g[, ..samp]) + 1); rownames(E) <- g$symbol
rm(g); gc()
cat("genes:", nrow(E), "   samples:", ncol(E), "\n")

meta <- fread("data/processed/skin_both_metadata.csv")
meta <- meta[TISSUE == "exposed"][match(colnames(E), SAMPID)]
stopifnot(!anyNA(meta$SAMPID))
meta[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
meta[, SEXF := factor(ifelse(SEX == 2, "female", "male"),
                      levels = c("female","male"))]
meta[, HARDY := factor(DTHHRDY)]
cat("sex split:", sum(meta$SEXF == "female"), "F /",
    sum(meta$SEXF == "male"), "M\n")

fit <- function(k) {
  dd <- copy(meta); dd[, Y := E[k, ]]
  s <- summary(lm(Y ~ AGE_MID + SEXF + HARDY + SMTSISCH + SMRIN,
                  data = dd))$coefficients
  data.table(gene = k, mean_log2tpm = mean(E[k, ]),
             age = s["AGE_MID",1]*10, age_se = s["AGE_MID",2]*10,
             p_age = s["AGE_MID",4],
             sex = s["SEXFmale",1], sex_se = s["SEXFmale",2],
             p_sex = s["SEXFmale",4])
}

## ---- 1. the senescence census, exposed skin --------------------------
cen <- rbindlist(lapply(intersect(sen, rownames(E)), fit))
cen[, q := p.adjust(p_age, "BH")]
setorder(cen, p_age)
cat("\n", strrep("=",70), "\nsenescence gene census, SUN-EXPOSED skin\n",
    strrep("=",70), "\n", sep = "")
cat("tested:", nrow(cen), "  q<0.05:", cen[q<0.05,.N],
    "  up:", cen[q<0.05 & age>0,.N], "  down:", cen[q<0.05 & age<0,.N], "\n\n")
cat(sprintf("%-12s %+9s %10s %10s\n","gene","age/dec","p","q"))
for (i in 1:min(20, nrow(cen))) {
  x <- cen[i]
  cat(sprintf("%-12s %+9.4f %10.3g %10.3g\n", x$gene, x$age, x$p_age, x$q))
}
fwrite(cen, "results/tables/senescence_census_exposed.csv")

## ---- 2. the senotherapeutic panel, exposed skin ----------------------
tg <- rbindlist(lapply(intersect(targets$gene, rownames(E)), fit))
tg <- merge(tg, targets[, .(gene, target)], by = "gene")
tg[, q_age := p.adjust(p_age, "BH")]
tg[, q_sex := p.adjust(p_sex, "BH")]
setorder(tg, p_age)
cat("\n", strrep("=",92), "\nsenotherapeutic targets, SUN-EXPOSED skin\n",
    strrep("=",92), "\n", sep = "")
cat("q(age) < 0.05:", tg[q_age<0.05,.N], "of", nrow(tg), "\n\n")
cat(sprintf("%-10s %8s %+9s %10s  %s\n","gene","mean","age/dec","q(age)","class"))
for (i in seq_len(nrow(tg))) {
  x <- tg[i]
  cat(sprintf("%-10s %8.2f %+9.4f %10.3g  %s\n",
              x$gene, x$mean_log2tpm, x$age, x$q_age, x$target))
}
fwrite(tg, "results/tables/senotherapeutic_targets_exposed.csv")

## ---- 3. side by side with sun-protected ------------------------------
pro <- fread("results/tables/senescence_gene_census.csv")
cmp <- merge(pro[, .(gene, age_prot = slope, q_prot = q)],
             cen[, .(gene, age_exp = age, q_exp = q)], by = "gene")
cat("\n", strrep("=",70), "\nprotected vs exposed, senescence genes\n",
    strrep("=",70), "\n", sep = "")
cat("significant in protected only :", cmp[q_prot<0.05 & q_exp>=0.05, .N], "\n")
cat("significant in exposed only   :", cmp[q_prot>=0.05 & q_exp<0.05, .N], "\n")
cat("significant in both           :", cmp[q_prot<0.05 & q_exp<0.05, .N], "\n")
cat("correlation of the two slopes :",
    round(cor(cmp$age_prot, cmp$age_exp, method = "spearman"), 3), "\n")
fwrite(cmp, "results/tables/senescence_protected_vs_exposed.csv")
cat("\nwritten: three tables in results/tables/\n")
