# R/24_swindell_design.R
# Swindell et al. 2012 (PLoS ONE 7:e33204) compared extreme age groups:
# n = 5 young vs n = 5 old per sex, in sun-protected skin. They reported
# immune-associated transcripts increased with age in women and decreased
# in men (CD4+ T signature +11% in old women, -5.3% in old men).
#
# Our primary analysis models age continuously. This script repeats the
# comparison in HIS design - extreme age groups, within sex - so the
# non-replication cannot be attributed to a difference in design.
#
#   young = brackets 20-29 and 30-39
#   old   = brackets 60-69 and 70-79
#
# Run with: Rscript R/24_swindell_design.R

suppressMessages(library(data.table))

SIGS <- c("TOTAL_immune", "CD4+ T cell", "CD8+ T cell", "Other T cell",
          "B lineage", "Macrophage", "cDC", "Monocyte", "Langerhans cell",
          "Mast cell", "Melanocyte")

S    <- fread("results/tables/signature_scores_50.csv")
meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
keep <- intersect(c("SAMPID","AGE","SEX","DTHHRDY","SMTSISCH","SMRIN"), names(meta))
d <- merge(S, meta[, ..keep], by = "SAMPID", all.x = TRUE)

d[, SEXF  := factor(tolower(trimws(SEX)), levels = c("female","male"))]
d[, HARDY := factor(DTHHRDY)]
d[, BR := as.numeric(substr(AGE, 1, 2))]
d[, GRP := fifelse(BR %in% c(20,30), "young",
            fifelse(BR %in% c(60,70), "old", NA_character_))]
e <- d[!is.na(GRP)]
e[, GRP := factor(GRP, levels = c("young","old"))]

cat("extreme-group sample sizes\n")
print(table(e$GRP, e$SEXF))
cat("\nSwindell had 5 young and 5 old per sex.\n\n")

IN <- "GRPold:SEXFmale"
res <- rbindlist(lapply(SIGS, function(k) {
  dd <- copy(e); dd[, Y := as.numeric(scale(dd[[k]]))]
  m <- lm(Y ~ GRP * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  s <- summary(m)$coefficients; V <- vcov(m); b <- coef(m)
  f  <- b["GRPold"];  sef <- sqrt(V["GRPold","GRPold"])
  mm <- b["GRPold"] + b[IN]
  sem <- sqrt(V["GRPold","GRPold"] + 2*V["GRPold",IN] + V[IN,IN])
  data.table(signature = k, n = length(m$residuals),
             old_minus_young_F = f, lo_F = f-1.96*sef, hi_F = f+1.96*sef,
             old_minus_young_M = mm, lo_M = mm-1.96*sem, hi_M = mm+1.96*sem,
             divergence = f - mm, p_divergence = s[IN, 4])
}))
res[, q := p.adjust(p_divergence, "BH")]

cat(sprintf("%-18s %18s %18s %10s %9s\n",
            "signature", "women old-young", "men old-young", "p(diverge)", "q(BH)"))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%-18s %+6.3f [%+5.2f,%+5.2f] %+6.3f [%+5.2f,%+5.2f] %10.3g %9.3g\n",
              r$signature, r$old_minus_young_F, r$lo_F, r$hi_F,
              r$old_minus_young_M, r$lo_M, r$hi_M,
              r$p_divergence, r$q))
}

cat("\nSwindell's claim: women positive, men negative, for T cells, B cells,\n")
cat("macrophages, dendritic cells and monocytes.\n")
cat("signatures matching that pattern in sign: ",
    res[signature %in% c("CD4+ T cell","CD8+ T cell","Other T cell","B lineage",
                         "Macrophage","cDC","Monocyte") &
        old_minus_young_F > 0 & old_minus_young_M < 0, .N], " of 7\n", sep = "")

fwrite(res, "results/tables/swindell_design.csv")
cat("\nwritten: results/tables/swindell_design.csv\n")
