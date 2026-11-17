# R/67_papret_balance.R - Amendment 13 (exploratory): papillary/reticular balance.
# Scores (singscore) on GTEx TPM for both tissues; paired tissue x age test as R/61;
# sensitivity analyses; slope figure. Runs on the Mac (TPM files in data/raw).
# Needs results/tables/66_papret_gene_specificity.csv (from R/66 on the VM).
t0 <- Sys.time()
suppressMessages({library(data.table); library(singscore)})
source("R/poster_style.R")
step <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

gs <- fread("results/tables/66_papret_gene_specificity.csv")
SETS <- list(
  pap_filtered   = gs[set == "papillary" & keep == TRUE, symbol],
  ret_filtered   = gs[set == "reticular" & keep == TRUE, symbol],
  pap_green      = gs[set == "papillary" & green == TRUE, symbol],
  ret_green      = gs[set == "reticular" & green == TRUE, symbol],
  pap_noDCN      = setdiff(gs[set == "papillary" & keep == TRUE, symbol], "DCN"))
print(SETS)

shared <- fread("data/processed/shared_genes.tsv")
read_tissue <- function(path) {
  g <- fread(cmd = paste("gunzip -c", shQuote(path)), skip = 2, showProgress = FALSE)
  g[, stem := sub("\\..*$", "", Name)]
  g <- g[stem %in% shared$gene_id]
  g[, symbol := shared$symbol[match(stem, shared$gene_id)]]
  samp <- setdiff(names(g), c("Name", "Description", "stem", "symbol"))
  E <- as.matrix(g[, ..samp]); rownames(E) <- g$symbol; E
}
score <- function(E, tissue) {
  rk <- rankGenes(E)
  out <- data.table(SAMPID = colnames(E), TISSUE = tissue)
  for (k in names(SETS)) out[[k]] <- simpleScore(rk, upSet = intersect(SETS[[k]], rownames(rk)))$TotalScore
  out
}
step("scoring protected ...")
P <- score(read_tissue("data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"), "protected")
step("scoring exposed ...")
X <- score(read_tissue("data/raw/gene_tpm_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz"), "exposed")
S <- rbind(P, X)
S[, `:=`(balance = pap_filtered - ret_filtered,
         balance_green = pap_green - ret_green,
         balance_noDCN = pap_noDCN - ret_filtered)]
pilo <- fread("results/tables/skin_both_scores.csv")[, .(SAMPID, pilo = `Pilosebaceous Unit`)]
meta <- fread("data/processed/skin_both_metadata.csv")[PAIRED == TRUE]
meta[, AGE_MID := { p <- tstrsplit(as.character(AGE), "-", fixed = TRUE); (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2 }]
meta[, SEXF := factor(SEX, levels = c(2, 1), labels = c("female", "male"))]
d <- merge(merge(S, pilo, by = "SAMPID"), meta[, .(SAMPID, SUBJID, AGE, AGE_MID, SEXF, SMRIN, SMTSISCH)], by = "SAMPID")
cat("paired donors:", uniqueN(d$SUBJID), "\n")
fwrite(S, "results/tables/67_papret_scores.csv")

OUT <- c("balance", "pap_filtered", "ret_filtered", "balance_green", "balance_noDCN")
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
dz <- copy(d); for (k in c(OUT, "pilo")) set(dz, j = k, value = z(dz[[k]]))
e <- dz[TISSUE == "exposed"]; p <- dz[TISSUE == "protected"]
setkey(e, SUBJID); setkey(p, SUBJID); ids <- intersect(e$SUBJID, p$SUBJID); e <- e[ids]; p <- p[ids]
base <- data.table(AGE_MID = e$AGE_MID, SEXF = e$SEXF, d_RIN = e$SMRIN - p$SMRIN,
                   d_isch = (e$SMTSISCH - p$SMTSISCH) / 100, d_pilo = e$pilo - p$pilo)
fit <- function(k, f) {
  dd <- cbind(base, y = e[[k]] - p[[k]]); dd <- dd[complete.cases(dd)]
  m <- lm(f, data = dd); ci <- confint(m)["AGE_MID", ] * 10
  data.table(outcome = k, n = nrow(dd), inter10 = coef(m)[["AGE_MID"]] * 10, lo = ci[[1]], hi = ci[[2]],
             p = summary(m)$coefficients["AGE_MID", 4],
             gap_exposed_minus_protected = mean(dd$y))
}
f0 <- y ~ AGE_MID + SEXF + d_RIN + d_isch
res <- rbind(rbindlist(lapply(OUT, fit, f = f0))[, analysis := c("PRIMARY", "papillary alone", "reticular alone",
                                                                 "sens: green lists", "sens: without DCN")],
             fit("balance", update(f0, . ~ . + d_pilo))[, analysis := "S-HF: + pilosebaceous"])
res[, call := fifelse(lo > 0, "gap widens", fifelse(hi < 0, "gap narrows", "no difference"))]
options(width = 200)
cat("\n--- papillary/reticular balance: tissue x age interaction (SD per decade) ---\n")
print(res[, .(analysis, outcome, n, inter10 = round(inter10, 3), lo = round(lo, 3), hi = round(hi, 3),
              p = signif(p, 2), gap = round(gap_exposed_minus_protected, 2), call)])
fwrite(res, "results/tables/67_papret_interaction.csv")

## ---- slope figure (descriptive, unadjusted means) -------------------------
d[, bz := z(balance)]
d[, Site := factor(ifelse(TISSUE == "exposed", "Sun-exposed", "Protected"), levels = c("Protected", "Sun-exposed"))]
s <- d[, .(mean = mean(bz), se = sd(bz) / sqrt(.N), n = .N), by = .(AGE, Site)]
s[, `:=`(lo = mean - 1.96 * se, hi = mean + 1.96 * se)]; setorder(s, AGE)
cat("\n--- balance by age bracket and site ---\n"); print(s)
GREY <- "#5E6873"; dodge <- position_dodge(width = 0.25)
nlab <- s[Site == "Protected", .(AGE, lab = paste0("n = ", n))]
g <- ggplot(s, aes(AGE, mean, colour = Site, group = Site)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "#C9CDD1") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.9, position = dodge) +
  geom_line(linewidth = 1.1, position = dodge) + geom_point(size = 3.4, position = dodge) +
  geom_text(data = s[AGE == max(AGE)], aes(label = Site), hjust = -0.25, size = 3.6,
            family = FONT, fontface = "bold", position = dodge, show.legend = FALSE) +
  geom_text(data = nlab, aes(x = AGE, y = -Inf, label = lab), inherit.aes = FALSE,
            vjust = -0.6, size = 2.8, colour = GREY, family = FONT) +
  scale_colour_manual(values = COL_TISSUE) +
  scale_x_discrete(expand = expansion(add = c(0.4, 1.2))) +
  labs(x = "Age (years)", y = "Papillary − reticular score (SD)",
       title = "Papillary/reticular fibroblast balance with age",
       subtitle = "Same 559 donors at both sites · mean ± 95% CI per age bracket",
       caption = paste0("Solé-Boldo et al. 2020 consensus genes, filtered for fibroblast specificity in the HSCA atlas: papillary ",
                        length(SETS$pap_filtered), ", reticular ", length(SETS$ret_filtered),
                        " genes.\nUnadjusted means; adjusted paired test in results/tables/67_papret_interaction.csv.")) +
  theme_poster(12) +
  theme(legend.position = "none", panel.grid.major.x = element_blank(),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.caption = element_text(colour = GREY, size = 8.5, hjust = 0))
print(g)
ggsave("results/figures/D3_papret_balance.pdf", g, width = 6.5, height = 4.8, device = cairo_pdf)
ggsave("results/figures/D3_papret_balance.png", g, width = 6.5, height = 4.8, dpi = 300)
step("done")
