# R/79_pbmc_evaluate.R - Amendment 15 readouts (run on the Mac after copying the 78_ tables).
# 1. Agreement with held-out marker genes (Spearman rho with summed TPM), PBMC vs HSCA (R/73).
# 2. Paired tissue x age interaction (R/61 model), 3 groups x 3 methods, BH within these 9 tests.
suppressMessages(library(data.table)); options(width = 200)
source("R/heldout_genes.R")
GROUPS <- c("T/NK lymphocyte", "Myeloid", "B lineage")
METH <- c(music = "MuSiC", bisque = "Bisque", bayesprism = "BayesPrism")
FILES <- CJ(m = names(METH), t = c("protected", "exposed"))[, path := sprintf("results/tables/78_pbmc_%s_%s_props.csv", m, t)]
FILES <- FILES[file.exists(path)]
cat("PBMC runs found:", nrow(FILES), "of 6\n"); print(FILES)

## ---- 1. marker-gene agreement ---------------------------------------------
shared <- fread("data/processed/shared_genes.tsv")
ids <- shared[symbol %in% c(unlist(HELDOUT[GROUPS]), "S100A8", "S100A9"), .(gene_id, symbol)]
read_markers <- function(path) {
  g <- fread(cmd = paste("gunzip -c", shQuote(path)), skip = 2, showProgress = FALSE)
  g[, stem := sub("\\..*$", "", Name)]; g <- g[stem %in% ids$gene_id]
  g[, symbol := ids$symbol[match(stem, ids$gene_id)]]
  samp <- setdiff(names(g), c("Name", "Description", "stem", "symbol"))
  E <- as.matrix(g[, ..samp]); rownames(E) <- g$symbol; E
}
TPM <- list(protected = read_markers("data/raw/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"),
            exposed   = read_markers("data/raw/gene_tpm_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz"))
rho_pb <- rbindlist(lapply(seq_len(nrow(FILES)), function(k) {
  P <- fread(FILES$path[k]); E <- TPM[[FILES$t[k]]]; P <- P[SAMPID %in% colnames(E)]
  rbindlist(lapply(GROUPS, function(g) data.table(
    method = METH[[FILES$m[k]]], site = FILES$t[k], group = g, n = nrow(P),
    rho = suppressWarnings(cor(P[[g]], colSums(E[HELDOUT[[g]], P$SAMPID, drop = FALSE]), method = "spearman")))))
}))
rho_hs <- fread("results/tables/73_validation_both_sites.csv")[group %in% GROUPS, .(method, site, group, rho_HSCA = rho)]
cmp <- merge(rho_pb[, .(method, site, group, rho_PBMC = rho)], rho_hs, by = c("method", "site", "group"), all.x = TRUE)
cmp[, call := fcase(rho_PBMC >= 0.5 & rho_HSCA < 0.5, "PBMC only",
                    rho_PBMC >= 0.5 & rho_HSCA >= 0.5, "both",
                    rho_PBMC < 0.5 & rho_HSCA >= 0.5, "HSCA only",
                    default = "neither")]
cat("\n--- agreement with held-out marker genes (Spearman rho) ---\n")
print(cmp[, .(method, site, group, rho_PBMC = round(rho_PBMC, 2), rho_HSCA = round(rho_HSCA, 2), call)][order(group, method, site)])
fwrite(cmp, "results/tables/79_pbmc_vs_hsca_rho.csv")

## ---- addendum: are the PBMC estimates following skin compartments? -------
HS <- c(protected = "results/tables/58_bayesprism_props.csv", exposed = "results/tables/58b_bayesprism_lowerleg_props.csv")
chk <- rbindlist(lapply(seq_len(nrow(FILES)), function(k) {
  P <- fread(FILES$path[k]); t <- FILES$t[k]; E <- TPM[[t]]
  H <- fread(HS[[t]])[, .(SAMPID, epi = `Interfollicular Epidermis`, fib = Fibroblast)]
  d <- merge(P, H, by = "SAMPID"); d <- d[SAMPID %in% colnames(E)]
  s100 <- colSums(E[c("S100A8", "S100A9"), d$SAMPID, drop = FALSE])
  rbindlist(lapply(GROUPS, function(g) {
    own <- colSums(E[HELDOUT[[g]], d$SAMPID, drop = FALSE])
    sp <- function(y) suppressWarnings(cor(d[[g]], y, method = "spearman"))
    data.table(method = METH[[FILES$m[k]]], site = t, group = g, rho_own_markers = sp(own),
               rho_HSCA_epidermis = sp(d$epi), rho_HSCA_fibroblast = sp(d$fib), rho_S100A8_A9 = sp(s100))
  }))
}))
chk[, epidermis_driven := pmax(abs(rho_HSCA_epidermis), abs(rho_S100A8_A9)) > rho_own_markers]
cat("\n--- addendum: PBMC estimates vs skin compartments (Spearman rho) ---\n")
print(chk[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)][order(group, method, site)])
fwrite(chk, "results/tables/79_pbmc_skin_compartment_check.csv")

## ---- 2. paired tissue x age interaction ----------------------------------
meta <- fread("data/processed/skin_both_metadata.csv")[PAIRED == TRUE]
meta[, AGE_MID := { p <- tstrsplit(as.character(AGE), "-", fixed = TRUE); (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2 }]
meta[, SEXF := factor(SEX, levels = c(2, 1), labels = c("female", "male"))]
paired_test <- function(d, outcomes) {          # identical to R/61
  for (k in outcomes) { v <- d[[k]]; s <- sd(v, na.rm = TRUE)
    set(d, j = k, value = if (is.finite(s) && s > 0) (v - mean(v, na.rm = TRUE)) / s else NA_real_) }
  e <- d[TISSUE == "exposed"]; p <- d[TISSUE == "protected"]
  setkey(e, SUBJID); setkey(p, SUBJID); ids <- intersect(e$SUBJID, p$SUBJID); e <- e[ids]; p <- p[ids]
  base <- data.table(AGE_MID = e$AGE_MID, SEXF = e$SEXF, d_RIN = e$SMRIN - p$SMRIN, d_isch = (e$SMTSISCH - p$SMTSISCH) / 100)
  rbindlist(lapply(outcomes, function(k) {
    y <- e[[k]] - p[[k]]; if (all(is.na(y))) return(data.table(outcome = k, n = 0))
    dd <- cbind(base, y = y)[complete.cases(cbind(base, y))]
    m <- lm(y ~ AGE_MID + SEXF + d_RIN + d_isch, data = dd); ci <- confint(m)["AGE_MID", ] * 10
    data.table(outcome = k, n = nrow(dd), interaction10 = unname(coef(m)["AGE_MID"]) * 10,
               lo = ci[[1]], hi = ci[[2]], p = summary(m)$coefficients["AGE_MID", 4])
  }))
}
both <- FILES[, .N, by = m][N == 2, m]
res <- rbindlist(lapply(both, function(mm) {
  P <- rbind(fread(FILES[m == mm & t == "protected", path])[, TISSUE := "protected"],
             fread(FILES[m == mm & t == "exposed", path])[, TISSUE := "exposed"])
  d <- merge(P, meta[, .(SAMPID, SUBJID, AGE_MID, SEXF, SMRIN, SMTSISCH)], by = "SAMPID")
  paired_test(d, GROUPS)[, method := METH[[mm]]]
}))
res[, q := p.adjust(p, "BH")][, reference := "PBMC"]
hs <- fread("results/tables/62_interaction_fdr.csv")[outcome %in% GROUPS & method == "BayesPrism",
        .(outcome, n, interaction10, lo, hi, p, q, method, reference = "HSCA")]
out <- rbind(res, hs, fill = TRUE)
cat("\n--- tissue x age interaction (SD per 10 years); PBMC q within 9 tests, HSCA q within 49 ---\n")
print(out[, .(reference, method, outcome, n, inter10 = round(interaction10, 3), lo = round(lo, 3), hi = round(hi, 3),
              p = signif(p, 2), q = signif(q, 2))][order(outcome, reference, method)])
fwrite(out, "results/tables/79_pbmc_interaction.csv")
cat("\nwritten: results/tables/79_pbmc_vs_hsca_rho.csv, 79_pbmc_interaction.csv\n")
