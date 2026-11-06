# R/61_tissue_age_interaction.R - Amendment 12 (exploratory)
# Paired design of Amendment 8 (R/32) applied to deconvolution estimates:
#   per donor: delta = estimate(exposed) - estimate(protected)
#   delta ~ AGE_MID + SEXF + d_RIN + d_ischemic
# AGE_MID term = tissue x age interaction (SD per 10 years).
suppressMessages(library(data.table))
meta <- fread("data/processed/skin_both_metadata.csv")[PAIRED == TRUE]
meta[, AGE_MID := { p <- tstrsplit(as.character(AGE), "-", fixed = TRUE); (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2 }]
meta[, SEXF := factor(SEX, levels = c(2, 1), labels = c("female", "male"))]
cat("paired donors in metadata:", uniqueN(meta$SUBJID), "\n")

FILES <- list(
  MuSiC      = c(protected = "results/tables/56_music_heldout_props.csv",  exposed = "results/tables/60_music_lowerleg_props.csv"),
  Bisque     = c(protected = "results/tables/57_bisque_heldout_props.csv", exposed = "results/tables/60_bisque_lowerleg_props.csv"),
  BayesPrism = c(protected = "results/tables/58_bayesprism_props.csv",     exposed = "results/tables/58b_bayesprism_lowerleg_props.csv"))
FILES <- FILES[sapply(FILES, function(f) all(file.exists(f)))]
cat("methods with both tissues:", paste(names(FILES), collapse = ", "), "\n")

paired_test <- function(d, outcomes) {
  for (k in outcomes) { v <- d[[k]]; s <- sd(v, na.rm = TRUE)
    set(d, j = k, value = if (is.finite(s) && s > 0) (v - mean(v, na.rm = TRUE)) / s else NA_real_) }
  e <- d[TISSUE == "exposed"]; p <- d[TISSUE == "protected"]
  setkey(e, SUBJID); setkey(p, SUBJID); ids <- intersect(e$SUBJID, p$SUBJID)
  e <- e[ids]; p <- p[ids]
  base <- data.table(AGE_MID = e$AGE_MID, SEXF = e$SEXF,
                     d_RIN = e$SMRIN - p$SMRIN, d_isch = (e$SMTSISCH - p$SMTSISCH) / 100)
  rbindlist(lapply(outcomes, function(k) {
    y <- e[[k]] - p[[k]]
    if (all(is.na(y))) return(data.table(outcome = k, n = 0))
    dd <- cbind(base, y = y)[complete.cases(cbind(base, y))]
    m <- lm(y ~ AGE_MID + SEXF + d_RIN + d_isch, data = dd)
    ci <- confint(m)["AGE_MID", ] * 10
    data.table(outcome = k, n = nrow(dd), interaction10 = unname(coef(m)["AGE_MID"]) * 10,
               lo = ci[[1]], hi = ci[[2]], p = summary(m)$coefficients["AGE_MID", 4])
  }))
}

KEY <- c("Interfollicular Epidermis", "Fibroblast", "Melanocyte")
res <- rbindlist(lapply(names(FILES), function(meth) {
  P <- rbind(fread(FILES[[meth]][["protected"]])[, TISSUE := "protected"],
             fread(FILES[[meth]][["exposed"]])[, TISSUE := "exposed"])
  P[, `log(epidermis/fibroblast)` := log((`Interfollicular Epidermis` + 1e-4) / (Fibroblast + 1e-4))]
  d <- merge(P, meta[, .(SAMPID, SUBJID, AGE_MID, SEXF, SMRIN, SMTSISCH)], by = "SAMPID")
  paired_test(d, setdiff(names(P), c("SAMPID", "TISSUE")))[, method := meth]
}), fill = TRUE)

S <- fread("results/tables/skin_both_scores.csv")
sig_outs <- intersect(c(KEY, "TOTAL_immune"), names(S))
ds <- merge(S[, c("SAMPID", "TISSUE", sig_outs), with = FALSE],
            meta[, .(SAMPID, SUBJID, AGE_MID, SEXF, SMRIN, SMTSISCH)], by = "SAMPID")
res <- rbind(res, paired_test(ds, sig_outs)[, method := "Signature score"], fill = TRUE)
res[, call := fifelse(is.na(lo), "-", fifelse(lo > 0, "gap widens", fifelse(hi < 0, "gap narrows", "no difference")))]

options(width = 200)
cat("\n--- tissue x age interaction, key outcomes (SD per 10 years) ---\n")
print(res[outcome %in% c(KEY, "log(epidermis/fibroblast)", "TOTAL_immune"),
          .(outcome, method, n, inter10 = round(interaction10, 3), lo = round(lo, 3), hi = round(hi, 3),
            p = signif(p, 2), call)][order(outcome, method)])
cat("\n--- all other cell types ---\n")
print(res[!outcome %in% c(KEY, "log(epidermis/fibroblast)", "TOTAL_immune"),
          .(outcome, method, inter10 = round(interaction10, 3), lo = round(lo, 3), hi = round(hi, 3),
            p = signif(p, 2), call)][order(outcome, method)])
fwrite(res, "results/tables/61_tissue_age_interaction.csv")
cat("\nwritten: results/tables/61_tissue_age_interaction.csv\n")
