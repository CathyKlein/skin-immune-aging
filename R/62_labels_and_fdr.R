# R/62_labels_and_fdr.R - Amendment 12 (exploratory)
# 1. Support labels per cell type (suprapubic, R/59 output), separating
#    "change" from "stable":
#      measurable method = Spearman rho >= 0.50 with held-out check genes
#      Supported: change (up/down) - >= 2 measurable methods, all with CI
#                                    excluding 0 in the same direction
#      Supported: stable          - >= 2 measurable methods, all CIs include 0
#      Mixed                      - >= 2 measurable methods, otherwise
#      Weak                       - 1 measurable method, or best rho 0.30-0.50
#      Not measurable             - best rho < 0.30
# 2. Benjamini-Hochberg q-values for the tissue x age interaction (R/61),
#    across all outcomes and methods together (one family).
suppressMessages(library(data.table)); options(width = 200)

r <- fread("results/tables/59_method_comparison.csv")
r[, ci := fifelse(is.na(lo), NA_character_, fifelse(hi < 0, "down", fifelse(lo > 0, "up", "stable")))]
lab <- r[, {
  m <- !is.na(rho) & rho >= 0.50
  cis <- ci[m]; best <- suppressWarnings(max(rho, na.rm = TRUE))
  lbl <- if (sum(m) >= 2 && all(cis == "down")) "Supported: change (down)"
    else if (sum(m) >= 2 && all(cis == "up")) "Supported: change (up)"
    else if (sum(m) >= 2 && all(cis == "stable")) "Supported: stable"
    else if (sum(m) >= 2) "Mixed"
    else if (sum(m) == 1 || (is.finite(best) && best >= 0.30)) "Weak"
    else "Not measurable"
  list(label = lbl, measurable_in = paste(method[m], collapse = ", "),
       best_rho = round(best, 2), slopes = paste(sprintf("%s %+.2f", method, slope10), collapse = "; "))
}, by = group]
cat("--- suprapubic: support per cell type ---\n")
print(lab[order(label, group)])
fwrite(lab, "results/tables/62_support_labels_suprapubic.csv")

x <- fread("results/tables/61_tissue_age_interaction.csv")[!is.na(p)]
x[, q := p.adjust(p, method = "BH")]
x[, call_fdr := fifelse(q >= 0.05, "not significant after FDR",
                 fifelse(interaction10 > 0, "gap widens", "gap narrows"))]
cat("\n--- tissue x age interaction with FDR (", nrow(x), " tests) ---\n", sep = "")
print(x[order(q), .(outcome, method, inter10 = round(interaction10, 3), lo = round(lo, 3), hi = round(hi, 3),
                    p = signif(p, 2), q = signif(q, 2), call_fdr)])
fwrite(x, "results/tables/62_interaction_fdr.csv")
cat("\nwritten: results/tables/62_support_labels_suprapubic.csv, 62_interaction_fdr.csv\n")
