# ---------------------------------------------------------------------------
# R/38_fig_results_core.R
#
# Core results figures for sun-protected skin.
#
#  R1  age association of every signature, with melanocyte as the internal
#      positive control that shows the design detects real change
#  R2  age slope in women and in men. The pre-specified interaction test is
#      reported once in the subtitle, not per row: it comes from a different
#      model than the subgroup slopes, and it is one result, not eleven
#  R3  replication of Swindell's extreme-group design
#
# Scores are rank-based (singscore); slopes are score units per decade.
#
# Run with: Rscript R/38_fig_results_core.R   (from any directory)
# ---------------------------------------------------------------------------

suppressMessages({ library(data.table); library(ggplot2) })

is_repo <- function(d) dir.exists(file.path(d, ".git")) &&
                       dir.exists(file.path(d, "R")) &&
                       dir.exists(file.path(d, "results", "tables"))
find_root <- function() {
  cand <- normalizePath(getwd(), mustWork = FALSE)
  for (i in 1:6) {
    if (is_repo(cand)) return(cand)
    up <- dirname(cand); if (identical(up, cand)) break; cand <- up
  }
  fb <- path.expand("~/projects/skin-immune-aging")
  if (is_repo(fb)) return(fb)
  stop("could not find the skin-immune-aging repository.\n  working directory: ",
       getwd(), call. = FALSE)
}
ROOT <- find_root(); cat("repository root :", ROOT, "\n")
TAB <- file.path(ROOT, "results", "tables")
FIG <- file.path(ROOT, "results", "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

DARK <- "#0B3D2E"; LIGHT <- "#74C69D"; INK <- "#0B3D2E"; GRID <- "#E3E3E3"
FDR  <- 0.05

IMMUNE <- c("TOTAL_immune", "B lineage", "CD4+ T cell", "CD8+ T cell",
            "Other T cell", "cDC", "Langerhans cell", "Macrophage",
            "Mast cell", "Monocyte", "NK cell")
pretty <- function(x) fifelse(x == "TOTAL_immune", "Total immune",
                       fifelse(x == "TOTAL_structural", "Total structural", x))

# Titles are not wrapped by ggplot, so wrap them to the device width.
# Roughly 6.2 bold title characters and 9.5 subtitle characters per inch.
wrap_at <- function(x, chars) paste(strwrap(x, width = chars), collapse = "\n")
wrap_title <- function(x, w_in) wrap_at(x, floor(w_in * 6.2))
wrap_sub   <- function(x, w_in) wrap_at(x, floor(w_in * 9.5))

W_R1 <- 12; H_R1 <- 6.5
W_R2 <- 11; H_R2 <- 6.8
W_R3 <- 11; H_R3 <- 7.2

theme_res <- function(base = 12) {
  theme_minimal(base_size = base) +
    theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
          panel.background = element_rect(fill = "#FFFFFF", colour = NA),
          panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
          strip.text    = element_text(face = "bold", hjust = 0, size = base,
                                       colour = INK),
          text          = element_text(colour = INK),
          axis.text     = element_text(colour = "#39544A"),
          axis.title.x  = element_text(margin = margin(t = 8)),
          plot.title    = element_text(face = "bold", size = base + 5,
                                       margin = margin(b = 4)),
          plot.subtitle = element_text(size = base, colour = "#39544A",
                                       margin = margin(b = 12), lineheight = 1.25),
          plot.caption  = element_text(size = base - 3, colour = "#5A6B63",
                                       hjust = 0, margin = margin(t = 12),
                                       lineheight = 1.3),
          legend.position = "top", legend.title = element_blank(),
          plot.margin = margin(16, 20, 12, 12))
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, bg = "#FFFFFF")
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         bg = "#FFFFFF")
  cat("wrote ", name, ".png / .pdf\n", sep = "")
}

# ===========================================================================
# R1 -- age association of every signature
# ===========================================================================

A <- fread(file.path(TAB, "all_signature_models_50.csv"))
A[, label := pretty(signature)]
A[, panel := fifelse(signature %in% IMMUNE, "Immune signatures",
                                            "Structural signatures")]
A[, sig := !is.na(q_age) & q_age < FDR]
setorder(A, panel, age_slope)
A[, label := factor(label, levels = label)]

cat("\nsignatures age-associated at FDR <", FDR, ":",
    paste(A[sig == TRUE, label], collapse = ", "), "\n")

r1 <- ggplot(A, aes(age_slope, label)) +
  geom_vline(xintercept = 0, colour = "#9AA39E", linetype = "22",
             linewidth = 0.4) +
  geom_linerange(aes(xmin = age_lo, xmax = age_hi, colour = panel),
                 linewidth = 0.8) +
  geom_point(data = A[sig == FALSE], shape = 21, fill = "#FFFFFF",
             aes(colour = panel), size = 2.9, stroke = 0.9) +
  geom_point(data = A[sig == TRUE], aes(fill = panel), shape = 21,
             colour = INK, size = 3.3, stroke = 0.4) +
  scale_colour_manual(values = c("Immune signatures" = DARK,
                                 "Structural signatures" = LIGHT)) +
  scale_fill_manual(values   = c("Immune signatures" = DARK,
                                 "Structural signatures" = LIGHT)) +
  facet_wrap(~ panel, scales = "free_y", ncol = 2) +
  labs(title    = wrap_title("Cell-type signatures in sun-protected skin change little with chronological age", W_R1),
       subtitle = wrap_sub("651 donors aged 20 to 79.  Solid point: FDR < 0.05.  Open point: confidence interval includes zero.", W_R1),
       x = "Age slope (score units per decade)", y = NULL,
       caption = "Melanocyte signal declines steeply with age in the same model, so the design detects real change where it exists.\nEach point is the estimated change per decade; each line is its 95% confidence interval.") +
  theme_res() + guides(colour = "none")

save_fig(r1, "fig38_R1_age_all_signatures", W_R1, H_R1)

# ===========================================================================
# R2 -- women and men
#
# The dots and intervals come from the subgroup models (script 33), which fit
# the covariates separately within each sex. The pre-specified test of whether
# the slopes differ is the pooled AGE * SEX interaction, which is a DIFFERENT
# model; it is therefore reported once as text rather than annotated per row,
# because the two are not interchangeable (they disagree for Monocyte and cDC).
# ===========================================================================

S <- fread(file.path(TAB, "subgroup_age_slopes.csv"))[site == "protected"]
S <- merge(S, A[, .(outcome = signature, p_inter, q_inter)], by = "outcome")
S[, label := pretty(outcome)]
S[, who := factor(who, levels = c("Women", "Men"))]
S[, `:=`(lo = slope - 1.96 * se, hi = slope + 1.96 * se)]

ordr <- S[who == "Women"][order(slope), label]
S[, label := factor(label, levels = ordr)]

# precision of the sex comparison: the two subgroups are disjoint, so the
# standard error of the difference is the root sum of squares
prec <- merge(S[who == "Women", .(outcome, se_f = se)],
              S[who == "Men",   .(outcome, se_m = se)], by = "outcome")
prec[, half := 1.96 * sqrt(se_f^2 + se_m^2)]
cat("\n95% interval half-width for the female-minus-male slope difference:",
    sprintf("%.3f to %.3f", min(prec$half), max(prec$half)), "\n")

qmin <- min(A$q_inter, na.rm = TRUE)
cat("smallest age-by-sex interaction q across", A[!is.na(q_inter), .N],
    "signatures:", signif(qmin, 3), "\n")

r2 <- ggplot(S, aes(slope, label, colour = who, group = who)) +
  geom_vline(xintercept = 0, colour = "#9AA39E", linetype = "22",
             linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi),
                 position = position_dodge(width = 0.6), linewidth = 0.8) +
  geom_point(aes(fill = who), shape = 21, colour = INK, size = 3.1,
             stroke = 0.4, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c(Women = LIGHT, Men = DARK)) +
  scale_fill_manual(values   = c(Women = LIGHT, Men = DARK)) +
  scale_x_continuous(expand = expansion(mult = 0.06)) +
  labs(title    = wrap_title("Immune signatures age at the same rate in women and in men", W_R2),
       subtitle = wrap_sub(sprintf("Sun-protected skin, 206 women and 445 men. No age-by-sex interaction survives correction across %d signatures (smallest q = %.2f).",
                                   A[!is.na(q_inter), .N], qmin), W_R2),
       x = "Age slope (score units per decade)", y = NULL,
       caption = sprintf("Each point is the estimated change per decade within that group; each line is its 95%% confidence interval.\nThe sex difference in slope is estimated to within about %s %.2f score units per decade for every signature,\nso a difference of the size Swindell reported would have been visible.",
                         "\u00B1", max(prec$half))) +
  theme_res() + guides(colour = "none")

save_fig(r2, "fig38_R2_age_by_sex", W_R2, H_R2)

# ===========================================================================
# R3 -- Swindell extreme-group replication
# ===========================================================================

W <- fread(file.path(TAB, "swindell_design.csv"))
L <- rbind(
  W[, .(signature, who = "Women", est = old_minus_young_F, lo = lo_F, hi = hi_F,
        q = q)],
  W[, .(signature, who = "Men",   est = old_minus_young_M, lo = lo_M, hi = hi_M,
        q = q)])
L[, label := pretty(signature)]
L[, who := factor(who, levels = c("Women", "Men"))]
L[, control := signature == "Melanocyte"]
L[, panel := fifelse(control, "Positive control", "Immune signatures")]
L[, panel := factor(panel, levels = c("Immune signatures", "Positive control"))]

ordr3 <- L[who == "Women"][order(control, est), label]
L[, label := factor(label, levels = ordr3)]

cat("\nSwindell design, divergence between sexes: all q >=",
    signif(min(W$q), 3), "\n")

r3 <- ggplot(L, aes(est, label, colour = who, group = who)) +
  geom_vline(xintercept = 0, colour = "#9AA39E", linetype = "22",
             linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi),
                 position = position_dodge(width = 0.6), linewidth = 0.8) +
  geom_point(aes(fill = who), shape = 21, colour = INK, size = 3.1,
             stroke = 0.4, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c(Women = LIGHT, Men = DARK)) +
  scale_fill_manual(values   = c(Women = LIGHT, Men = DARK)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(expand = expansion(mult = 0.05)) +
  labs(title    = wrap_title("Swindell's sex-divergent inflammaging does not replicate under his own design", W_R3),
       subtitle = wrap_sub("Donors aged 20-39 compared with 60-79, sun-protected skin, 352 donors", W_R3),
       x = "Difference in signature score, older minus younger", y = NULL,
       caption = "Every immune interval includes zero in both sexes, and no signature diverges between them (all q > 0.8).\nThe melanocyte decline is recovered in both sexes, so the design has the power to detect a real difference.") +
  theme_res() +
  theme(strip.text.y = element_text(angle = -90, size = 10),
        plot.margin  = margin(16, 34, 12, 12)) +
  guides(colour = "none")

save_fig(r3, "fig38_R3_swindell_replication", W_R3, H_R3)

cat("\nfigures in ", FIG, "\n", sep = "")
