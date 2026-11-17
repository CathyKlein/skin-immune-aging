# ---------------------------------------------------------------------------
# R/41_fig_which_cells_drive.R
#
# ONE FIGURE + ONE TABLE: which immune populations account for the age-related
# rise in immune signal in sun-exposed skin (559 matched donors).
#
# The figure shows each score minus the total immune score, regressed on age:
#          whether a population rises FASTER than immune content overall.
#          It is a relative statement, which is what "drives" means
#          here: the eleven scores correlate at a median r of 0.60 (and the
#          four T/NK scores at 0.85 to 0.96), so comparing eleven marginal
#          slopes and taking the largest would not be a test.
#
# Adjusted for manner of death and sex. Scores z-scored within this sample.
#
# Run with: Rscript R/41_fig_which_cells_drive.R   (from any directory)
# ---------------------------------------------------------------------------

suppressMessages({ library(data.table); library(ggplot2) })

is_repo <- function(d) dir.exists(file.path(d, ".git")) &&
                       dir.exists(file.path(d, "R")) &&
                       dir.exists(file.path(d, "results", "tables"))
find_root <- function() {
  cand <- normalizePath(getwd(), mustWork = FALSE)
  for (i in 1:6) { if (is_repo(cand)) return(cand)
    up <- dirname(cand); if (identical(up, cand)) break; cand <- up }
  fb <- path.expand("~/projects/skin-immune-aging")
  if (is_repo(fb)) return(fb)
  stop("could not find the skin-immune-aging repository.\n  working directory: ",
       getwd(), call. = FALSE)
}
ROOT <- find_root(); cat("repository root :", ROOT, "\n")
TAB <- file.path(ROOT, "results", "tables")
FIG <- file.path(ROOT, "results", "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

FAST <- "#0B3D2E"; SAME <- "#74C69D"; SLOW <- "#BFD9CA"
INK <- "#0B3D2E"; GRID <- "#E8E8E8"
W <- 11; H <- 6.2
FDR <- 0.05
wrap_at <- function(x, ch) paste(strwrap(x, width = ch), collapse = "\n")
fmt_p <- function(x) ifelse(x < 1e-4, "< 1e-04",
                     ifelse(x < 1e-3, format(x, digits = 1, scientific = TRUE),
                            formatC(x, format = "f", digits = 3)))

CT <- c("CD8+ T cell", "CD4+ T cell", "Other T cell", "NK cell", "B lineage",
        "Macrophage", "Monocyte", "cDC", "Langerhans cell", "Mast cell")

# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------

d <- fread(file.path(TAB, "skin_both_scores.csv"))
E <- d[TISSUE == "exposed" & PAIRED == TRUE]
stopifnot(nrow(E) == uniqueN(E$SUBJID))
E[, AGE_DEC := AGE_MID / 10]
E[, HARDY := factor(DTHHRDY)]
E[, SEXF  := factor(fifelse(SEX == 2, "Women", "Men"), levels = c("Women", "Men"))]
for (c in c(CT, "TOTAL_immune")) set(E, j = paste0("z_", c), value = scale(E[[c]])[, 1])
cat("matched exposed donors:", nrow(E), "\n")

# how much do these scores share?
Z <- as.matrix(E[, paste0("z_", CT), with = FALSE])
R <- cor(Z); offd <- R[upper.tri(R)]
cat(sprintf("median |r| between cell-type scores: %.2f  (range %.2f to %.2f)\n",
            median(abs(offd)), min(offd), max(offd)))

slope_of <- function(y, data) {
  m <- lm(y ~ AGE_DEC + SEXF + HARDY, data = cbind(data, y = y))
  co <- summary(m)$coefficients["AGE_DEC", ]; ci <- confint(m)["AGE_DEC", ]
  list(b = co[1], lo = ci[1], hi = ci[2], p = co[4])
}

# -- Panel A: marginal age slope -------------------------------------------
A <- rbindlist(lapply(c(CT, "TOTAL_immune"), function(c) {
  s <- slope_of(E[[paste0("z_", c)]], E)
  data.table(cell = c, b = s$b, lo = s$lo, hi = s$hi, p = s$p)
}))
A[cell != "TOTAL_immune", q := p.adjust(p, "BH")]
TOT <- A[cell == "TOTAL_immune"]
cat(sprintf("\ntotal immune slope: %+.3f SD per decade\n", TOT$b))

# -- Panel B: relative to total immune content ------------------------------
B <- rbindlist(lapply(CT, function(c) {
  s <- slope_of(E[[paste0("z_", c)]] - E[["z_TOTAL_immune"]], E)
  data.table(cell = c, b = s$b, lo = s$lo, hi = s$hi, p = s$p)
}))
B[, q := p.adjust(p, "BH")]
B[, verdict := fifelse(q < FDR & b > 0, "Rises faster than immune content overall",
                fifelse(q < FDR & b < 0, "Rises more slowly than immune content overall",
                        "Tracks immune content overall"))]
B[, verdict := factor(verdict, levels = c(
  "Rises faster than immune content overall",
  "Tracks immune content overall",
  "Rises more slowly than immune content overall"))]
cat("\nrelative to overall immune content:\n")
print(B[order(-b), .(cell, b = round(b, 3), q = signif(q, 2), verdict)])

# shared ordering, strongest relative increase at the top
ordc <- B[order(b), cell]
A <- A[cell != "TOTAL_immune"]
A <- merge(A, B[, .(cell, verdict)], by = "cell")
A[, cell := factor(cell, levels = ordc)]
B[, cell := factor(cell, levels = ordc)]

# ---------------------------------------------------------------------------
# table
# ---------------------------------------------------------------------------

TBL <- merge(A[, .(cell, slope = b, slope_lo = lo, slope_hi = hi, q_slope = q)],
             B[, .(cell, rel = b, rel_lo = lo, rel_hi = hi, q_rel = q, verdict)],
             by = "cell")
setorder(TBL, -rel)
TBL[, `Age slope (95% CI)` := sprintf("%+.2f (%+.2f to %+.2f)", slope, slope_lo, slope_hi)]
TBL[, `Relative to total immune (95% CI)` := sprintf("%+.2f (%+.2f to %+.2f)", rel, rel_lo, rel_hi)]
OUT <- TBL[, .(`Cell population` = cell,
               `Age slope (95% CI)`,
               `q` = sapply(q_slope, fmt_p),
               `Relative to total immune (95% CI)`,
               `q ` = sapply(q_rel, fmt_p),
               `Interpretation` = verdict)]
cat("\n", strrep("=", 118), "\n", sep = "")
print(OUT, nrows = 20, class = FALSE)
cat(strrep("=", 118), "\n", sep = "")
fwrite(OUT, file.path(TAB, "41_cell_types_driving.csv"))
fwrite(TBL, file.path(TAB, "41_cell_types_driving_full.csv"))
cat("tables written to", TAB, "\n")

# ---------------------------------------------------------------------------
# figure
# ---------------------------------------------------------------------------

p <- ggplot(B, aes(b, cell, colour = verdict)) +
  geom_vline(xintercept = 0, linetype = "22", colour = "#9AA39E",
             linewidth = 0.45) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 1) +
  geom_point(aes(fill = verdict), shape = 21, colour = INK, size = 3.6,
             stroke = 0.4) +
  scale_colour_manual(values = c(FAST, SAME, SLOW), drop = FALSE) +
  scale_fill_manual(values   = c(FAST, SAME, SLOW), drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  labs(title    = wrap_at("T and NK cells account for the age-related rise in immune signal in sun-exposed skin",
                          floor(W * 6.2)),
       subtitle = wrap_at("Populations rising faster or more slowly than immune content overall. 559 donors who contributed both skin sites.",
                          floor(W * 9.5)),
       x = expression("Difference from the overall immune age slope (SD per decade)"),
       y = NULL,
       caption = sprintf("Each score minus the total immune score, regressed on age: positive means the population rises faster than immune content\noverall, which itself rises by %+.2f SD per decade. The four T and NK scores correlate at r = 0.85 to 0.96.\nAdjusted for manner of death and sex; FDR across the ten populations.", TOT$b)) +
  theme_minimal(base_size = 12) +
  theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
        panel.background = element_rect(fill = "#FFFFFF", colour = NA),
        panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
        text          = element_text(colour = INK),
        axis.text     = element_text(colour = "#39544A"),
        axis.text.y   = element_text(size = 11.5),
        axis.title.x  = element_text(margin = margin(t = 8)),
        plot.title    = element_text(face = "bold", size = 17, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 12, colour = "#39544A",
                                     margin = margin(b = 14), lineheight = 1.25),
        plot.caption  = element_text(size = 9, colour = "#5A6B63", hjust = 0,
                                     margin = margin(t = 14), lineheight = 1.3),
        legend.position = "top", legend.title = element_blank(),
        plot.margin   = margin(16, 20, 12, 12)) +
  guides(colour = "none",
         fill = guide_legend(nrow = 1, override.aes = list(size = 3.6)))

ggsave(file.path(FIG, "fig41_which_cells_drive.png"), p,
       width = W, height = H, dpi = 300, bg = "#FFFFFF")
ggsave(file.path(FIG, "fig41_which_cells_drive.pdf"), p,
       width = W, height = H, bg = "#FFFFFF")
cat("\nwrote fig41_which_cells_drive.png / .pdf\n")
