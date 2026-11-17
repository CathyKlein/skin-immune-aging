# ---------------------------------------------------------------------------
# R/42_fig_cell_type_heatmap.R
#
# ONE FIGURE: immune signatures across age brackets in sun-exposed skin,
# 559 matched donors, as a heatmap.
#
# This figure shows the SHAPE of the change. It cannot show how certain each
# cell is: the 70-79 bracket holds 24 donors and is coloured as confidently as
# the 60-69 bracket, which holds 191. The donor counts are shown on figures 39
# and 40, so this figure must be presented alongside them. The final column
# carries the age slope from the model on all 559 donors (* FDR < 0.05), which
# is the quantity to quote. Script 41 carries the evidence; this one carries
# the pattern. They are companions, not alternatives.
#
# Rows are ordered by how fast each population rises relative to immune
# content overall (the contrast tested in script 41).
#
# Run with: Rscript R/42_fig_cell_type_heatmap.R   (from any directory)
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

LOWCOL <- "#DDBEA9"; MIDCOL <- "#FFFFFF"; HIGHCOL <- "#0B3D2E"
INK <- "#0B3D2E"
W <- 11; H <- 6.2
FDR <- 0.05
wrap_at <- function(x, ch) paste(strwrap(x, width = ch), collapse = "\n")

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

fit <- function(y) {
  m <- lm(y ~ AGE_DEC + SEXF + HARDY, data = cbind(E, y = y))
  s <- summary(m)$coefficients["AGE_DEC", ]
  list(b = s[1], p = s[4])
}

S <- rbindlist(lapply(CT, function(c) {
  a <- fit(E[[paste0("z_", c)]])
  r <- fit(E[[paste0("z_", c)]] - E[["z_TOTAL_immune"]])
  data.table(cell = c, slope = a$b, p = a$p, rel = r$b, p_rel = r$p)
}))
S[, `:=`(q = p.adjust(p, "BH"), q_rel = p.adjust(p_rel, "BH"))]
setorder(S, rel)
cat("\nrow order (slowest to fastest, relative to immune content overall):\n")
print(S[, .(cell, slope = round(slope, 3), q = signif(q, 2),
            rel = round(rel, 3), q_rel = signif(q_rel, 2))])

# bracket means of the adjusted score
M <- rbindlist(lapply(CT, function(c) {
  y  <- E[[paste0("z_", c)]]
  ad <- residuals(lm(y ~ HARDY, data = cbind(E, y = y))) + mean(y)
  data.table(cell = c, AGE = E$AGE, v = ad)[, .(v = mean(v), n = .N), by = .(cell, AGE)]
}))
NB <- unique(M[, .(AGE, n)])[order(AGE)]
cat("\ndonors per bracket:\n"); print(NB)

# ---------------------------------------------------------------------------
# assemble: six bracket columns, a spacer, and the model slope
# ---------------------------------------------------------------------------

brackets <- NB$AGE
SLOPECOL <- "Age slope"
lev_x <- c(brackets, " ", SLOPECOL)

HM <- M[, .(cell, x = AGE, v, lab = sprintf("%+.2f", v))]
SL <- S[, .(cell, x = SLOPECOL, v = NA_real_,
            lab = sprintf("%+.2f%s", slope, fifelse(q < FDR, "*", "")))]
HM <- rbind(HM, SL)
HM[, x := factor(x, levels = lev_x)]
HM[, cell := factor(cell, levels = S$cell)]

xlab <- c(as.character(NB$AGE), "", "Age slope\n(SD per decade)")

lim <- max(abs(M$v))
cat(sprintf("\ncolour scale: %+.2f to %+.2f\n", -lim, lim))

p <- ggplot(HM, aes(x, cell)) +
  geom_tile(aes(fill = v), colour = "#FFFFFF", linewidth = 1.1) +
  geom_text(aes(label = lab,
                colour = !is.na(v) & v > 0.55 * lim,
                fontface = fifelse(is.na(v), "bold", "plain")),
            size = 3.5) +
  scale_fill_gradient2(low = LOWCOL, mid = MIDCOL, high = HIGHCOL,
                       midpoint = 0, limits = c(-lim, lim),
                       na.value = "#F7F7F5",
                       name = "Mean signature score (SD)",
                       guide = guide_colourbar(barwidth = 11, barheight = 0.6,
                                               title.position = "top")) +
  scale_colour_manual(values = c(`TRUE` = "#FFFFFF", `FALSE` = INK),
                      guide = "none") +
  scale_x_discrete(labels = xlab, drop = FALSE) +
  labs(title    = wrap_at("T and NK cell signatures climb steadily with age in sun-exposed skin; resident antigen-presenting cells do not",
                          floor(W * 6.2)),
       subtitle = wrap_at("559 donors who contributed both skin sites. Rows are ordered by how fast each population rises relative to immune content overall.",
                          floor(W * 9.5)),
       x = NULL, y = NULL,
       caption = "Cells show the mean signature score for that age bracket, adjusted for manner of death.\nThe last column is the age slope from the model on all 559 donors; * marks FDR < 0.05.") +
  theme_minimal(base_size = 12) +
  theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
        panel.background = element_rect(fill = "#FFFFFF", colour = NA),
        panel.grid     = element_blank(),
        text           = element_text(colour = INK),
        axis.text      = element_text(colour = "#39544A"),
        axis.text.x    = element_text(size = 10.5, lineheight = 1.1),
        axis.text.y    = element_text(size = 11),
        plot.title     = element_text(face = "bold", size = 16, margin = margin(b = 4)),
        plot.subtitle  = element_text(size = 11.5, colour = "#39544A",
                                      margin = margin(b = 12), lineheight = 1.25),
        plot.caption   = element_text(size = 9, colour = "#5A6B63", hjust = 0,
                                      margin = margin(t = 14), lineheight = 1.3),
        legend.position = "top",
        legend.title   = element_text(size = 10, colour = "#39544A"),
        plot.margin    = margin(16, 20, 12, 12))

ggsave(file.path(FIG, "fig42_cell_type_heatmap.png"), p,
       width = W, height = H, dpi = 300, bg = "#FFFFFF")
ggsave(file.path(FIG, "fig42_cell_type_heatmap.pdf"), p,
       width = W, height = H, bg = "#FFFFFF")
cat("\nwrote fig42_cell_type_heatmap.png / .pdf\n")

fwrite(dcast(M, cell ~ AGE, value.var = "v"),
       file.path(TAB, "42_bracket_means_by_cell_type.csv"))
cat("wrote 42_bracket_means_by_cell_type.csv\n")
