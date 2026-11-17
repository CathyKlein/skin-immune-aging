# ---------------------------------------------------------------------------
# R/40_fig_inflammaging_matched_by_sex.R
#
# ONE FIGURE: companion to script 39, split by sex.
#
# The slopes are +0.10 (women) and +0.13 (men) SD per decade. The age-by-sex
# interaction is +0.011, 95% CI -0.125 to +0.147, p = 0.88: the same slope
# measured with different precision, not a sex difference. The interaction is
# the statistic that answers the question; the two within-sex p values do not.
#
# Adjusted for manner of death only. Scores are z-scored across the whole
# matched sample so the two panels share one scale.
#
# Colours match script 38: women light green, men dark green, throughout.
#
# Run with: Rscript R/40_fig_inflammaging_matched_by_sex.R   (from anywhere)
# ---------------------------------------------------------------------------

suppressMessages({ library(data.table); library(ggplot2) })

# bracket-level p values are 10 uncorrected contrasts on small cells;
# set FALSE to show the panels without them
SHOW_BRACKET_P <- TRUE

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

WOMEN <- "#74C69D"; MEN <- "#0B3D2E"
INK <- "#0B3D2E"; GRID <- "#E8E8E8"
W <- 12; H <- 7
wrap_at <- function(x, ch) paste(strwrap(x, width = ch), collapse = "\n")
fmt_p <- function(x) ifelse(is.na(x), "",
                     ifelse(x < 1e-3, format(x, digits = 1, scientific = TRUE),
                            formatC(x, format = "f", digits = 3)))

# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------

d <- fread(file.path(TAB, "skin_both_scores.csv"))
E <- d[TISSUE == "exposed" & PAIRED == TRUE]
stopifnot(nrow(E) == uniqueN(E$SUBJID))
E[, AGE_DEC := AGE_MID / 10]
E[, HARDY := factor(DTHHRDY)]
E[, SEXF  := factor(fifelse(SEX == 2, "Women", "Men"), levels = c("Women", "Men"))]
E[, Y := scale(TOTAL_immune)[, 1]]
print(E[, .N, by = SEXF])

# -- the question: do the slopes differ? ------------------------------------
mi <- lm(Y ~ AGE_DEC * SEXF + HARDY, data = E)
itm <- grep("^AGE_DEC:SEXF", names(coef(mi)), value = TRUE)
ico <- summary(mi)$coefficients[itm, ]
ici <- confint(mi)[itm, ]
cat(sprintf("\nage-by-sex interaction: %+.3f  95%% CI [%+.3f, %+.3f]  p = %.3g\n",
            ico[1], ici[1], ici[2], ico[4]))

# -- within-sex slopes, for the panels --------------------------------------
SL <- rbindlist(lapply(c("Women", "Men"), function(s) {
  dd <- E[SEXF == s]
  m <- lm(Y ~ AGE_DEC + HARDY, data = dd)
  co <- summary(m)$coefficients["AGE_DEC", ]; ci <- confint(m)["AGE_DEC", ]
  data.table(SEXF = s, n = nrow(dd), slope = co[1], lo = ci[1], hi = ci[2],
             p = co[4])
}))
SL[, SEXF := factor(SEXF, levels = c("Women", "Men"))]
cat("\nwithin-sex slopes:\n"); print(SL)
fwrite(SL, file.path(TAB, "40_matched_exposed_slopes_by_sex.csv"))

# -- each bracket against the youngest, within sex --------------------------
ref <- sort(unique(E$AGE))[1]
CON <- rbindlist(lapply(c("Women", "Men"), function(s) {
  dd <- copy(E[SEXF == s])
  dd[, AGEF := relevel(factor(AGE), ref = ref)]
  bm <- summary(lm(Y ~ AGEF + HARDY, data = dd))$coefficients
  rows <- grep("^AGEF", rownames(bm), value = TRUE)
  data.table(SEXF = s, AGE = c(ref, gsub("^AGEF", "", rows)),
             p = c(NA_real_, bm[rows, 4]))
}))
CON[, SEXF := factor(SEXF, levels = c("Women", "Men"))]
# only significant contrasts are labelled; n is shown for every bracket
CON[, plab := fifelse(!is.na(p) & p < 0.05, paste0("p = ", fmt_p(p)), "")]
cat("\nbracket contrasts within sex:\n"); print(CON)

# -- display values ---------------------------------------------------------
E[, Yadj := residuals(lm(Y ~ HARDY, data = E)) + mean(Y)]

B <- E[, .(m = mean(Yadj), se = sd(Yadj) / sqrt(.N), n = .N),
       by = .(SEXF, AGE, AGE_MID)]
B[, `:=`(lo = m - 1.96 * se, hi = m + 1.96 * se)]
B <- merge(B, CON, by = c("SEXF", "AGE"))[order(SEXF, AGE_MID)]
cat("\nsmallest brackets (these carry the least information):\n")
print(B[order(n)][1:3, .(SEXF, AGE, n, m = round(m, 3))])
cat("\nbracket means:\n")
print(B[, .(SEXF, AGE, n, m = round(m, 3), lo = round(lo, 3), hi = round(hi, 3), plab)])

x0 <- mean(E$AGE_DEC)
LINE <- rbindlist(lapply(c("Women", "Men"), function(s) {
  y0 <- mean(E[SEXF == s, Yadj]); b <- SL[SEXF == s, slope]
  data.table(SEXF = s,
             AGE_MID = seq(min(E$AGE_MID), max(E$AGE_MID), length.out = 100))[
             , Yhat := y0 + b * (AGE_MID / 10 - x0)][]
}))
LINE[, SEXF := factor(SEXF, levels = c("Women", "Men"))]

SL[, lab := sprintf("%+.2f SD per decade\n95%% CI %+.2f to %+.2f\np = %s",
                    slope, lo, hi, fmt_p(p))]

brk  <- sort(unique(B$AGE_MID))
lbl  <- B[SEXF == "Women"][order(AGE_MID), AGE]
ytop <- max(B$hi) + 0.65
ybot <- min(E$Yadj)
ynrow <- ybot - 0.30          # reserved row for the per-bracket counts
B[, ynrow := ynrow]

# ---------------------------------------------------------------------------
# figure
# ---------------------------------------------------------------------------

p <- ggplot() +
  geom_jitter(data = E, aes(AGE_MID, Yadj, colour = SEXF), width = 2.4,
              height = 0, alpha = 0.32, size = 1.4) +
  geom_line(data = LINE, aes(AGE_MID, Yhat, colour = SEXF), linewidth = 1.1) +
  geom_linerange(data = B, aes(AGE_MID, ymin = lo, ymax = hi, colour = SEXF),
                 linewidth = 0.9) +
  geom_point(data = B, aes(AGE_MID, m, colour = SEXF, size = n), shape = 21,
             fill = "#FFFFFF", stroke = 1.1) +
  geom_text(data = B, aes(AGE_MID, ynrow, label = sprintf("n = %d", n)),
            size = 3.2, colour = "#7A8A82") +
  { if (SHOW_BRACKET_P)
      geom_text(data = B, aes(AGE_MID, hi + 0.22, label = plab),
                size = 3.4, colour = "#39544A", fontface = "bold") } +
  geom_text(data = SL, aes(x = min(brk), y = ytop, label = lab),
            hjust = 0, vjust = 1, size = 3.6, colour = INK, lineheight = 1.15) +
  scale_colour_manual(values = c(Women = WOMEN, Men = MEN)) +
  # one rule for every bracket: the marker carries how many donors it rests on
  scale_size_area(max_size = 6, guide = "none") +
  scale_x_continuous(breaks = brk, labels = lbl) +
  coord_cartesian(ylim = c(ynrow - 0.18, ytop)) +
  facet_wrap(~ SEXF) +
  labs(title    = wrap_at("Immune signal rises with age in sun-exposed skin at the same rate in women and in men",
                          floor(W * 6.2)),
       subtitle = wrap_at(sprintf("559 donors who contributed both skin sites. The two slopes do not differ (p = %s).",
                                  fmt_p(ico[4])), floor(W * 9.5)),
       x = "Age bracket", y = "Total immune signature (SD)",
       caption = "Open circles are bracket means with 95% confidence intervals, drawn in proportion to the number of donors in the bracket.\nSmall points are individual donors. Scores are adjusted for manner of death.\nWhere shown, p compares that bracket with 20-29 within the same sex.") +
  theme_minimal(base_size = 12) +
  theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
        panel.background = element_rect(fill = "#FFFFFF", colour = NA),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
        panel.spacing   = unit(1.4, "lines"),
        strip.text      = element_text(face = "bold", size = 13, colour = INK),
        text          = element_text(colour = INK),
        axis.text     = element_text(colour = "#39544A"),
        axis.title.x  = element_text(margin = margin(t = 8)),
        plot.title    = element_text(face = "bold", size = 17, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 12, colour = "#39544A",
                                     margin = margin(b = 14), lineheight = 1.25),
        plot.caption  = element_text(size = 9, colour = "#5A6B63", hjust = 0,
                                     margin = margin(t = 14), lineheight = 1.3),
        legend.position = "none",
        plot.margin   = margin(16, 20, 12, 12))

ggsave(file.path(FIG, "fig40_inflammaging_matched_by_sex.png"), p,
       width = W, height = H, dpi = 300, bg = "#FFFFFF")
ggsave(file.path(FIG, "fig40_inflammaging_matched_by_sex.pdf"), p,
       width = W, height = H, bg = "#FFFFFF")
cat("\nwrote fig40_inflammaging_matched_by_sex.png / .pdf\n")
