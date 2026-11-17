# ---------------------------------------------------------------------------
# R/39_fig_inflammaging_matched.R
#
# ONE FIGURE: total immune signature against age in sun-exposed skin,
# restricted to the 559 donors who also contributed a sun-protected sample.
#
# Adjusted for manner of death (Hardy) only. Adding ischaemic time and RIN
# moves the slope from +0.121 to +0.122, so they are left out.
#
# Scores are z-scored within this sample: the slope is SD per decade.
# The p value above each bracket compares that bracket with the 20-29 group.
#
# Restricting to matched donors makes this comparable to the protected-skin
# analysis. It is not a paired test: the age comparison is between donors.
#
# Run with: Rscript R/39_fig_inflammaging_matched.R   (from any directory)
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

DARK <- "#0B3D2E"; LIGHT <- "#74C69D"; INK <- "#0B3D2E"; GRID <- "#E8E8E8"
W <- 10; H <- 6.8
wrap_at <- function(x, ch) paste(strwrap(x, width = ch), collapse = "\n")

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
cat("matched exposed donors:", nrow(E), "\n"); print(E[, .N, by = SEXF])

# -- trend across age -------------------------------------------------------
full <- lm(Y ~ AGE_DEC + SEXF + HARDY, data = E)
co   <- summary(full)$coefficients["AGE_DEC", ]
ciw  <- confint(full)["AGE_DEC", ]
cat(sprintf("\ntrend: %+.3f SD per decade  95%% CI [%+.3f, %+.3f]  p = %.3g\n",
            co[1], ciw[1], ciw[2], co[4]))

# -- each bracket against the youngest --------------------------------------
E[, AGEF := relevel(factor(AGE), ref = sort(unique(AGE))[1])]
bm <- summary(lm(Y ~ AGEF + SEXF + HARDY, data = E))$coefficients
CON <- data.table(AGE = levels(E$AGEF))
CON[, p := c(NA_real_, bm[grep("^AGEF", rownames(bm)), 4])]
fmt_p <- function(x) ifelse(is.na(x), "",
                     ifelse(x < 1e-3, format(x, digits = 1, scientific = TRUE),
                            formatC(x, format = "f", digits = 3)))
CON[, plab := fifelse(is.na(p), "reference", paste0("p = ", fmt_p(p)))]
cat("\neach bracket compared with the youngest:\n"); print(CON)
fwrite(CON, file.path(TAB, "39_bracket_contrasts.csv"))

# -- display values: remove manner of death only ----------------------------
E[, Yadj := residuals(lm(Y ~ HARDY, data = E)) + mean(Y)]

B <- E[, .(m = mean(Yadj), se = sd(Yadj) / sqrt(.N), n = .N),
       by = .(AGE, AGE_MID)][order(AGE_MID)]
B[, `:=`(lo = m - 1.96 * se, hi = m + 1.96 * se)]
B <- merge(B, CON, by = "AGE")[order(AGE_MID)]
cat("\nadjusted mean by bracket:\n"); print(B[, .(AGE, n, m = round(m, 3),
                                                  lo = round(lo, 3),
                                                  hi = round(hi, 3), plab)])

x0 <- mean(E$AGE_DEC); y0 <- mean(E$Yadj)
LINE <- data.table(AGE_MID = seq(min(E$AGE_MID), max(E$AGE_MID), length.out = 100))
LINE[, Yhat := y0 + co[1] * (AGE_MID / 10 - x0)]

# ---------------------------------------------------------------------------
# figure
# ---------------------------------------------------------------------------

ytop <- max(B$hi) + 0.42

p <- ggplot() +
  geom_jitter(data = E, aes(AGE_MID, Yadj), width = 2.4, height = 0,
              colour = LIGHT, alpha = 0.35, size = 1.4) +
  geom_line(data = LINE, aes(AGE_MID, Yhat), colour = DARK,
            linewidth = 1.1) +
  geom_linerange(data = B, aes(AGE_MID, ymin = lo, ymax = hi),
                 colour = DARK, linewidth = 0.9) +
  geom_point(data = B, aes(AGE_MID, m), shape = 21, fill = "#FFFFFF",
             colour = DARK, size = 4, stroke = 1.1) +
  geom_text(data = B, aes(AGE_MID, hi + 0.18, label = plab),
            size = 3.5, colour = "#39544A") +
  scale_x_continuous(breaks = B$AGE_MID,
                     labels = sprintf("%s\nn = %d", B$AGE, B$n)) +
  coord_cartesian(ylim = c(min(E$Yadj), ytop)) +
  labs(title    = wrap_at("Immune signal rises with age in sun-exposed skin", floor(W * 6.2)),
       subtitle = wrap_at(sprintf("559 donors who contributed both skin sites. The total immune signature increases by %+.2f SD per decade (95%% CI %+.2f to %+.2f, p = %s).",
                                  co[1], ciw[1], ciw[2],
                                  format.pval(co[4], digits = 2, eps = 1e-4)),
                          floor(W * 9.5)),
       x = "Age bracket", y = "Total immune signature (SD)",
       caption = "Open circles are bracket means with 95% confidence intervals; small points are individual donors.\nScores are adjusted for manner of death. Each p value compares that bracket with the 20-29 group.\nThe 70-79 estimate matches the other older brackets; its interval is wider because only 24 donors fall in it.") +
  theme_minimal(base_size = 12) +
  theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
        panel.background = element_rect(fill = "#FFFFFF", colour = NA),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
        text          = element_text(colour = INK),
        axis.text     = element_text(colour = "#39544A"),
        axis.title.x  = element_text(margin = margin(t = 8)),
        plot.title    = element_text(face = "bold", size = 17, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 12, colour = "#39544A",
                                     margin = margin(b = 14), lineheight = 1.25),
        plot.caption  = element_text(size = 9, colour = "#5A6B63", hjust = 0,
                                     margin = margin(t = 14), lineheight = 1.3),
        plot.margin   = margin(16, 20, 12, 12))

ggsave(file.path(FIG, "fig39_inflammaging_matched_exposed.png"), p,
       width = W, height = H, dpi = 300, bg = "#FFFFFF")
ggsave(file.path(FIG, "fig39_inflammaging_matched_exposed.pdf"), p,
       width = W, height = H, bg = "#FFFFFF")
cat("\nwrote fig39_inflammaging_matched_exposed.png / .pdf\n")
