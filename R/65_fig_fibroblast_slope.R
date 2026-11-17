# R/65_fig_fibroblast_slope.R - Panel D2: fibroblast signature score by age and site
# (559 paired donors). Same layout as R/69. Per-site slopes adjusted as R/68;
# site difference from the paired test (R/61, signature score).
suppressMessages(library(data.table))
source("R/poster_style.R")
S <- fread("results/tables/skin_both_scores.csv")[, .(SAMPID, Fibroblast)]
M <- fread("data/processed/skin_both_metadata.csv")[PAIRED == TRUE]
d <- merge(S, M[, .(SAMPID, SUBJID, TISSUE, AGE, SEX, DTHHRDY, SMTSISCH, SMRIN)], by = "SAMPID")
d[, z := (Fibroblast - mean(Fibroblast)) / sd(Fibroblast)]
d[, AGE_MID := { p <- tstrsplit(as.character(AGE), "-", fixed = TRUE); (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2 }]
d[, SEXF := factor(SEX, levels = c(2, 1), labels = c("female", "male"))]; d[, HARDY := factor(DTHHRDY)]
d[, Site := factor(ifelse(TISSUE == "exposed", "Sun-exposed", "Protected"), levels = c("Protected", "Sun-exposed"))]
cat("paired donors:", uniqueN(d$SUBJID), "\n")

slope <- function(dd) {
  dd <- dd[complete.cases(dd[, .(z, AGE_MID, SEXF, HARDY, SMTSISCH, SMRIN)])]
  contrasts(dd$SEXF) <- contr.sum(2)
  m <- lm(z ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN, data = dd)
  c(b = coef(m)[["AGE_MID"]] * 10, p = summary(m)$coefficients["AGE_MID", 4])
}
sp <- slope(d[Site == "Protected"]); se_ <- slope(d[Site == "Sun-exposed"])
it <- fread("results/tables/62_interaction_fdr.csv")[outcome == "Fibroblast" & method == "Signature score"]
cat(sprintf("protected %+.3f (p %.2g) | exposed %+.3f (p %.2g) | interaction %+.3f (p %.2g)\n",
            sp[["b"]], sp[["p"]], se_[["b"]], se_[["p"]], it$interaction10, it$p))

LEV <- c("20-29", "30-39", "40-49", "50-59", "60+")
d[, AGEB := factor(fifelse(AGE %in% c("60-69", "70-79"), "60+", AGE), levels = LEV)]
s <- d[, .(mean = mean(z), se = sd(z) / sqrt(.N), n = .N), by = .(AGEB, Site)]
s[, `:=`(lo = mean - 1.96 * se, hi = mean + 1.96 * se)]; setorder(s, AGEB)
fmt <- function(v) sprintf("%+.2f SD/decade (p = %s)", v[["b"]], formatC(v[["p"]], digits = 2, format = "g"))
last <- s[AGEB == "60+"]; GREY <- "#5E6873"; dodge <- position_dodge(width = 0.25); XL <- length(LEV) + 0.25
nlab <- s[Site == "Protected", .(AGEB, lab = paste0("n = ", n))]

g <- ggplot(s, aes(AGEB, mean, colour = Site, group = Site)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "#C9CDD1") +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = Site), alpha = 0.16, colour = NA) +
  geom_line(linewidth = 1.2) + geom_point(size = 3, shape = 21, fill = "white", stroke = 1.4) +
  annotate("text", x = XL, y = last[Site == "Protected", mean], hjust = 0, size = 3.6, fontface = "bold",
           family = FONT, colour = COL_TISSUE[["Protected"]], label = "Protected") +
  annotate("text", x = XL, y = last[Site == "Sun-exposed", mean], hjust = 0, size = 3.6, fontface = "bold",
           family = FONT, colour = COL_TISSUE[["Sun-exposed"]], label = "Sun-exposed") +
  geom_text(data = nlab, aes(x = AGEB, y = -Inf, label = lab), inherit.aes = FALSE,
            vjust = -0.6, size = 2.8, colour = GREY, family = FONT) +
  scale_colour_manual(values = COL_TISSUE) + scale_fill_manual(values = COL_TISSUE) +
  scale_x_discrete(expand = expansion(add = c(0.4, 1.3))) +
  labs(x = "Age (years)", y = "Fibroblast signature score (SD)",
       title = "Fibroblast signal rises with age in sun-exposed skin",
       subtitle = "Same 559 donors at both sites \u00b7 mean per age bracket \u00b7 band: 95% CI",
       caption = paste(sprintf("Site difference grows with age: %+.2f SD/decade (p = %.2g, paired test, 559 donors).", it$interaction10, it$p),
                       "Rank-based fibroblast signature score (50 atlas-derived markers), independent of deconvolution.",
                       "Points: unadjusted means (60+ = 60–79). Paired test adjusted for sex and between-site differences in RIN and ischemic time.", sep = "\n")) +
  theme_poster(12) +
  theme(legend.position = "none", panel.grid.major.x = element_blank(),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(size = rel(1.0)),
        plot.caption = element_text(colour = GREY, size = 8.5, hjust = 0, lineheight = 1.1))
print(g)
ggsave("results/figures/D2_fibroblast_slope.pdf", g, width = 7.5, height = 5)
ggsave("results/figures/D2_fibroblast_slope.png", g, width = 7.5, height = 5, dpi = 300)
