# R/69_fig_papret_slope.R - Panel D3: papillary/reticular balance by age and site.
# Uses saved outputs of R/67 (scores, paired interaction) and R/68 (per-site slopes).
# Display only: 60-69 and 70-79 merged into 60+ (70-79 had 24 donors); tests unchanged.
suppressMessages(library(data.table))
source("R/poster_style.R")
S <- fread("results/tables/67_papret_scores.csv")
M <- fread("data/processed/skin_both_metadata.csv")[PAIRED == TRUE, .(SAMPID, SUBJID, AGE)]
d <- merge(S[, .(SAMPID, TISSUE, balance)], M, by = "SAMPID")
d[, bz := (balance - mean(balance)) / sd(balance)]
d[, AGEB := fifelse(AGE %in% c("60-69", "70-79"), "60+", AGE)]
d[, Site := factor(ifelse(TISSUE == "exposed", "Sun-exposed", "Protected"), levels = c("Protected", "Sun-exposed"))]
s <- d[, .(mean = mean(bz), se = sd(bz) / sqrt(.N), n = .N), by = .(AGEB, Site)]
s[, `:=`(lo = mean - 1.96 * se, hi = mean + 1.96 * se)]
LEV <- c("20-29", "30-39", "40-49", "50-59", "60+")
s[, AGEB := factor(AGEB, levels = LEV)]; setorder(s, AGEB)

sl <- fread("results/tables/68_papret_per_site.csv")[samples == "paired donors" & outcome == "balance"]
it <- fread("results/tables/67_papret_interaction.csv")[analysis == "PRIMARY"]
fmt <- function(b, p) sprintf("%+.2f SD/decade (p = %s)", b, formatC(p, digits = 2, format = "g"))
last <- s[AGEB == "60+"]
GREY <- "#5E6873"; dodge <- position_dodge(width = 0.25)
nlab <- s[Site == "Protected", .(AGEB, lab = paste0("n = ", n))]
XL <- length(LEV) + 0.25

g <- ggplot(s, aes(AGEB, mean, colour = Site, group = Site)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "#C9CDD1") +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = Site), alpha = 0.16, colour = NA) +
  geom_line(linewidth = 1.2) + geom_point(size = 3, shape = 21, fill = "white", stroke = 1.4) +
  annotate("text", x = XL, y = last[Site == "Protected", mean], hjust = 0, size = 3.6, fontface = "bold",
           family = FONT, colour = COL_TISSUE[["Protected"]],
           label = "Protected") +
  annotate("text", x = XL, y = last[Site == "Sun-exposed", mean], hjust = 0, size = 3.6, fontface = "bold",
           family = FONT, colour = COL_TISSUE[["Sun-exposed"]],
           label = "Sun-exposed") +
  geom_text(data = nlab, aes(x = AGEB, y = -Inf, label = lab), inherit.aes = FALSE,
            vjust = -0.6, size = 2.8, colour = GREY, family = FONT) +
  scale_colour_manual(values = COL_TISSUE) + scale_fill_manual(values = COL_TISSUE) +
  scale_x_discrete(expand = expansion(add = c(0.4, 1.3))) +
  labs(x = "Age (years)", y = "Papillary − reticular score (SD)",
       title = "Sun-exposed dermis stays reticular-biased as protected dermis shifts papillary with age",
       subtitle = "Same 559 donors at both sites \u00b7 mean per age bracket \u00b7 band: 95% CI",
       caption = paste(sprintf("Site difference grows with age: %+.2f SD/decade (p = %.2g, paired test, 559 donors).", it$inter10, it$p),
                       "Solé-Boldo et al. 2020 consensus genes, filtered for fibroblast specificity in the HSCA atlas (papillary 5, reticular 10).",
                       "Points: unadjusted means (60+ = 60–79). Paired test adjusted for sex and between-site differences in RIN and ischemic time.", sep = "\n")) +
  theme_poster(12) +
  theme(legend.position = "none", panel.grid.major.x = element_blank(),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(size = rel(1.0)),
        plot.caption = element_text(colour = GREY, size = 8.5, hjust = 0, lineheight = 1.1))
print(g)
ggsave("results/figures/D3_papret_balance.pdf", g, width = 7.5, height = 5)
ggsave("results/figures/D3_papret_balance.png", g, width = 7.5, height = 5, dpi = 300)

## poster version: no title, subtitle or caption (the poster figure caption carries them)
gp <- g + labs(title = NULL, subtitle = NULL, caption = NULL)
ggsave("results/figures/D3_papret_balance_poster.png", gp, width = 7.5, height = 4.4, dpi = 300)
cat("written: results/figures/D3_papret_balance_poster.png\n")
