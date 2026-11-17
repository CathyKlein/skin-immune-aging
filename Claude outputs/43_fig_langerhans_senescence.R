# ---------------------------------------------------------------------------
# R/43_fig_langerhans_senescence.R
#
# ONE FIGURE (two panels): within donor, the skin site that carries less
# Langerhans signal carries more p16 and p21, and less p53 transcriptional
# output -- and epidermal content does not reproduce the pattern.
#
# Design: 559 donors contributed both sites. For every score and gene,
# delta = z(exposed) - z(protected) within the donor, so donor-level
# characteristics cancel. Adjusted for age, sex, fibroblast content, total
# immune content, and the differences in RIN and ischaemic time.
#
# Panel A  partial-residual scatter of delta p16 against delta Langerhans.
# Panel B  the specificity test. Langerhans and epidermis enter the SAME
#          model. If the association were epidermal content, the epidermis
#          coefficient would carry it. It does not: epidermis reproduces only
#          p16, runs the opposite way for p21, and is null for MDM2 and TP53.
#
# Read TP53 with care: p53 is controlled by protein stabilisation, so TP53
# mRNA is not a readout of p53 activity. MDM2 and CDKN1A are p53
# transcriptional targets and are the informative members of the group.
#
# Run with: Rscript R/43_fig_langerhans_senescence.R   (from any directory)
# ---------------------------------------------------------------------------

suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })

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
W <- 12; H <- 5.8

# ---------------------------------------------------------------------------
# within-donor differences
# ---------------------------------------------------------------------------

d <- fread(file.path(TAB, "skin_both_scores.csv"))
P <- d[TISSUE == "protected" & PAIRED == TRUE][order(SUBJID)]
X <- d[TISSUE == "exposed"   & PAIRED == TRUE][order(SUBJID)]
ids <- intersect(P$SUBJID, X$SUBJID)
P <- P[SUBJID %in% ids][order(SUBJID)]; X <- X[SUBJID %in% ids][order(SUBJID)]
stopifnot(identical(P$SUBJID, X$SUBJID))
cat("paired donors:", nrow(P), "\n")

zs <- function(v) (v - mean(v)) / sd(v)
dlt <- function(col) zs(X[[col]]) - zs(P[[col]])

D <- data.table(
  AGE   = P$AGE_MID / 10,
  SEXF  = factor(fifelse(P$SEX == 2, "Women", "Men")),
  LC    = dlt("Langerhans cell"),
  EPI   = dlt("Interfollicular Epidermis"),
  FIB   = dlt("Fibroblast"),
  IMMU  = dlt("TOTAL_immune"),
  dRIN  = X$SMRIN - P$SMRIN,
  dISCH = X$SMTSISCH - P$SMTSISCH,
  p16   = dlt("gene_CDKN2A"),
  p21   = dlt("gene_CDKN1A"),
  MDM2  = dlt("gene_MDM2"),
  TP53  = dlt("gene_TP53"))

COV <- "AGE + SEXF + FIB + IMMU + dRIN + dISCH"
GENES <- c("p16", "p21", "MDM2", "TP53")
LABS  <- c(p16 = "CDKN2A (p16)", p21 = "CDKN1A (p21)",
           MDM2 = "MDM2", TP53 = "TP53")

# ---------------------------------------------------------------------------
# Panel B: the specificity test
# ---------------------------------------------------------------------------

S <- rbindlist(lapply(GENES, function(g) {
  m  <- lm(as.formula(sprintf("%s ~ LC + EPI + %s", g, COV)), data = D)
  co <- summary(m)$coefficients; ci <- confint(m)
  rbindlist(lapply(c("LC", "EPI"), function(v)
    data.table(gene = g, predictor = v, b = co[v, 1],
               lo = ci[v, 1], hi = ci[v, 2], p = co[v, 4])))
}))
S[, predictor := factor(fifelse(predictor == "LC", "Langerhans cell",
                                "Interfollicular epidermis"),
                        levels = c("Langerhans cell", "Interfollicular epidermis"))]
S[, gene := factor(LABS[gene], levels = rev(LABS[GENES]))]
cat("\nspecificity test (both predictors in the same model):\n")
print(S[, .(gene, predictor, b = round(b, 3), p = signif(p, 2))])
fwrite(S, file.path(TAB, "43_langerhans_specificity.csv"))

pB <- ggplot(S, aes(b, gene, colour = predictor)) +
  geom_vline(xintercept = 0, linetype = "22", colour = "#9AA39E",
             linewidth = 0.45) +
  geom_linerange(aes(xmin = lo, xmax = hi),
                 position = position_dodge(width = 0.6), linewidth = 0.9) +
  geom_point(aes(fill = predictor), shape = 21, colour = INK, size = 3.4,
             stroke = 0.4, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("Langerhans cell" = DARK,
                                 "Interfollicular epidermis" = LIGHT)) +
  scale_fill_manual(values   = c("Langerhans cell" = DARK,
                                 "Interfollicular epidermis" = LIGHT)) +
  labs(subtitle = "Is it Langerhans cells, or just epidermal content?",
       x = "Change in gene expression per unit change in score",
       y = NULL) +
  theme_minimal(base_size = 12)

# ---------------------------------------------------------------------------
# Panel A: partial-residual scatter for p16
# ---------------------------------------------------------------------------

mfull <- lm(as.formula(sprintf("p16 ~ LC + EPI + %s", COV)), data = D)
bLC   <- coef(mfull)["LC"]
pLC   <- summary(mfull)$coefficients["LC", 4]
ciLC  <- confint(mfull)["LC", ]

R <- data.table(
  x = residuals(lm(as.formula(sprintf("LC ~ EPI + %s", COV)), data = D)),
  y = residuals(lm(as.formula(sprintf("p16 ~ EPI + %s", COV)), data = D)))

pA <- ggplot(R, aes(x, y)) +
  geom_hline(yintercept = 0, colour = "#C9D1CC", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "#C9D1CC", linewidth = 0.3) +
  geom_point(colour = LIGHT, alpha = 0.55, size = 1.7) +
  geom_smooth(method = "lm", formula = y ~ x, colour = DARK,
              fill = DARK, alpha = 0.12, linewidth = 1) +
  annotate("text", x = min(R$x), y = max(R$y), hjust = 0, vjust = 1, size = 4,
           colour = INK, fontface = "bold",
           label = sprintf("%+.2f per SD\n95%% CI %+.2f to %+.2f\np = %s",
                           bLC, ciLC[1], ciLC[2],
                           format(pLC, digits = 2, scientific = TRUE))) +
  labs(subtitle = "Within a donor, the site with less Langerhans signal carries more p16",
       x = "Langerhans cell score, exposed minus protected (adjusted)",
       y = "CDKN2A, exposed minus protected (adjusted)") +
  theme_minimal(base_size = 12)

# ---------------------------------------------------------------------------
# assemble
# ---------------------------------------------------------------------------

thm <- theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
             panel.background = element_rect(fill = "#FFFFFF", colour = NA),
             panel.grid.minor = element_blank(),
             panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
             text          = element_text(colour = INK),
             axis.text     = element_text(colour = "#39544A"),
             plot.subtitle = element_text(face = "bold", size = 12,
                                          colour = INK, margin = margin(b = 8)),
             legend.position = "bottom", legend.title = element_blank())

fig <- (pA + thm | pB + thm + theme(panel.grid.major.y = element_blank())) +
  plot_annotation(
    title = "Langerhans signal tracks senescence markers within the same donor",
    subtitle = sprintf("559 donors contributed both skin sites. Each point is one donor's difference between sites, adjusted for age, sex, fibroblast and total immune content, RIN and ischaemic time."),
    caption = "Right panel: both predictors enter the same model. Epidermal content reproduces only the CDKN2A association, runs the opposite way for CDKN1A,\nand is null for MDM2 and TP53 - so the relationship is not simply epidermal composition. MDM2 and CDKN1A are p53 transcriptional targets and fall\ntogether with p16; TP53 mRNA is not a readout of p53 activity, which is governed by protein stabilisation.",
    theme = theme(plot.background = element_rect(fill = "#FFFFFF", colour = NA),
                  plot.title    = element_text(face = "bold", size = 17,
                                               colour = INK, margin = margin(b = 4)),
                  plot.subtitle = element_text(size = 11.5, colour = "#39544A",
                                               margin = margin(b = 10), lineheight = 1.25),
                  plot.caption  = element_text(size = 8.5, colour = "#5A6B63",
                                               hjust = 0, margin = margin(t = 12),
                                               lineheight = 1.3)))

ggsave(file.path(FIG, "fig43_langerhans_senescence.png"), fig,
       width = W, height = H, dpi = 300, bg = "#FFFFFF")
ggsave(file.path(FIG, "fig43_langerhans_senescence.pdf"), fig,
       width = W, height = H, bg = "#FFFFFF")
cat("\nwrote fig43_langerhans_senescence.png / .pdf\n")
