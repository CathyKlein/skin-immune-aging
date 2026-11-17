# ---------------------------------------------------------------------------
# R/36_figures_interaction_targets.R
#
# Poster figures for the photoexposure comparison.
#
# No adjustment for immune content is applied anywhere in this script. The
# columns age_adj / p_adj / q_adj in senescence_immune_adjusted.csv are never
# read; only the unadjusted age slopes (age_raw, q_raw) are used.
#
# Genes carried forward are defined by the tissue-by-age interaction in the
# 559 paired donors, where each donor serves as their own control.
#
# All coefficients are log2(TPM + 1) per decade of age.
#
# Inputs (all already present in results/tables):
#   senescence_immune_adjusted.csv    gene, tissue, age_raw, p_raw, q_raw
#   tissue_age_interaction.csv        gene, mean_delta, inter, p, q
#   senotherapeutic_targets_v2.csv    sun-protected panel, with target labels
#   senotherapeutic_targets_exposed.csv   sun-exposed panel
#
# Run with: Rscript R/36_figures_interaction_targets.R   (from any directory)
# ---------------------------------------------------------------------------

suppressMessages({ library(data.table); library(ggplot2); library(ggrepel) })

# --- locate the repository root --------------------------------------------
# The script may be run from anywhere. The working directory is checked
# first, then each parent directory, then the usual location.
is_repo <- function(d) {
  # a repository root, not merely any folder that happens to hold results/
  dir.exists(file.path(d, ".git")) &&
    dir.exists(file.path(d, "R")) &&
    dir.exists(file.path(d, "results", "tables"))
}
find_root <- function() {
  cand <- normalizePath(getwd(), mustWork = FALSE)
  for (i in 1:6) {
    if (is_repo(cand)) return(cand)
    up <- dirname(cand)
    if (identical(up, cand)) break
    cand <- up
  }
  fb <- path.expand("~/projects/skin-immune-aging")
  if (is_repo(fb)) return(fb)
  stop("could not find the skin-immune-aging repository.",
       "\n  working directory : ", getwd(),
       "\n  fix with          : setwd(\"~/projects/skin-immune-aging\")",
       call. = FALSE)
}
ROOT <- find_root()
cat("repository root :", ROOT, "\n")

TAB <- file.path(ROOT, "results", "tables")
FIG <- file.path(ROOT, "results", "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

PAL <- c(darkest = "#0B3D2E", dark = "#1B4332", mid = "#2D6A4F",
         beige   = "#DDBEA9", paper = "#F2E9E4")
FDR <- 0.05

# ---------------------------------------------------------------------------
# theme
# ---------------------------------------------------------------------------

theme_poster <- function(base = 13) {
  theme_minimal(base_size = base) +
    theme(plot.background  = element_rect(fill = PAL[["paper"]], colour = NA),
          panel.background = element_rect(fill = PAL[["paper"]], colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "#D8CFC6", linewidth = 0.3),
          text          = element_text(colour = PAL[["darkest"]]),
          axis.text     = element_text(colour = PAL[["dark"]]),
          strip.text    = element_text(face = "bold", size = base + 1,
                                       colour = PAL[["darkest"]]),
          plot.title    = element_text(face = "bold", size = base + 4),
          plot.subtitle = element_text(size = base - 1, colour = PAL[["dark"]]),
          plot.caption  = element_text(size = base - 3, colour = PAL[["dark"]],
                                       hjust = 0),
          legend.position = "bottom", legend.title = element_blank())
}

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, bg = PAL[["paper"]])
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         bg = PAL[["paper"]])
  cat("wrote ", name, ".png / .pdf\n", sep = "")
}

# ---------------------------------------------------------------------------
# load
# ---------------------------------------------------------------------------

need <- function(p) {
  if (!file.exists(p))
    stop("missing file: ", p,
         "\n\nfiles present in ", TAB, ":\n  ",
         paste(list.files(TAB), collapse = "\n  "), call. = FALSE)
  p
}

AGE <- fread(need(file.path(TAB, "senescence_immune_adjusted.csv")),
             select = c("gene", "tissue", "age_raw", "p_raw", "q_raw"))
INT <- fread(need(file.path(TAB, "tissue_age_interaction.csv")))
TP  <- fread(need(file.path(TAB, "senotherapeutic_targets_v2.csv")))
TE  <- fread(need(file.path(TAB, "senotherapeutic_targets_exposed.csv")))

stopifnot(all(c("gene", "inter", "q") %in% names(INT)))
stopifnot(uniqueN(AGE$tissue) == 2)

cat("senescence genes:", uniqueN(INT$gene), "\n")
cat("age-associated, sun-protected:", AGE[tissue == "protected" & q_raw < FDR, .N], "\n")
cat("age-associated, sun-exposed  :", AGE[tissue == "exposed"   & q_raw < FDR, .N], "\n")

INT[, direction := fifelse(q >= FDR, "No tissue difference",
                    fifelse(inter > 0, "Steeper in sun-exposed skin",
                                       "Steeper in sun-protected skin"))]
INT[, direction := factor(direction, levels = c(
  "Steeper in sun-exposed skin", "Steeper in sun-protected skin",
  "No tissue difference"))]
cat("\ntissue-by-age interaction:\n"); print(INT[, .N, by = direction])

# the gene set carried forward
KEEP <- INT[q < FDR][order(-abs(inter))]
fwrite(KEEP, file.path(TAB, "36_interaction_retained.csv"))
cat("retained by the interaction:", nrow(KEEP), "genes ->",
    file.path(TAB, "36_interaction_retained.csv"), "\n")

# wide age slopes per tissue, unadjusted
W <- dcast(AGE, gene ~ tissue, value.var = c("age_raw", "q_raw"))
setnames(W, c("age_raw_protected", "age_raw_exposed", "q_raw_protected",
              "q_raw_exposed"),
            c("beta_prot", "beta_expo", "q_prot", "q_expo"))
W <- merge(W, INT[, .(gene, inter, q_int = q, direction)], by = "gene")

# ---------------------------------------------------------------------------
# Figure 1 -- interaction volcano
# ---------------------------------------------------------------------------

LAB1 <- INT[q < FDR][order(-abs(inter))][1:20, gene]

f1 <- ggplot(INT, aes(inter, -log10(pmax(q, .Machine$double.xmin)))) +
  geom_hline(yintercept = -log10(FDR), linetype = "22",
             colour = PAL[["dark"]], linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "#C7BCB1", linewidth = 0.3) +
  geom_point(aes(fill = direction), shape = 21, size = 2.7,
             colour = "#FFFFFF", stroke = 0.25, alpha = 0.92) +
  geom_text_repel(data = INT[gene %in% LAB1], aes(label = gene),
                  size = 3.4, fontface = "bold", colour = PAL[["darkest"]],
                  min.segment.length = 0, segment.colour = PAL[["dark"]],
                  box.padding = 0.45, max.overlaps = Inf) +
  scale_fill_manual(values = c(
    "Steeper in sun-exposed skin"   = PAL[["mid"]],
    "Steeper in sun-protected skin" = PAL[["darkest"]],
    "No tissue difference"          = PAL[["beige"]])) +
  labs(title    = "Senescence genes whose age trajectory depends on photoexposure",
       subtitle = sprintf("Within-donor comparison across %d senescence-associated genes, 559 donors contributing both sites",
                          uniqueN(INT$gene)),
       x = expression("Tissue-by-age interaction  (exposed minus protected slope, log"[2]*" TPM per decade)"),
       y = expression(-log[10]~"(FDR-adjusted "*italic(q)*")"),
       caption = "Each donor serves as their own control, so age, sex, manner of death and every other donor characteristic cancel.\nImmune genes are retained in the gene sets and no adjustment for immune content is applied.") +
  theme_poster() +
  guides(fill = guide_legend(nrow = 3, override.aes = list(size = 3.4)))

save_fig(f1, "fig36_interaction_volcano", 10, 7.5)

# ---------------------------------------------------------------------------
# Figure 2 -- age slope at both sites, senescence genes retained by the
#             interaction
# ---------------------------------------------------------------------------

LAB2 <- W[q_int < FDR][order(-abs(inter))][1:22, gene]
lim  <- max(abs(c(W$beta_prot, W$beta_expo)), na.rm = TRUE) * 1.05

f2 <- ggplot(W, aes(beta_prot, beta_expo)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22",
              colour = PAL[["dark"]], linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "#C7BCB1", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "#C7BCB1", linewidth = 0.3) +
  geom_point(aes(fill = direction), shape = 21, size = 2.7,
             colour = PAL[["darkest"]], stroke = 0.3, alpha = 0.9) +
  geom_text_repel(data = W[gene %in% LAB2], aes(label = gene),
                  size = 3.3, fontface = "bold", colour = PAL[["darkest"]],
                  min.segment.length = 0, segment.colour = PAL[["dark"]],
                  box.padding = 0.4, max.overlaps = Inf) +
  scale_fill_manual(values = c(
    "Steeper in sun-exposed skin"   = PAL[["mid"]],
    "Steeper in sun-protected skin" = PAL[["darkest"]],
    "No tissue difference"          = PAL[["beige"]])) +
  coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(title    = "Age-related expression of senescence genes at the two skin sites",
       subtitle = sprintf("%d of %d genes change with age at a different rate in sun-exposed skin",
                          nrow(KEEP), uniqueN(INT$gene)),
       x = expression("Age slope, sun-protected skin  (log"[2]*" TPM per decade)"),
       y = expression("Age slope, sun-exposed skin  (log"[2]*" TPM per decade)"),
       caption = "Points above the diagonal change faster with age in sun-exposed skin.\nColour marks the result of the paired within-donor interaction test, not the distance from the diagonal.") +
  theme_poster() +
  guides(fill = guide_legend(nrow = 3, override.aes = list(size = 3.4)))

save_fig(f2, "fig36_age_slopes_both_sites", 9, 9.5)

# ---------------------------------------------------------------------------
# Figure 3 -- senotherapeutic target panel at both sites
# ---------------------------------------------------------------------------

gcol <- function(d) intersect(c("gene", "GENE", "symbol"), names(d))[1]
P <- TP[, .(gene = get(gcol(TP)), beta = age, se = age_se, q = q_age,
            target = target)]
X <- TE[, .(gene = get(gcol(TE)), beta = age, se = age_se, q = q_age)]
TG <- merge(P, X, by = "gene", suffixes = c("_prot", "_expo"))
TG <- merge(TG, INT[, .(gene, inter, q_int = q)], by = "gene", all.x = TRUE)
cat("\npanel genes with both sites:", nrow(TG),
    " of which interaction q <", FDR, ":", TG[q_int < FDR, .N], "\n")

TG[, flag := fifelse(q_int < FDR, "●", "")]
setorder(TG, inter)
TG[, gene := factor(gene, levels = gene)]
fwrite(TG, file.path(TAB, "36_senotherapeutic_by_site.csv"))

D3 <- melt(TG, id.vars = c("gene", "inter", "q_int", "flag", "target"),
           measure.vars = list(beta = c("beta_prot", "beta_expo"),
                               se   = c("se_prot",   "se_expo"),
                               q    = c("q_prot",    "q_expo")),
           variable.name = "site")
D3[, site := factor(fifelse(site == 2, "Sun-exposed (lower leg)",
                                       "Sun-protected (suprapubic)"),
                    levels = c("Sun-protected (suprapubic)",
                               "Sun-exposed (lower leg)"))]

f3 <- ggplot() +
  geom_vline(xintercept = 0, colour = PAL[["dark"]], linetype = "22",
             linewidth = 0.4) +
  geom_segment(data = TG, aes(x = beta_prot, xend = beta_expo,
                              y = gene, yend = gene),
               colour = PAL[["dark"]], linewidth = 0.6, alpha = 0.65) +
  geom_errorbarh(data = D3, aes(xmin = beta - 1.96 * se,
                                xmax = beta + 1.96 * se,
                                y = gene, colour = site),
                 height = 0, linewidth = 0.8, alpha = 0.9) +
  geom_point(data = D3, aes(beta, gene, fill = site), shape = 21, size = 3.1,
             colour = PAL[["darkest"]], stroke = 0.4) +
  geom_text(data = TG, aes(x = pmax(beta_prot, beta_expo) +
                               1.96 * pmax(se_prot, se_expo),
                           y = gene, label = flag),
            hjust = -0.5, size = 3.6, colour = PAL[["darkest"]]) +
  scale_fill_manual(values = c("Sun-protected (suprapubic)" = PAL[["beige"]],
                               "Sun-exposed (lower leg)"    = PAL[["mid"]])) +
  scale_colour_manual(values = c("Sun-protected (suprapubic)" = PAL[["dark"]],
                                 "Sun-exposed (lower leg)"    = PAL[["mid"]])) +
  labs(title    = "Age-related expression of senotherapeutic target genes at the two skin sites",
       subtitle = "A filled circle marks genes whose age slope differs between sites in the paired donors",
       x = expression("Age slope  (log"[2]*" TPM per decade, 95% CI)"), y = NULL,
       caption = "Target panel compiled from Haykal et al. and Thau et al.\nExpression of a drug target is a statement about transcript abundance, not about target engagement or senescent-cell burden.") +
  theme_poster() +
  theme(panel.grid.major.y = element_blank()) +
  guides(colour = "none")

save_fig(f3, "fig36_senotherapeutic_targets_by_site", 9.5, 11)

cat("\nfigures in ", FIG, "\ntables in ", TAB, "\n", sep = "")
