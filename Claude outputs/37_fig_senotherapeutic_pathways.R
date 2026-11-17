# ---------------------------------------------------------------------------
# R/37_fig_senotherapeutic_pathways.R
#
# Senotherapeutic target genes grouped by drug class, compared between the
# two skin sites. The unit is the pathway a drug acts on, not the gene.
#
# Only per-site age slopes are shown. The paired within-donor interaction is
# a different estimator on a different sample and is not annotated here.
#
# Coefficients are log2(TPM + 1) per decade of age, with 95% CI.
#
# Run with: Rscript R/37_fig_senotherapeutic_pathways.R   (from any directory)
# ---------------------------------------------------------------------------

suppressMessages({ library(data.table); library(ggplot2) })

# Set TRUE to show only genes significant at one or both sites.
# Default FALSE: the panel was pre-specified from two reviews, and keeping
# the null genes preserves the denominator.
DROP_NS <- FALSE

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

# Two tints from the same green ramp, chosen for luminance separation on
# white. The beige is dropped: it does not hold against a white panel.
COL_PROT <- "#74C69D"   # sun-protected
COL_EXPO <- "#0B3D2E"   # sun-exposed
INK      <- "#0B3D2E"
GRID     <- "#E3E3E3"
FDR      <- 0.05

# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------

TP <- fread(file.path(TAB, "senotherapeutic_targets_v2.csv"))
TE <- fread(file.path(TAB, "senotherapeutic_targets_exposed.csv"))

D <- merge(
  TP[, .(gene, target, mean_log2tpm, beta = age, se = age_se, q = q_age)],
  TE[, .(gene,                        beta = age, se = age_se, q = q_age)],
  by = "gene", suffixes = c("_prot", "_expo"))
cat("panel genes:", nrow(D), "\n")

cls <- function(t) {
  fcase(
    grepl("Src|ephrin",       t), "Src and ephrin kinases (dasatinib)",
    grepl("BCL-2",            t), "BCL-2 family (navitoclax, fisetin)",
    grepl("PI3K",             t), "PI3K / AKT (quercetin, fisetin)",
    grepl("JAK|STAT",         t), "JAK / STAT (JAK inhibitors)",
    grepl("mTOR",             t), "mTOR (rapamycin)",
    grepl("AMPK",             t), "AMPK (metformin)",
    grepl("FOXO4|p53",        t), "FOXO4 / p53 axis",
    grepl("HSP90",            t), "HSP90 inhibitors",
    grepl("NF-kB|p38",        t), "NF-κB and p38 (senomorphic)",
    grepl("SASP",             t), "SASP effectors (consequence, not target)",
    grepl("reference marker", t), "Senescence reference markers",
    default                     = "Other targets (sirtuin, glutaminase, Na/K-ATPase)")
}
D[, class := cls(target)]
D[, any_sig := q_prot < FDR | q_expo < FDR]

cat("\ngenes significant at one or both sites:", D[, sum(any_sig)], "of", nrow(D), "\n")
print(D[, .(genes = .N, significant = sum(any_sig)), by = class][order(-significant)])

if (DROP_NS) {
  D <- D[any_sig == TRUE]
  cat("\nDROP_NS is TRUE: showing", nrow(D), "genes\n")
}

# facet label carries the denominator
lab <- D[, .(n = .N, k = sum(any_sig)), by = class]
lab[, facet := sprintf("%s\n%d of %d genes change with age", class, k, n)]
D <- merge(D, lab[, .(class, facet)], by = "class")

L <- rbind(
  D[, .(gene, facet, site = "Sun-protected (suprapubic)",
        beta = beta_prot, se = se_prot, q = q_prot)],
  D[, .(gene, facet, site = "Sun-exposed (lower leg)",
        beta = beta_expo, se = se_expo, q = q_expo)])
L[, site := factor(site, levels = c("Sun-protected (suprapubic)",
                                    "Sun-exposed (lower leg)"))]
L[, `:=`(lo = beta - 1.96 * se, hi = beta + 1.96 * se, sig = q < FDR)]

ordg <- D[order(facet, beta_expo), gene]
L[, gene := factor(gene, levels = ordg)]

XLIM <- c(-0.09, 0.13)
clipped <- L[lo < XLIM[1] | hi > XLIM[2], sort(unique(as.character(gene)))]
if (length(clipped))
  cat("\nintervals clipped by the axis:", paste(clipped, collapse = ", "), "\n")

# ---------------------------------------------------------------------------
# figure
# ---------------------------------------------------------------------------

dodge <- position_dodge(width = 0.62)

p <- ggplot(L, aes(beta, gene, colour = site, group = site)) +
  geom_vline(xintercept = 0, colour = "#9AA39E", linetype = "22",
             linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = dodge,
                 linewidth = 0.75) +
  # open points: interval includes zero
  geom_point(data = L[sig == FALSE], shape = 21, fill = "#FFFFFF",
             size = 2.8, stroke = 0.9, position = dodge) +
  # solid points: significant at that site
  geom_point(data = L[sig == TRUE], aes(fill = site), shape = 21,
             colour = INK, size = 3.1, stroke = 0.4, position = dodge) +
  scale_colour_manual(values = c("Sun-protected (suprapubic)" = COL_PROT,
                                 "Sun-exposed (lower leg)"    = COL_EXPO)) +
  scale_fill_manual(values   = c("Sun-protected (suprapubic)" = COL_PROT,
                                 "Sun-exposed (lower leg)"    = COL_EXPO)) +
  coord_cartesian(xlim = XLIM) +
  facet_wrap(~ facet, scales = "free_y", ncol = 3) +
  labs(title    = "Senotherapeutic pathways show age-related transcriptional change in both skin sites",
       subtitle = "Solid point: age slope significant at that site (FDR < 0.05).  Open point: confidence interval includes zero.",
       x = expression("Age slope  (log"[2]*" TPM per decade)"), y = NULL,
       caption = "Target panel compiled from Haykal et al. and Thau et al. Genes are grouped by the pathway the drug acts on.\nEach point is the estimated change in expression per decade of age; each line is its 95% confidence interval.\nThe dashed line at zero marks no change with age.") +
  theme_minimal(base_size = 12) +
  theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
        panel.background = element_rect(fill = "#FFFFFF", colour = NA),
        panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
        panel.spacing.y    = unit(1.0, "lines"),
        strip.text    = element_text(face = "bold", hjust = 0, size = 11,
                                     colour = INK, lineheight = 1.15),
        text          = element_text(colour = INK),
        axis.text.y   = element_text(size = 11, colour = "#39544A"),
        axis.text.x   = element_text(colour = "#39544A"),
        axis.title.x  = element_text(margin = margin(t = 8)),
        plot.title    = element_text(face = "bold", size = 17,
                                     margin = margin(b = 4)),
        plot.subtitle = element_text(size = 11.5, colour = "#39544A",
                                     margin = margin(b = 12)),
        plot.caption  = element_text(size = 9, colour = "#5A6B63", hjust = 0,
                                     margin = margin(t = 14), lineheight = 1.3),
        legend.position = "top", legend.title = element_blank(),
        legend.text   = element_text(size = 11.5),
        plot.margin   = margin(16, 20, 12, 12)) +
  guides(colour = guide_legend(override.aes = list(linewidth = 0, size = 3.6)),
         fill = "none")

ggsave(file.path(FIG, "fig37_senotherapeutic_pathways.png"), p,
       width = 13, height = 11, dpi = 300, bg = "#FFFFFF")
ggsave(file.path(FIG, "fig37_senotherapeutic_pathways.pdf"), p,
       width = 13, height = 11, bg = "#FFFFFF")
cat("\nwrote fig37_senotherapeutic_pathways.png / .pdf\n")

S <- D[, .(n_genes = .N,
           n_sig_prot = sum(q_prot < FDR), n_sig_expo = sum(q_expo < FDR),
           median_prot = round(median(beta_prot), 4),
           median_expo = round(median(beta_expo), 4)), by = class][order(-n_sig_expo)]
cat("\nper-class summary:\n"); print(S)
fwrite(S, file.path(TAB, "37_pathway_summary.csv"))
fwrite(D, file.path(TAB, "37_targets_by_class.csv"))
