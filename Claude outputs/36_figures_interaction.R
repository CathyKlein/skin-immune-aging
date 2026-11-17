# ---------------------------------------------------------------------------
# R/36_figures_interaction.R
#
# Tissue-by-age interaction figures, sun-exposed versus sun-protected skin.
#
# No adjustment for immune content is applied anywhere. The columns
# age_adj / p_adj / q_adj in senescence_immune_adjusted.csv are never read.
#
# Histone genes are excluded. Replication-dependent histone transcripts are
# not polyadenylated and are only partly captured by polyA selection, and the
# replication-independent members move with them rather than against them, so
# the class is treated as not reliably measured here.
#
# q values are those computed over the original 402-gene family; the script
# also prints what recomputing BH on the retained genes would give.
#
# Coefficients are log2(TPM + 1) per decade of age.
#
# Run with: Rscript R/36_figures_interaction.R   (from any directory)
# ---------------------------------------------------------------------------

suppressMessages({ library(data.table); library(ggplot2); library(ggrepel) })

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

COL_EXPO <- "#0B3D2E"   # steeper in sun-exposed
COL_PROT <- "#74C69D"   # steeper in sun-protected
COL_NULL <- "#DCE3DF"   # no tissue difference
INK      <- "#0B3D2E"
GRID     <- "#E3E3E3"
FDR      <- 0.05

# number of genes labelled per direction: the union of the largest effects
# and the strongest evidence, so neither criterion hides the other
N_EFFECT <- 8
N_EVIDENCE <- 4

# ---------------------------------------------------------------------------
# load
# ---------------------------------------------------------------------------

need <- function(p) {
  if (!file.exists(p))
    stop("missing file: ", p, "\n\nfiles present in ", TAB, ":\n  ",
         paste(list.files(TAB), collapse = "\n  "), call. = FALSE)
  p
}

AGE <- fread(need(file.path(TAB, "senescence_immune_adjusted.csv")),
             select = c("gene", "tissue", "age_raw", "p_raw", "q_raw"))
INT <- fread(need(file.path(TAB, "tissue_age_interaction.csv")))

# -- histone exclusion ------------------------------------------------------
HIST_RE <- "^(H1-[0-9]+|H2AC[0-9]+|H2BC[0-9]+|H3C[0-9]+|H4C[0-9]+|H2A[JXZ][0-9]?|H3-[0-9][AB]?|MACROH2A[0-9])$"
hist_genes <- grep(HIST_RE, unique(INT$gene), value = TRUE)
cat("histone genes excluded:", length(hist_genes), "\n")

INT <- INT[!gene %in% hist_genes]
AGE <- AGE[!gene %in% hist_genes]
NG  <- uniqueN(INT$gene)
cat("senescence genes retained:", NG, "\n")

cat("age-associated, sun-protected:", AGE[tissue == "protected" & q_raw < FDR, .N], "\n")
cat("age-associated, sun-exposed  :", AGE[tissue == "exposed"   & q_raw < FDR, .N], "\n")

INT[, direction := fifelse(q >= FDR, "No tissue difference",
                    fifelse(inter > 0, "Steeper in sun-exposed skin",
                                       "Steeper in sun-protected skin"))]
INT[, direction := factor(direction, levels = c(
  "Steeper in sun-exposed skin", "Steeper in sun-protected skin",
  "No tissue difference"))]
cat("\ntissue-by-age interaction (q from the original 402-gene family):\n")
print(INT[, .N, by = direction])

# what a recomputed BH on the retained genes would give, for the record
INT[, q_recomputed := p.adjust(p, "BH")]
cat("if BH were recomputed on the", NG, "retained genes:",
    INT[q_recomputed < FDR, .N], "significant (",
    INT[q_recomputed < FDR & inter > 0, .N], "exposed /",
    INT[q_recomputed < FDR & inter < 0, .N], "protected )\n")

KEEP <- INT[q < FDR][order(-abs(inter))]
fwrite(KEEP, file.path(TAB, "36_interaction_retained.csv"))
cat("retained by the interaction:", nrow(KEEP), "genes\n")

W <- dcast(AGE, gene ~ tissue, value.var = c("age_raw", "q_raw"))
setnames(W, c("age_raw_protected", "age_raw_exposed",
              "q_raw_protected", "q_raw_exposed"),
            c("beta_prot", "beta_expo", "q_prot", "q_expo"))
W <- merge(W, INT[, .(gene, inter, q_int = q, direction)], by = "gene")

# ---------------------------------------------------------------------------
# label rule: per direction, the largest effects plus the strongest evidence
# ---------------------------------------------------------------------------

pick_labels <- function(dt) {
  sig <- dt[q < FDR]
  out <- character(0)
  for (s in c(1, -1)) {
    d <- sig[sign(inter) == s]
    if (!nrow(d)) next
    out <- c(out,
             d[order(-abs(inter))][seq_len(min(N_EFFECT, .N)), gene],
             d[order(q)][seq_len(min(N_EVIDENCE, .N)), gene])
  }
  unique(out)
}
LAB <- pick_labels(INT)
cat("\nlabelled, steeper in sun-exposed  :",
    paste(INT[gene %in% LAB & inter > 0][order(-abs(inter)), gene], collapse = ", "), "\n")
cat("labelled, steeper in sun-protected:",
    paste(INT[gene %in% LAB & inter < 0][order(-abs(inter)), gene], collapse = ", "), "\n")

# ---------------------------------------------------------------------------
# theme
# ---------------------------------------------------------------------------

theme_poster <- function(base = 13) {
  theme_minimal(base_size = base) +
    theme(plot.background  = element_rect(fill = "#FFFFFF", colour = NA),
          panel.background = element_rect(fill = "#FFFFFF", colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          text          = element_text(colour = INK),
          axis.text     = element_text(colour = "#39544A"),
          plot.title    = element_text(face = "bold", size = base + 4,
                                       margin = margin(b = 4)),
          plot.subtitle = element_text(size = base - 1, colour = "#39544A",
                                       margin = margin(b = 10)),
          plot.caption  = element_text(size = base - 4, colour = "#5A6B63",
                                       hjust = 0, margin = margin(t = 12),
                                       lineheight = 1.3),
          legend.position = "bottom", legend.title = element_blank(),
          plot.margin = margin(16, 18, 12, 12))
}

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, bg = "#FFFFFF")
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         bg = "#FFFFFF")
  cat("wrote ", name, ".png / .pdf\n", sep = "")
}

FILLS <- c("Steeper in sun-exposed skin"   = COL_EXPO,
           "Steeper in sun-protected skin" = COL_PROT,
           "No tissue difference"          = COL_NULL)

# ---------------------------------------------------------------------------
# Figure 1 -- interaction volcano
# ---------------------------------------------------------------------------

f1 <- ggplot(INT, aes(inter, -log10(pmax(q, .Machine$double.xmin)))) +
  geom_hline(yintercept = -log10(FDR), linetype = "22",
             colour = "#9AA39E", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "#C9D1CC", linewidth = 0.3) +
  geom_point(aes(fill = direction), shape = 21, size = 2.7,
             colour = "#FFFFFF", stroke = 0.3) +
  geom_text_repel(data = INT[gene %in% LAB], aes(label = gene),
                  size = 3.4, fontface = "bold", colour = INK,
                  min.segment.length = 0, segment.colour = "#8FA79B",
                  segment.size = 0.3, box.padding = 0.45,
                  max.overlaps = Inf, seed = 1) +
  scale_fill_manual(values = FILLS) +
  labs(title    = "Senescence genes whose age trajectory depends on photoexposure",
       subtitle = sprintf("Within-donor comparison across %d senescence-associated genes, 559 donors contributing both sites", NG),
       x = expression("Tissue-by-age interaction  (exposed minus protected slope, log"[2]*" TPM per decade)"),
       y = expression(-log[10]~"(FDR-adjusted "*italic(q)*")"),
       caption = "Each donor serves as their own control, so age, sex, manner of death and every other donor characteristic cancel.") +
  theme_poster() +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 3.6)))

save_fig(f1, "fig36_interaction_volcano", 11, 8)

# ---------------------------------------------------------------------------
# Figure 2 -- age slope at each site
# ---------------------------------------------------------------------------

lim <- max(abs(c(W$beta_prot, W$beta_expo)), na.rm = TRUE) * 1.05

f2 <- ggplot(W, aes(beta_prot, beta_expo)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22",
              colour = "#9AA39E", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "#C9D1CC", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "#C9D1CC", linewidth = 0.3) +
  geom_point(aes(fill = direction), shape = 21, size = 2.7,
             colour = "#FFFFFF", stroke = 0.3) +
  geom_text_repel(data = W[gene %in% LAB], aes(label = gene),
                  size = 3.3, fontface = "bold", colour = INK,
                  min.segment.length = 0, segment.colour = "#8FA79B",
                  segment.size = 0.3, box.padding = 0.4,
                  max.overlaps = Inf, seed = 1) +
  scale_fill_manual(values = FILLS) +
  coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(title    = "Age-related expression of senescence genes at the two skin sites",
       subtitle = sprintf("%d of %d genes change with age at a different rate in sun-exposed skin",
                          nrow(KEEP), NG),
       x = expression("Age slope, sun-protected skin  (log"[2]*" TPM per decade)"),
       y = expression("Age slope, sun-exposed skin  (log"[2]*" TPM per decade)"),
       caption = "Points above the diagonal change faster with age in sun-exposed skin.\nColour comes from the paired within-donor test, not from the distance from the diagonal.") +
  theme_poster() +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 3.6)))

save_fig(f2, "fig36_age_slopes_both_sites", 9, 9.5)

cat("\nfigures in ", FIG, "\n", sep = "")
