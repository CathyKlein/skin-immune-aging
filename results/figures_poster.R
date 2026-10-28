# Figures for the senescence gene census and the senotherapeutic target panel
# Paths are absolute so this runs regardless of the working directory.

for (p in c("ggplot2", "ggrepel", "data.table")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2); library(ggrepel); library(data.table)

ROOT <- "/Users/catherineklein/projects/skin-immune-aging"
OUT  <- file.path(ROOT, "results", "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

BLUE  <- "#2563A8"
ORANGE<- "#C2410C"
GREY  <- "#9CA3AF"
INK   <- "#1F2328"

## ====================================================== Figure 1: volcano
d <- fread(file.path(ROOT, "results/tables/senescence_gene_census.csv"))
d <- d[!is.na(q)]
d[, dir := fifelse(q < 0.05 & slope > 0, "up",
                   fifelse(q < 0.05 & slope < 0, "down", "ns"))]
d[, nlp := -log10(p)]

n_up   <- d[dir == "up",   .N]
n_down <- d[dir == "down", .N]
cut_p  <- d[q < 0.05, max(p)]

LAB <- c("CDKN2A", "MDM2", "CXCL10", "STAT1", "IL1A", "GDF15", "VEGFA",
         "SMURF2", "CCNE2", "ATM", "CDKN2B", "WNT2", "CBX2")

p1 <- ggplot(d, aes(slope, nlp)) +
  geom_hline(yintercept = -log10(cut_p), linetype = "22",
             colour = GREY, linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_point(data = d[dir == "ns"], colour = GREY, alpha = 0.45, size = 1.6) +
  geom_point(data = d[dir == "down"], colour = BLUE, size = 2.6) +
  geom_point(data = d[dir == "up"],   colour = ORANGE, size = 2.6) +
  geom_text_repel(data = d[gene %in% LAB],
                  aes(label = gene,
                      colour = fifelse(dir == "up", ORANGE,
                                       fifelse(dir == "down", BLUE, GREY))),
                  size = 3.1, fontface = "bold", seed = 42,
                  min.segment.length = 0, segment.size = 0.3,
                  box.padding = 0.45, max.overlaps = 30, show.legend = FALSE) +
  scale_colour_identity() +
  annotate("text", x = max(d$slope) * 0.95, y = -log10(cut_p) + 0.18,
           label = "FDR 5%", hjust = 1, size = 3, colour = GREY) +
  annotate("text", x = min(d$slope), y = max(d$nlp),
           label = sprintf("%d genes rise\n%d fall\n%d tested",
                           n_up, n_down, nrow(d)),
           hjust = 0, vjust = 1, size = 3.4, colour = INK, fontface = "bold") +
  labs(x = "change with age (log2 TPM per decade, fully adjusted)",
       y = expression(-log[10]~italic(p)),
       title = "Age-associated expression of senescence genes in sun-protected skin
373 genes from five published senescence sets · 651 donors",
       subtitle = "Adjusted for sex, manner of death, ischemic time and RNA integrity") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#E8E8E6", linewidth = 0.3),
        plot.title = element_text(face = "bold", size = 12.5),
        plot.subtitle = element_text(colour = GREY, size = 9.5),
        axis.title = element_text(colour = GREY, size = 9.5),
        plot.background = element_rect(fill = "#FCFCFB", colour = NA),
        panel.background = element_rect(fill = "#FCFCFB", colour = NA))

ggsave(file.path(OUT, "senescence_volcano.png"), p1,
       width = 8.2, height = 5.6, dpi = 300, bg = "#FCFCFB")
ggsave(file.path(OUT, "senescence_volcano.pdf"), p1,
       width = 8.2, height = 5.6, device = cairo_pdf, bg = "#FCFCFB")
cat(sprintf("volcano: %d up, %d down, p cutoff %.4g\n", n_up, n_down, cut_p))

## ============================================ Figure 2: drug target panel
t <- fread(file.path(ROOT, "results/tables/senotherapeutic_targets_v2.csv"))

t[, sig := q_age < 0.05]
t[, lab := paste0(gene, "   ", target)]
setorder(t, age)
t[, lab := factor(lab, levels = lab)]
t[, `:=`(lo = age - 1.96 * age_se,
         hi = age + 1.96 * age_se)]

pad <- diff(range(c(t$lo, t$hi))) * 0.02

p2 <- ggplot(t, aes(x = age, y = lab)) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.5) +
  geom_segment(aes(x = lo, xend = hi, y = lab, yend = lab,
                   colour = fifelse(sig, ORANGE, GREY)),
               linewidth = 0.9, lineend = "round") +
  geom_point(aes(colour = fifelse(sig, ORANGE, GREY),
                 size  = fifelse(sig, 3.2, 2.2))) +
  geom_text(data = t[sig == TRUE],
            aes(x = hi + pad, label = sprintf("q = %.0e", q_age)),
            hjust = 0, size = 3, colour = ORANGE, fontface = "bold") +
  scale_colour_identity() +
  scale_size_identity() +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(
    x = "change with age (log2 TPM per decade, fully adjusted)",
    y = NULL,
    title = "Age-associated expression of senolytic and senomorphic target genes",
    subtitle = "Targets of published compound classes \u00b7 Benjamini-Hochberg across the full panel"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#E8E8E6", linewidth = 0.3),
        axis.text.y        = element_text(size = 8.2, colour = INK),
        plot.title         = element_text(face = "bold", size = 12.5),
        plot.subtitle      = element_text(colour = GREY, size = 9.5),
        axis.title         = element_text(colour = GREY, size = 9.5),
        plot.background    = element_rect(fill = "#FCFCFB", colour = NA),
        panel.background   = element_rect(fill = "#FCFCFB", colour = NA))

ggsave(file.path(OUT, "senotherapeutic_targets.png"), p2,
       width = 9.4, height = 9.0, dpi = 300, bg = "#FCFCFB")
ggsave(file.path(OUT, "senotherapeutic_targets.pdf"), p2,
       width = 9.4, height = 9.0, device = cairo_pdf, bg = "#FCFCFB")
cat("written to", OUT, "\n")

# Photoexposure difference by sex: does one sex show larger differences?
for (p in c("ggplot2","data.table","ggrepel")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2); library(data.table)

ROOT <- "/Users/catherineklein/projects/skin-immune-aging"
OUT  <- file.path(ROOT, "results", "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

BLUE <- "#2563A8"; ORANGE <- "#C2410C"; GREY <- "#9CA3AF"; INK <- "#1F2328"

## ---- rebuild the within-donor differences ----------------------------
d <- fread(file.path(ROOT, "results/tables/skin_both_scores.csv"))
d <- d[PAIRED == TRUE]

SKIP <- c("SAMPID","TISSUE","SUBJID","PAIRED","SMTSD","AGE","SEX","SEXF",
          "DTHHRDY","SMTSISCH","SMRIN","SMEXNCRT","SMRRNART","SMDPMPRT",
          "SMMAPRT","SM3PBMD","SMGNSDTC","AGE_MID")
SCORES <- setdiff(names(d), SKIP)

for (k in SCORES) {
  v <- d[[k]]
  set(d, j = k, value = (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))
}

ex <- d[TISSUE == "exposed"];  pr <- d[TISSUE == "protected"]
setkey(ex, SUBJID); setkey(pr, SUBJID)
stopifnot(identical(ex$SUBJID, pr$SUBJID))

D <- data.table(
  SEXF   = factor(ifelse(ex$SEX == 2, "Women", "Men"), levels = c("Women","Men")),
  d_RIN  = ex$SMRIN - pr$SMRIN,
  d_isch = ex$SMTSISCH - pr$SMTSISCH)
for (k in SCORES) D[[k]] <- ex[[k]] - pr[[k]]
cat("donors:", nrow(D), " women:", sum(D$SEXF == "Women"),
    " men:", sum(D$SEXF == "Men"), "\n")

## ---- per-sex effect, and the test that they differ -------------------
fit1 <- function(k) {
  dd <- copy(D); dd[, Y := dd[[k]]]
  m <- lm(Y ~ 0 + SEXF + d_RIN + d_isch, data = dd)   # one term per sex
  s <- summary(m)$coefficients
  mm <- lm(Y ~ SEXF + d_RIN + d_isch, data = dd)      # test of the difference
  sm <- summary(mm)$coefficients
  data.table(outcome = k,
             sex = c("Women","Men"),
             est = c(s["SEXFWomen",1], s["SEXFMen",1]),
             se  = c(s["SEXFWomen",2], s["SEXFMen",2]),
             p_diff = sm["SEXFMen", 4])
}
R <- rbindlist(lapply(SCORES, fit1))
R[, `:=`(lo = est - 1.96*se, hi = est + 1.96*se)]

## ---- tidy labels and ordering ----------------------------------------
R[, label := outcome]
R[, label := sub("__full$", "", label)]
R[, label := sub("^gene_", "", label)]
R[, label := sub("REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
                 "Reactome SASP", label)]
R[, label := sub("REACTOME_CELLULAR_SENESCENCE", "Reactome senescence", label)]
R[, label := sub("SAUL_SEN_MAYO", "SenMayo", label)]
R[, label := sub("FRIDMAN_SENESCENCE_UP", "Fridman up", label)]
R[, label := sub("FRIDMAN_SENESCENCE_DN", "Fridman down", label)]
R[, label := sub("TOTAL_immune", "TOTAL immune", label)]
R[, label := sub("TOTAL_structural", "TOTAL structural", label)]

ord <- R[, .(m = mean(est)), by = label][order(m)]
R[, label := factor(label, levels = ord$label)]

# BH over the sex-difference test, one per outcome
pd <- unique(R[, .(label, p_diff)])
pd[, q_diff := p.adjust(p_diff, "BH")]
R <- merge(R, pd[, .(label, q_diff)], by = "label")
R[, star := ifelse(q_diff < 0.05, "*", "")]

cat("\noutcomes where the photoexposure difference differs by sex (q < 0.05):\n")
print(unique(R[q_diff < 0.05, .(label, q_diff = signif(q_diff,3))]))

## ---- figure -----------------------------------------------------------
p <- ggplot(R, aes(x = est, y = label, colour = sex)) +
  geom_vline(xintercept = 0, colour = GREY, linewidth = 0.5) +
  geom_segment(data = dcast(R, label ~ sex, value.var = "est"),
               aes(x = Women, xend = Men, y = label, yend = label),
               inherit.aes = FALSE, colour = GREY, linewidth = 0.6, alpha = 0.6) +
  geom_segment(aes(x = lo, xend = hi, yend = label),
               linewidth = 0.8, alpha = 0.75, lineend = "round") +
  geom_point(size = 2.8) +
  geom_text(data = unique(R[, .(label, star, x = max(R$hi))]),
            aes(x = x + 0.06, y = label, label = star),
            inherit.aes = FALSE, colour = INK, size = 6, vjust = 0.75) +
  scale_colour_manual(values = c(Women = BLUE, Men = ORANGE), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.12))) +
  labs(
    x = "within-donor difference, sun-exposed minus sun-protected (SD)",
    y = NULL,
    title = "Photoexposure-associated differences in skin signatures, by sex",
    subtitle = "559 donors contributing both tissues \u00b7 adjusted for within-donor differences in RNA integrity and ischemic time \u00b7 * q < 0.05 for a sex difference"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#E8E8E6", linewidth = 0.3),
        legend.position = "top", legend.justification = "left",
        axis.text.y = element_text(size = 8.8, colour = INK),
        plot.title = element_text(face = "bold", size = 12.5),
        plot.subtitle = element_text(colour = GREY, size = 8.6),
        axis.title = element_text(colour = GREY, size = 9.5),
        plot.background = element_rect(fill = "#FCFCFB", colour = NA),
        panel.background = element_rect(fill = "#FCFCFB", colour = NA))

ggsave(file.path(OUT, "photoexposure_by_sex.png"), p,
       width = 9.6, height = 8.4, dpi = 300, bg = "#FCFCFB")
ggsave(file.path(OUT, "photoexposure_by_sex.pdf"), p,
       width = 9.6, height = 8.4, device = cairo_pdf, bg = "#FCFCFB")
cat("written to", OUT, "\n")

# ---------------------------------------------
# Photoexposure difference by cell type and sex, grouped-boxplot layout
for (p in c("ggplot2","data.table")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2); library(data.table)

ROOT <- "/Users/catherineklein/projects/skin-immune-aging"
OUT  <- file.path(ROOT, "results", "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

BLUE <- "#2563A8"; ORANGE <- "#C2410C"; GREY <- "#9CA3AF"; INK <- "#1F2328"

## ---- per-donor differences -------------------------------------------
d <- fread(file.path(ROOT, "results/tables/skin_both_scores.csv"))
d <- d[PAIRED == TRUE]
SKIP <- c("SAMPID","TISSUE","SUBJID","PAIRED","SMTSD","AGE","SEX","SEXF",
          "DTHHRDY","SMTSISCH","SMRIN","SMEXNCRT","SMRRNART","SMDPMPRT",
          "SMMAPRT","SM3PBMD","SMGNSDTC","AGE_MID")
SCORES <- setdiff(names(d), SKIP)
for (k in SCORES) {
  v <- d[[k]]
  set(d, j = k, value = (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))
}
ex <- d[TISSUE == "exposed"]; pr <- d[TISSUE == "protected"]
setkey(ex, SUBJID); setkey(pr, SUBJID)
stopifnot(identical(ex$SUBJID, pr$SUBJID))

D <- data.table(
  SEXF   = factor(ifelse(ex$SEX == 2, "Women", "Men"), levels = c("Women","Men")),
  d_RIN  = ex$SMRIN - pr$SMRIN,
  d_isch = ex$SMTSISCH - pr$SMTSISCH)
for (k in SCORES) D[[k]] <- ex[[k]] - pr[[k]]

## ---- which signatures to show (edit this line to change the panel) ----
SHOW <- c("TOTAL_immune","CD4+ T cell","CD8+ T cell","Other T cell",
          "B lineage","NK cell","Monocyte","Macrophage","cDC",
          "Langerhans cell","Mast cell")
NICE <- c("Total immune","CD4+ T","CD8+ T","Other T","B lineage","NK",
          "Monocyte","Macrophage","cDC","Langerhans","Mast cell")

## ---- does the difference differ by sex? -------------------------------
sexq <- rbindlist(lapply(SHOW, function(k) {
  dd <- copy(D); dd[, Y := dd[[k]]]
  s <- summary(lm(Y ~ SEXF + d_RIN + d_isch, data = dd))$coefficients
  data.table(outcome = k, p = s["SEXFMen", 4])
}))
sexq[, q := p.adjust(p, "BH")]
sexq[, star := fifelse(q < 0.001, "***", fifelse(q < 0.01, "**",
                                                 fifelse(q < 0.05, "*", "")))]
cat("sex difference in the photoexposure effect:\n")
print(sexq[, .(outcome, p = signif(p,3), q = signif(q,3), star)])

## ---- long format -------------------------------------------------------
L <- melt(D[, c("SEXF", SHOW), with = FALSE], id.vars = "SEXF",
          variable.name = "outcome", value.name = "delta")
L[, cell := factor(NICE[match(outcome, SHOW)], levels = NICE)]
sexq[, cell := factor(NICE[match(outcome, SHOW)], levels = NICE)]

ytop <- L[, max(delta, na.rm = TRUE)]
ann  <- sexq[star != ""]
ann[, y := ytop * 0.92]

p <- ggplot(L, aes(cell, delta, fill = SEXF)) +
  geom_hline(yintercept = 0, colour = INK, linewidth = 0.5) +
  geom_boxplot(outlier.colour = GREY, outlier.size = 0.7, outlier.alpha = 0.5,
               width = 0.68, linewidth = 0.35, colour = "#3A3A3A") +
  { if (nrow(ann))
    geom_text(data = ann, aes(x = cell, y = y, label = star),
              inherit.aes = FALSE, size = 5.5, colour = INK) } +
  scale_fill_manual(values = c(Women = BLUE, Men = ORANGE), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.10))) +
  labs(
    x = NULL,
    y = "sun-exposed minus sun-protected (SD)",
    title = "Photoexposure-associated differences in immune signatures, by sex",
    subtitle = "Within-donor differences in 559 donors contributing both tissues \u00b7 above zero = higher in sun-exposed skin \u00b7 stars mark a sex difference at FDR 5%"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#E8E8E6", linewidth = 0.3),
        legend.position = "top", legend.justification = "left",
        axis.text.x = element_text(size = 9.5, colour = INK, angle = 25, hjust = 1),
        axis.text.y = element_text(size = 8.8, colour = GREY),
        plot.title = element_text(face = "bold", size = 12.5),
        plot.subtitle = element_text(colour = GREY, size = 8.6),
        axis.title = element_text(colour = GREY, size = 9.5),
        plot.background = element_rect(fill = "#FCFCFB", colour = NA),
        panel.background = element_rect(fill = "#FCFCFB", colour = NA))

ggsave(file.path(OUT, "photoexposure_boxplots_by_sex.png"), p,
       width = 10.2, height = 5.2, dpi = 300, bg = "#FCFCFB")
ggsave(file.path(OUT, "photoexposure_boxplots_by_sex.pdf"), p,
       width = 10.2, height = 5.2, device = cairo_pdf, bg = "#FCFCFB")
cat("written to", OUT, "\n")

# ----------------------------
# Immune signatures by age bracket, within one sex and one tissue
# Immune signatures by age bracket, within one sex and one tissue
for (p in c("ggplot2","data.table")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2); library(data.table)

ROOT <- "/Users/catherineklein/projects/skin-immune-aging"
OUT  <- file.path(ROOT, "results", "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- the two choices --------------------------------------------------
WHO  <- "Women"       # "Women" or "Men"
SITE <- "exposed"   # "protected" or "exposed"
## -----------------------------------------------------------------------

INK <- "#1F2328"; GREY <- "#9CA3AF"
AGERAMP  <- c("#D2E2F2","#ACC8E2","#85ABD0","#5E8CBB","#3A6CA2","#1C4C7D")
BRACKETS <- c("20-29","30-39","40-49","50-59","60-69","70-79")

d <- fread(file.path(ROOT, "results/tables/skin_both_scores.csv"))
d <- d[TISSUE == SITE]
d[, SEXF := ifelse(SEX == 2, "Women", "Men")]
d <- d[SEXF == WHO]
d[, AGE_MID := as.numeric(substr(AGE, 1, 2)) + 5]
d[, HARDY := factor(DTHHRDY)]
cat(WHO, "in", SITE, "skin:", nrow(d), "samples\n")
print(table(d$AGE))

SHOW <- c("TOTAL_immune","CD4+ T cell","CD8+ T cell","Other T cell",
          "B lineage","NK cell","Monocyte","Macrophage","cDC",
          "Langerhans cell","Mast cell")
NICE <- c("Total immune","CD4+ T","CD8+ T","Other T","B lineage","NK",
          "Monocyte","Macrophage","cDC","Langerhans","Mast cell")

## ---- adjust for the technical covariates, then standardise ------------
adj <- function(k) {
  f <- lm(as.formula(sprintf("`%s` ~ HARDY + SMTSISCH + SMRIN", k)),
          data = d, na.action = na.exclude)
  v <- residuals(f) + mean(d[[k]], na.rm = TRUE)
  as.numeric(scale(v))
}
Z <- as.data.table(lapply(SHOW, adj)); setnames(Z, SHOW)
Z[, AGE := d$AGE]

## ---- age effect within this group -------------------------------------
res <- rbindlist(lapply(SHOW, function(k) {
  dd <- copy(d); dd[, Y := Z[[k]]]
  s <- summary(lm(Y ~ AGE_MID + HARDY + SMTSISCH + SMRIN,
                  data = dd))$coefficients["AGE_MID", ]
  data.table(outcome = k, slope = s[1] * 10, p = s[4])
}))
res[, q := p.adjust(p, "BH")]
res[, star := fifelse(q < 0.001, "***", fifelse(q < 0.01, "**",
                                                fifelse(q < 0.05, "*", "")))]
cat("\nage effect (SD per decade) in", WHO, "-", SITE, "skin\n")
print(res[, .(outcome, slope = round(slope, 3), p = signif(p, 3),
              q = signif(q, 3), star)])

## ---- long format --------------------------------------------------------
L <- melt(Z, id.vars = "AGE", variable.name = "outcome", value.name = "score")
L[, cell := factor(NICE[match(outcome, SHOW)], levels = NICE)]
L[, AGE  := factor(AGE, levels = BRACKETS)]
res[, cell := factor(NICE[match(outcome, SHOW)], levels = NICE)]

ann <- res[star != ""]
if (nrow(ann)) ann[, y := L[, max(score, na.rm = TRUE)] * 0.94]

nlab <- d[, .N, by = AGE][order(match(AGE, BRACKETS))]
sub <- paste0(WHO, " only \u00b7 ", SITE, " skin \u00b7 n = ",
              paste(sprintf("%s:%d", nlab$AGE, nlab$N), collapse = "  "),
              " \u00b7 adjusted for manner of death, ischemic time and RNA integrity")

p <- ggplot(L, aes(cell, score, fill = AGE)) +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.4) +
  geom_boxplot(outlier.colour = GREY, outlier.size = 0.6, outlier.alpha = 0.45,
               width = 0.78, linewidth = 0.3, colour = "#3A3A3A") +
  { if (nrow(ann))
    geom_text(data = ann, aes(x = cell, y = y, label = star),
              inherit.aes = FALSE, size = 5.5, colour = INK) } +
  scale_fill_manual(values = AGERAMP, name = "Age") +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.10))) +
  labs(x = NULL, y = "adjusted signature score (SD)",
       title = sprintf("Immune signatures across age brackets in %s", tolower(WHO)),
       subtitle = sub) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#E8E8E6", linewidth = 0.3),
        legend.position = "right",
        axis.text.x = element_text(size = 9.5, colour = INK, angle = 25, hjust = 1),
        axis.text.y = element_text(size = 8.8, colour = GREY),
        plot.title    = element_text(face = "bold", size = 12.5),
        plot.subtitle = element_text(colour = GREY, size = 8.2),
        axis.title    = element_text(colour = GREY, size = 9.5),
        plot.background  = element_rect(fill = "#FCFCFB", colour = NA),
        panel.background = element_rect(fill = "#FCFCFB", colour = NA))

fn <- sprintf("immune_by_age_%s_%s", tolower(WHO), SITE)
ggsave(file.path(OUT, paste0(fn, ".png")), p,
       width = 11.0, height = 5.2, dpi = 300, bg = "#FCFCFB")
ggsave(file.path(OUT, paste0(fn, ".pdf")), p,
       width = 11.0, height = 5.2, device = cairo_pdf, bg = "#FCFCFB")
cat("\nwritten:", file.path(OUT, paste0(fn, ".png")), "\n")