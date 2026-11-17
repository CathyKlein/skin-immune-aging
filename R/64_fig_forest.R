# R/64_fig_forest.R - Panel D: tissue x age interaction, four approaches (ICIM style).
suppressMessages(library(data.table))
source("R/poster_style.R")
x <- fread("results/tables/62_interaction_fdr.csv")
KEEP <- c("Fibroblast" = "Fibroblast",
          "Interfollicular Epidermis" = "Epidermis",
          "log(epidermis/fibroblast)" = "Epidermis / fibroblast\n(log ratio)",
          "Melanocyte" = "Melanocyte")
x <- x[outcome %in% names(KEEP)]
x[, outcome := factor(KEEP[outcome], levels = rev(KEEP))]
x[, method := factor(method, levels = names(COL_METHOD))]
x[, sig := factor(ifelse(q < 0.05, "FDR q < 0.05", "not significant"), levels = c("FDR q < 0.05", "not significant"))]

p <- ggplot(x, aes(x = interaction10, y = outcome, colour = method)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf, fill = COL_TISSUE[["Sun-exposed"]], alpha = 0.06) +
  geom_vline(xintercept = 0, linewidth = 0.5, colour = "#9AA3AB") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.9,
                 position = position_dodge(width = 0.7)) +
  geom_point(aes(shape = sig), size = 3.2, stroke = 1.2, fill = "white",
             position = position_dodge(width = 0.7)) +
  scale_colour_manual(values = COL_METHOD, name = NULL) +
  scale_shape_manual(values = c("FDR q < 0.05" = 16, "not significant" = 21), name = NULL) +
  annotate("text", x = -0.2, y = 4.55, label = "\u2190 exposed falls behind with age", hjust = 0,
           size = 3.3, colour = "#5E6873", family = FONT) +
  annotate("text", x = 0.29, y = 4.55, label = "exposed rises ahead with age \u2192", hjust = 1,
           size = 3.3, colour = COL_TISSUE[["Sun-exposed"]], family = FONT) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  guides(colour = guide_legend(order = 1, nrow = 1), shape = guide_legend(order = 2)) +
  labs(x = "Exposed \u2212 protected difference, change per decade (SD)", y = NULL,
       title = "Sun exposure shifts skin toward the dermis with age",
       subtitle = "559 paired donors (lower leg vs suprapubic) \u00b7 95% CI \u00b7 three deconvolution methods + signature score") +
  theme_poster(12) + theme(panel.grid.major.y = element_blank())

dir.create("results/figures", showWarnings = FALSE)
ggsave("results/figures/D_forest_interaction.pdf", p, width = 8, height = 5, device = cairo_pdf)
ggsave("results/figures/D_forest_interaction.png", p, width = 8, height = 5, dpi = 300, type = "cairo")
cat("written: results/figures/D_forest_interaction.pdf / .png\n")
