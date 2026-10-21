# R/09_fig_reference_poster.R
# Poster version of the reference composition figure.
# Run from the repository root:  source("R/09_fig_reference_poster.R")

library(ggplot2)

d <- read.csv("results/tables/reference_composition.csv", stringsAsFactors = FALSE)

IMM <- "#2a78d6"; LC <- "#1baf7a"; STR <- "#9d9c96"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUT <- "#8a8a84"; SURF <- "#fcfcfb"
XMIN <- 700

d$key <- ifelse(d$group == "Langerhans cell", "Langerhans cell",
                ifelse(d$compartment == "immune", "Immune", "Structural"))
d$key <- factor(d$key, levels = c("Immune", "Langerhans cell", "Structural"))

d$panel <- ifelse(d$compartment == "immune",
                  "Immune  (10 types)", "Structural  (9 types)")

d <- d[order(d$available), ]
d$group <- factor(d$group, levels = d$group)

d$lab  <- format(d$available, big.mark = ",", trim = TRUE)
d$size <- ifelse(d$group == "Langerhans cell", 5.2, 3.4)

p <- ggplot(d, aes(y = group)) +
  geom_segment(aes(x = XMIN, xend = available, yend = group),
               colour = "#dedcd6", linewidth = 0.45) +
  geom_point(aes(x = available, colour = key, size = size)) +
  geom_text(data = subset(d, group != "Langerhans cell"),
            aes(x = available, label = lab), hjust = -0.35,
            size = 3.2, colour = MUT) +
  geom_text(data = subset(d, group == "Langerhans cell"),
            aes(x = available, label = lab), hjust = -0.35,
            size = 3.4, colour = INK, fontface = "bold") +
  facet_wrap(~ panel, scales = "free_y", ncol = 2) +
  scale_x_log10(limits = c(XMIN, 2e6),
                breaks = c(1e3, 1e4, 1e5),
                labels = c("1k", "10k", "100k")) +
  scale_colour_manual(values = c("Immune" = IMM,
                                 "Langerhans cell" = LC,
                                 "Structural" = STR), guide = "none") +
  scale_size_identity() +
  labs(title    = "A skin-specific deconvolution reference",
       subtitle = "819,000 cells from 159 donors, resolved to 19 cell types",
       x = "cells in the reference", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    plot.background    = element_rect(fill = SURF, colour = NA),
    panel.background   = element_rect(fill = SURF, colour = NA),
    panel.grid         = element_blank(),
    panel.grid.major.x = element_line(colour = "#f0eeea", linewidth = 0.4),
    panel.spacing.x    = unit(2.6, "lines"),
    strip.text         = element_text(hjust = 0, face = "bold", size = 13,
                                      colour = INK, margin = margin(b = 10)),
    axis.text.y        = element_text(colour = INK2, size = 11.5),
    axis.text.x        = element_text(colour = MUT, size = 10),
    axis.title.x       = element_text(colour = MUT, size = 10,
                                      margin = margin(t = 10)),
    axis.ticks         = element_blank(),
    plot.title         = element_text(face = "bold", size = 17, colour = INK),
    plot.subtitle      = element_text(size = 11.5, colour = INK2,
                                      margin = margin(b = 16)),
    plot.margin        = margin(18, 26, 14, 14))

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/reference_poster.png", p,
       width = 10.5, height = 5.4, dpi = 320, bg = SURF)
ggsave("results/figures/reference_poster.pdf", p, device = cairo_pdf,
       width = 10.5, height = 5.4, bg = SURF)
cat("wrote results/figures/reference_poster.{png,pdf}\n")
p