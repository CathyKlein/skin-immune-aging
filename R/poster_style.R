# R/poster_style.R - shared colours and theme for all poster figures (ICIM palette)
suppressMessages(library(ggplot2))
COL_METHOD <- c(MuSiC = "#0B4F7C", Bisque = "#C07A3E", BayesPrism = "#13A89E", "Signature score" = "#6D6E71")
COL_TISSUE <- c("Sun-exposed" = "#E2654F", "Protected" = "#8AA6BE")
COL_TEXT  <- "#2F3A44"; COL_PANEL <- "#ECEAE6"
FONT <- if (any(grepl("Source Sans 3", systemfonts::system_fonts()$family))) "Source Sans 3" else "sans"
theme_poster <- function(base = 12) theme_minimal(base_size = base, base_family = FONT) +
  theme(text = element_text(colour = COL_TEXT),
        plot.title = element_text(face = "bold", size = rel(1.2)),
        plot.subtitle = element_text(colour = "#5E6873", size = rel(0.85)),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = COL_PANEL, linewidth = 0.4),
        legend.position = "bottom", plot.background = element_rect(fill = "white", colour = NA))
