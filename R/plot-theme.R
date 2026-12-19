## Shared plotting theme and colors ##
# Source this file in the setup chunk of every vignette:
#   source("R/plot-theme.R")
# so that all figures share one look that matches the website.

# Palette inspired by the Sierra Nevada (same values as theme.scss/styles.css)
sierra <- c(
  pine = "#1f3a2e",      # forest: headings, facet strips
  lake = "#2c5f7c",      # alpine lakes: website accent
  glacier = "#8fb8cf",   # sky and meltwater
  granite = "#a39f96",   # exposed granite
  meadow = "#c99a2e",    # late-summer meadow
  alpenglow = "#c8644a", # evening light on the peaks
  manzanita = "#8e3b2f"  # red manzanita bark
)

# Accent color of the website (--site-accent in styles.css, $primary in theme.scss)
accent_color <- sierra[["lake"]]
deep_color <- sierra[["pine"]]

# Background of the figures: the website's paper color, so plots sit on the page
paper_color <- "#fbfaf6"

# Reference line for the G_ST observed at Castle Peak
castle_peak_color <- sierra[["alpenglow"]]

# Colors for odd- and even-year cohorts. Keep them in sync with the .chip
# classes in styles.css so text and figures use the same colors.
cohort_colors <- c(
  "odd" = sierra[["lake"]],
  "even" = sierra[["alpenglow"]]
)

# Serif font of the figures (PT Serif, close to the website's Source Serif 4).
# Falls back to the generic "serif" family if PT Serif is not installed.
plot_font <- if ("PT Serif" %in% systemfonts::system_fonts()$family) "PT Serif" else "serif"

# theme_minimal (in the serif plot_font) with drawn axes, ticks and faint major grid lines. Faceted plots
# (`facets = TRUE`) get a box around each panel and pine-colored strips.
theme_site <- function(base_size = 11, facets = FALSE, base_family = plot_font) {
  theme <- ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = paper_color, color = NA),
      panel.background = ggplot2::element_rect(fill = paper_color, color = NA),
      panel.grid.major = ggplot2::element_line(color = "#e8e6de", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "black", linewidth = 0.4),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = 0.4),
      axis.ticks.length = ggplot2::unit(3, "pt"),
      axis.text = ggplot2::element_text(color = "grey30"),
      axis.title = ggplot2::element_text(color = "black"),
      legend.title = ggplot2::element_text(color = "black"),
      legend.text = ggplot2::element_text(color = "grey30"),
      plot.title = ggplot2::element_text(color = "black", face = "bold"),
      plot.subtitle = ggplot2::element_text(color = "grey30")
    )

  if (facets) {
    theme <- theme +
      ggplot2::theme(
        axis.line = ggplot2::element_blank(), # the panel border draws the axes
        panel.border = ggplot2::element_rect(
          fill = NA, color = "black", linewidth = 0.5
        ),
        strip.background = ggplot2::element_rect(
          fill = deep_color, color = deep_color
        ),
        strip.text = ggplot2::element_text(
          color = "white", face = "bold", size = ggplot2::rel(0.9),
          margin = ggplot2::margin(4, 4, 4, 4)
        ),
        panel.spacing = ggplot2::unit(8, "pt")
      )
  }

  theme
}

# Make theme_site the default for every ggplot in the session
set_plot_theme <- function(base_size = 11) {
  ggplot2::theme_set(theme_site(base_size = base_size))
  invisible(NULL)
}
