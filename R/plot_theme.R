# Shared look of all probGLS plots ---------------------------------------------
#
# All plots are drawn with ggplot2 and use the same colours and the same theme.
# Every plotting function draws its plot and returns the ggplot object
# invisibly, so that it can be changed or saved afterwards, e.g.
#
#   p <- plot_map(pr)
#   p + ggplot2::labs(title = "Bird 1")
#   ggplot2::ggsave("bird_1.png", p)

# colours of the things shown (told apart also by people with colour vision deficiency)
PLOT_COLOURS <- c(blue   = "#257de0",
                  orange = "#f47230",
                  aqua   = "#00b894",
                  yellow = "#f2a600",
                  violet = "#6a4ce2",
                  red    = "#ec4647")

# colours of text, axes and background elements
PLOT_INK <- c(text      = "#191919",   # titles and labels
              secondary = "#666666",   # axis text, legends, reference lines
              axis      = "#c2c2c2",   # axis lines and ticks
              grid      = "#e7e7e7",   # grid lines, land
              white     = "#ffffff")


#' Internal function with the ggplot2 theme used by all probGLS plots
#'
#' A quiet theme: thin solid grid lines, grey axis text and the legend above the plot.
#' @param base_size base font size in points
#' @return A ggplot2 theme
#' @noRd


theme_probGLS <- function(base_size = 11){

  theme_minimal(base_size = base_size) +
    theme(text                  = element_text(colour = PLOT_INK[["text"]]),
          axis.text             = element_text(colour = PLOT_INK[["secondary"]]),
          axis.title            = element_text(colour = PLOT_INK[["secondary"]]),
          axis.ticks            = element_line(colour = PLOT_INK[["axis"]], linewidth = 0.3),
          panel.grid.major      = element_line(colour = PLOT_INK[["grid"]], linewidth = 0.3),
          panel.grid.minor      = element_blank(),
          strip.text            = element_text(colour = PLOT_INK[["secondary"]], size = rel(1)),
          legend.position       = "top",
          legend.justification  = "left",
          legend.title          = element_text(colour = PLOT_INK[["secondary"]], size = rel(0.9)),
          legend.text           = element_text(colour = PLOT_INK[["secondary"]], size = rel(0.9)),
          legend.key.height     = unit(0.9, "lines"),
          legend.margin         = margin(0, 0, 0, 0),
          plot.title            = element_text(face = "bold", size = rel(1.1)),
          plot.subtitle         = element_text(colour = PLOT_INK[["secondary"]]),
          plot.caption          = element_text(colour = PLOT_INK[["secondary"]], hjust = 0),
          plot.title.position   = "plot",
          plot.caption.position = "plot")
}
