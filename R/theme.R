# Shared plotting style for the analyses.
# Colours: validated colour-blind-safe blue/orange pair.
class_cols <- c(B = "#2a78d6", M = "#eb6834", ALL = "#2a78d6", AML = "#eb6834")

theme_portfolio <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 12, colour = "#0b0b0b"),
      axis.title = ggplot2::element_text(colour = "#52514e"),
      axis.text = ggplot2::element_text(colour = "#52514e"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#ecebe7"),
      legend.position = "top",
      plot.background = ggplot2::element_rect(fill = "#fcfcfb", colour = NA)
    )
}
