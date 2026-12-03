# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# plot.relationship.timeseries.R
# ______________________________________________________________________________


plot.relationship.timeseries <- function(statistics) {
  data <- statistics
  data$series <- ifelse(is.na(data$scheme), "Historical scheme unspecified",
    ifelse(data$scheme == "monogamous", "Monogamous",
           "Not strictly monogamous"))
  palette <- c("Monogamous" = "#BA63A6",
    "Not strictly monogamous" = "#499EA2",
    "Historical scheme unspecified" = "grey50")
  plots <- list()
  for (metric in c("unrelated.percentage", "modal.degree")) {
    plot <- ggplot2::ggplot(data, ggplot2::aes(
      generation, .data[[metric]], colour = series, group = combination)) +
      ggplot2::geom_line(na.rm = TRUE) +
      ggplot2::geom_point(na.rm = TRUE) +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::facet_wrap(~population.size, labeller = "label_both") +
      ggplot2::labs(x = "Generation", colour = "Mating scheme",
        y = if (metric == "modal.degree") "Modal finite relationship degree"
          else "Unrelated active pairs (%)",
        caption = if (metric == "modal.degree") paste(
          "Smallest tied mode shown; NA when no related pairs exist.",
          "A constant mode does not establish distributional stabilization.")
          else "All unordered distinct pairs in the active rolling population.") +
      theme.manuscript()
    plots[[if (metric == "modal.degree") "relationship_mode_timeseries" else
      "unrelated_percentage_timeseries"]] <- plot
  }
  plots
}
