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
  data <- statistics[statistics$population.size %in% c(100, 1000, 10000) &
    statistics$generation %in% 0:24, ]
  if (!nrow(data)) return(list())
  data$series <- ifelse(is.na(data$scheme), "Historical scheme unspecified",
    ifelse(data$scheme == "monogamous", "Monogamous",
           "Not strictly monogamous"))
  data$population <- factor(data$population.size,
    levels = c(100, 1000, 10000), labels = c("N = 100", "N = 1,000",
      "N = 10,000"))
  palette <- c("Monogamous" = "#BA63A6",
    "Not strictly monogamous" = "#499EA2",
    "Historical scheme unspecified" = "grey50")
  plots <- list()
  for (metric in c("modal.degree", "unrelated.percentage")) {
    plot <- ggplot2::ggplot(data, ggplot2::aes(
      generation, .data[[metric]], colour = series, group = combination)) +
      ggplot2::geom_line(na.rm = TRUE) +
      ggplot2::geom_point(na.rm = TRUE) +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::scale_x_continuous(limits = c(0, 24),
        breaks = c(0, 5, 10, 15, 20, 24)) +
      ggplot2::facet_wrap(~population, nrow = 1) +
      ggplot2::labs(x = "Generation", colour = "Mating scheme",
        y = if (metric == "modal.degree") "Modal finite relationship degree"
          else "Unrelated active pairs (%)",
        caption = if (metric == "modal.degree") paste(
          "Smallest tied finite mode shown; NA when no related pairs exist.",
          "A constant mode does not establish distributional stabilization.",
          sep = "\n") else
          "All unordered distinct pairs in the active rolling population.") +
      theme.manuscript()
    plots[[if (metric == "modal.degree") "relationship_mode_timeseries" else
      "unrelated_percentage_timeseries"]] <- plot
  }
  plots
}
