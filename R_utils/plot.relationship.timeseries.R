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
  data <- statistics[statistics$population.size == 1000, ]
  if (!nrow(data)) return(list())
  data$series <- ifelse(is.na(data$scheme), "Historical scheme unspecified",
    ifelse(data$scheme == "monogamous", "Monogamous",
           "Not strictly monogamous"))
  palette <- c("Monogamous" = "#BA63A6",
    "Not strictly monogamous" = "#499EA2",
    "Historical scheme unspecified" = "grey50")
  labels <- c("Modal finite relationship degree", "Unrelated active pairs (%)")
  data <- rbind(
    transform(data, metric = labels[1], value = modal.degree),
    transform(data, metric = labels[2], value = unrelated.percentage))
  data$metric <- factor(data$metric, levels = labels)
  plot <- ggplot2::ggplot(data, ggplot2::aes(
    generation, value, colour = series, group = combination)) +
    ggplot2::geom_line(na.rm = TRUE) +
    ggplot2::geom_point(na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::facet_wrap(~metric, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = "Generation", y = NULL, colour = "Mating scheme",
      title = "Relationship summaries; N = 1,000",
      caption = paste(
        "Smallest tied finite mode shown; NA when no related pairs exist.",
        "A constant mode does not establish distributional stabilization.",
        "Unrelated percentage uses all unordered distinct active pairs.",
        sep = "\n")) +
    theme.manuscript() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 18))
  list(relationship_timeseries_n1000 = plot)
}
