# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# plot.relationship.snapshots.R
# ______________________________________________________________________________


plot.relationship.snapshots <- function(summaries) {
  selected <- Filter(function(result) {
    !is.null(result$population.size) && result$population.size == 1000 &&
      identical(result$scheme, "monogamous")
  }, summaries)
  if (!length(selected)) return(list())
  result <- selected[[1]]
  generations <- c(0L, 5L, 10L)
  data <- result$relationship[
    result$relationship$generation %in% generations, ]
  data$scheme <- result$scheme
  data$population.size <- result$population.size
  categories <- sort(unique(data$degree))
  data$category <- factor(data$degree, levels = categories,
    labels = ifelse(is.infinite(categories), "Unrelated", categories))
  data$percentage <- 100 * data$proportion
  data$panel <- factor(paste0("G", data$generation),
    levels = paste0("G", generations))
  missing <- data.frame(panel = factor(
    setdiff(generations, data$generation), levels = generations,
    labels = paste0("G", generations)))
  missing$category <- factor(rep("Unrelated", nrow(missing)),
    levels = levels(data$category))
  missing$percentage <- rep(50, nrow(missing))
  plot <- ggplot2::ggplot(data, ggplot2::aes(category, percentage)) +
    ggplot2::geom_col(width = 0.9, fill = "#BA63A6") +
    ggplot2::geom_point(data = data[data$count == 0, ],
      ggplot2::aes(y = 0), shape = 3, size = 1.2) +
    ggplot2::geom_text(data = missing,
      ggplot2::aes(category, percentage), label = "Generation unavailable",
      size = 4, hjust = 1, inherit.aes = FALSE) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(trans = scales::log1p_trans(),
      limits = c(0, 100), breaks = c(0, 5, 10, 25, 50, 75, 100),
      expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::facet_wrap(~panel, nrow = 1, drop = FALSE) +
    ggplot2::labs(x = "Closest-relationship degree",
      y = "Percentage of active pairs\n(log1p scale)",
      caption = "+ marks zero-count categories") +
    theme.manuscript()
  list(relationship_snapshots_n1000 = plot)
}
