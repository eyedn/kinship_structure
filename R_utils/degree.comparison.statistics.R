# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# degree.comparison.statistics.R
# ______________________________________________________________________________


degree.comparison.statistics <- function(summaries) {
  events <- boxes <- counts <- list()
  for (k in seq_along(summaries)) {
    result <- summaries[[k]]
    if (is.null(result$scheme)) next
    for (view in c("active", "newest")) {
      prefix <- if (view == "active") "" else "newest."
      unrelated <- result[[paste0(prefix, "steps")]]
      unrelated <- unrelated[is.infinite(unrelated$degree), ]
      observed <- unrelated$generation[unrelated$count == 0]
      events[[length(events) + 1L]] <- data.frame(
        population.size = result$population.size, scheme = result$scheme,
        view = view, event.generation = if (length(observed)) min(observed)
          else NA_integer_, censored = !length(observed),
        last.generation = max(unrelated$generation))
      for (metric in c("steps", "relationship")) {
        histogram <- result[[paste0(prefix, metric)]]
        histogram <- histogram[histogram$generation ==
                                 max(histogram$generation), ]
        counts[[length(counts) + 1L]] <- data.frame(
          population.size = result$population.size, scheme = result$scheme,
          view = view, metric = metric,
          histogram[c("generation", "degree", "count")])
        boxes[[length(boxes) + 1L]] <- data.frame(
          population.size = result$population.size, scheme = result$scheme,
          view = view, metric = metric,
          generation = max(histogram$generation),
          degree.box.statistics(histogram))
      }
    }
  }
  list(events = do.call(rbind, events), boxes = do.call(rbind, boxes),
       counts = do.call(rbind, counts))
}
