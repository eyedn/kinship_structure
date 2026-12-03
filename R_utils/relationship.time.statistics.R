# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# relationship.time.statistics.R
# ______________________________________________________________________________


relationship.time.statistics <- function(summaries) {
  rows <- list()
  for (name in names(summaries)) {
    result <- summaries[[name]]
    for (generation in result$generations$generation) {
      histogram <- result$relationship[
        result$relationship$generation == generation, ]
      finite <- histogram[is.finite(histogram$degree) & histogram$count > 0, ]
      modes <- sort(finite$degree[finite$count == max(c(0, finite$count))])
      total <- sum(histogram$count)
      unrelated <- sum(histogram$count[is.infinite(histogram$degree)])
      rows[[length(rows) + 1L]] <- data.frame(combination = name,
        population.size = if (is.null(result$population.size))
          as.numeric(sub("^N_", "", name)) else result$population.size,
        scheme = if (is.null(result$scheme)) NA_character_ else result$scheme,
        generation = generation,
        active.size = result$generations$active.size[
          result$generations$generation == generation],
        pair.count = total, unrelated.count = unrelated,
        unrelated.percentage = if (total > 0) 100 * unrelated / total else NA,
        modal.degree = if (length(modes)) min(modes) else NA_real_,
        modal.degrees = if (length(modes)) paste(modes, collapse = ",") else NA)
    }
  }
  do.call(rbind, rows)
}
