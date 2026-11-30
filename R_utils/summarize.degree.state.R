# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# summarize.degree.state.R
# ______________________________________________________________________________


summarize.degree.state <- function(state, metric = "steps",
                                   view = "active") {
  counts <- numeric(256L)
  # Each tabulation is bounded by a tile; double totals exceed 2^31 safely.
  view <- match.arg(view, c("active", "newest"))
  generation <- max(state$individuals$generation)
  keys <- ls(state$tiles, all.names = TRUE)
  if (view == "newest") {
    newest <- vapply(Filter(function(x) x$generation == generation,
                            state$blocks), `[[`, character(1), "key")
    keys <- keys[vapply(strsplit(keys, ":", fixed = TRUE),
      function(x) all(x %in% newest), logical(1))]
  }
  for (key in keys) {
    values <- get(key, envir = state$tiles, inherits = FALSE)[[metric]]
    counts <- accumulate.degree.counts(counts, values)
  }
  if (counts[1] != 0) stop("Self-values found in distinct pair storage")
  n <- if (view == "active") nrow(state$individuals) else
    sum(state$individuals$generation == generation)
  total <- choose(as.double(n), 2)
  if (sum(counts) != total) stop("Pair count mismatch")
  generation <- max(state$individuals$generation)
  data.frame(generation = generation, label = paste0("G", generation),
             degree = c(1:254, Inf), count = counts[-1],
             proportion = counts[-1] / total)
}
