# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# simulate.degree.ibd.R
# ______________________________________________________________________________


simulate.degree.ibd <- function(summaries, settings = make.ibd.config()) {
  settings <- do.call(make.ibd.config, settings)
  old.kind <- RNGkind()
  had.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had.seed) old.seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old.kind))
    if (had.seed) assign(".Random.seed", old.seed, envir = .GlobalEnv) else
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(settings$seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
    sample.kind = "Rejection")
  parameters <- degree.ibd.parameters(unlist(lapply(summaries,
    function(result) result$relationship$degree)), settings)
  totals <- groups <- list()
  maximum.bin <- 1L
  for (name in names(summaries)) {
    result <- summaries[[name]]
    frames <- result$generations$generation
    early <- head(frames, 10L)
    snapshots <- unique(c(seq.int(0L, max(frames), by = 10L), max(frames)))
    for (generation in sort(unique(c(early, snapshots)))) {
      histogram <- result$relationship[
        result$relationship$generation == generation, ]
      model <- parameters[match(histogram$degree, parameters$degree), ]
      expected <- histogram$count * model$segments.per.pair
      counts <- rpois(length(expected), expected)
      if (any(!is.finite(counts))) stop("Nonfinite IBD segment draw")
      bins <- numeric()
      length.totals <- numeric(length(counts))
      # Only one bounded chunk of lengths is resident; no pair-level expansion.
      for (k in which(counts > 0)) {
        remaining <- counts[k]
        while (remaining > 0) {
          size <- min(remaining, settings$chunk.size)
          lengths <- rexp(size, rate = 1 / model$mean.length.cm[k])
          indices <- floor(lengths / settings$bin.width.cm) + 1
          upper <- max(indices)
          if (upper > 1000000) stop("IBD bin width requires too many bins")
          if (upper > length(bins)) bins <- c(bins,
            numeric(upper - length(bins)))
          bins <- bins + tabulate(indices, nbins = length(bins))
          length.totals[k] <- length.totals[k] + sum(lengths)
          remaining <- remaining - size
        }
      }
      # Cover at least 99.9% of each contributing exponential in every panel.
      tail.bin <- if (any(expected > 0)) ceiling(max(
        -log(0.001) * model$mean.length.cm[expected > 0]) /
        settings$bin.width.cm) else 1L
      maximum.bin <- max(maximum.bin, length(bins), tail.bin)
      if (maximum.bin > 1000000) stop("IBD bin width requires too many bins")
      metadata <- data.frame(combination = name,
        scheme = if (is.null(result$scheme)) NA_character_ else result$scheme,
        generation = generation, first10 = generation %in% early,
        snapshot = generation %in% snapshots)
      totals[[length(totals) + 1L]] <- cbind(metadata, model,
        pair.count = histogram$count, expected.segments = expected,
        generated.segments = counts, generated.length.cm = length.totals)
      groups[[length(groups) + 1L]] <- list(metadata = metadata,
        parameters = model, pair.counts = histogram$count, bins = bins,
        generated = sum(counts))
    }
  }
  breaks <- seq.int(0, maximum.bin) * settings$bin.width.cm
  histograms <- lapply(groups, function(group) {
    counts <- c(group$bins, numeric(maximum.bin - length(group$bins)))
    expected.proportion <- expected.ibd.bins(group$parameters,
      group$pair.counts, breaks)
    expected.segments <- sum(group$pair.counts *
      group$parameters$segments.per.pair)
    cbind(group$metadata, data.frame(bin.left.cm = head(breaks, -1L),
      bin.right.cm = tail(breaks, -1L), count = counts,
      proportion = if (group$generated > 0) counts / group$generated else 0,
      expected.proportion = expected.proportion,
      expected.count = expected.proportion * expected.segments,
      generated.segments = group$generated))
  })
  list(settings = cbind(as.data.frame(settings),
      rng.kind = "Mersenne-Twister", normal.kind = "Inversion",
      sample.kind = "Rejection"),
    parameters = parameters, totals = do.call(rbind, totals),
    histograms = do.call(rbind, histograms))
}
