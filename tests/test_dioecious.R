# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# test_dioecious.R
# ______________________________________________________________________________

grDevices::pdf(NULL)
for (file in list.files("R_utils", "\\.R$", full.names = TRUE)) source(file)
stopifnot(inherits(try(make.degree.config(population.sizes = 3),
                      silent = TRUE), "try-error"))
config <- make.degree.config(generations = 7, population.sizes = 8,
                             block.size = 3)
# Independent dense recurrence, retaining all ancestors before cohort expiry.
dense.reference <- function(parents, metric) {
  n <- nrow(parents)
  d <- matrix(Inf, n, n)
  diag(d) <- 0
  for (g in seq_len(max(parents$generation))) {
    young <- which(parents$generation == g)
    old <- which(parents$generation < g)
    for (j in young) {
      p <- match(unlist(parents[j, c("parent.1", "parent.2")]), parents$id)
      d[old, j] <- d[j, old] <- 1 + pmin(d[old, p[1]], d[old, p[2]])
    }
    for (j in young) for (i in young[young < j]) {
      p <- unlist(parents[i, c("parent.1", "parent.2")])
      q <- unlist(parents[j, c("parent.1", "parent.2")])
      value <- 2 + min(d[match(p, parents$id), match(q, parents$id)])
      if (metric == "relationship" && setequal(p, q)) value <- 1
      d[i, j] <- d[j, i] <- value
    }
  }
  d
}
for (scheme in c("monogamous", "nonmonogamous")) {
  result <- run.degree.simulation(config, 8, scheme)
  repeat.result <- run.degree.simulation(config, 8, scheme)
  stopifnot(identical(result$parents, repeat.result$parents),
            identical(result$mating.pairs, repeat.result$mating.pairs))
  parents <- result$parents
  stopifnot(all(table(parents$generation, parents$sex) == 4))
  children <- parents[parents$generation > 0, ]
  mothers <- parents[match(children$parent.1, parents$id), ]
  fathers <- parents[match(children$parent.2, parents$id), ]
  stopifnot(all(mothers$sex == "female"), all(fathers$sex == "male"),
            all(mothers$generation == children$generation - 1),
            all(fathers$generation == children$generation - 1))
  for (g in 1:6) {
    pairs <- subset(result$mating.pairs, generation == g)
    offspring <- children[children$generation == g, ]
    counts <- vapply(seq_len(nrow(pairs)), function(k)
      sum(offspring$parent.1 == pairs$mother[k] &
            offspring$parent.2 == pairs$father[k]), numeric(1))
    stopifnot(sum(pairs$offspring.count) == 8,
              identical(as.numeric(pairs$offspring.count), counts))
    if (scheme == "monogamous") stopifnot(nrow(pairs) == 4,
      !anyDuplicated(pairs$mother), !anyDuplicated(pairs$father))
  }
  for (metric in c("steps", "relationship")) {
    dense <- dense.reference(parents, metric)
    active <- match(result$final.state$individuals$id, parents$id)
    tiled <- degree.values(result$final.state,
      rep(seq_along(active), each = length(active)),
      rep(seq_along(active), length(active)), metric)
    stopifnot(identical(as.numeric(t(dense[active, active])), tiled))
    for (view in c("active", "newest")) {
      h <- if (view == "active") result[[metric]] else
        result[[paste0("newest.", metric)]]
      for (g in 0:6) {
        rows <- h[h$generation == g, ]
        ids <- which(parents$generation <= g &
          parents$generation >= if (view == "active") g - 2 else g)
        values <- dense[ids, ids][upper.tri(dense[ids, ids])]
        stopifnot(sum(rows$count) == choose(length(ids), 2),
          all(rows$count == vapply(rows$degree,
            function(x) sum(values == x), numeric(1))), Inf %in% rows$degree)
      }
    }
  }
  for (prefix in c("", "newest.")) {
    a <- result[[paste0(prefix, "steps")]]
    b <- result[[paste0(prefix, "relationship")]]
    stopifnot(identical(a$count[is.infinite(a$degree)],
                       b$count[is.infinite(b$degree)]))
  }
}
# Weighted type-7 statistics, including counts beyond 32-bit integers.
for (values in list(c(1, 1, 2, 5, 100), rep(2, 8), 3, c(1, 9))) {
  histogram <- data.frame(degree = sort(unique(values)))
  histogram$count <- vapply(histogram$degree,
    function(x) sum(values == x), numeric(1))
  stats <- degree.box.statistics(histogram)
  expected <- quantile(values, c(.25, .5, .75), names = FALSE, type = 7)
  stopifnot(isTRUE(all.equal(unlist(stats[c("lower", "middle", "upper")]),
    expected, check.attributes = FALSE)))
}
stopifnot(degree.box.statistics(data.frame(degree = c(1, 9, Inf),
  count = c(2^32, 2^32, 4)))$middle == 5,
  is.na(degree.box.statistics(data.frame(degree = Inf, count = 8))$middle))
mapping <- degree.task.mapping(make.degree.config())
for (index in seq_len(nrow(mapping))) {
  stopifnot(mapping$population.size[index] ==
    make.degree.config()$population.sizes[ceiling(index / 2)],
    mapping$scheme[index] == c("monogamous", "nonmonogamous")[(index-1) %% 2+1])
}
cat("Dioecious pedigrees, dense metrics, histograms and weighted boxes: PASS\n")
# Event censoring is explicit; both metrics share the same Unrelated event.
result <- run.degree.simulation(config, 8, "monogamous")
statistics <- degree.comparison.statistics(list(result))
stopifnot(nrow(statistics$events) == 2, nrow(statistics$boxes) == 4)
for (view in c("active", "newest")) {
  h <- result[[if (view == "active") "steps" else "newest.steps"]]
  event <- h$generation[is.infinite(h$degree) & h$count == 0]
  row <- statistics$events[statistics$events$view == view, ]
  stopifnot(row$censored == !length(event))
  if (length(event)) stopifnot(row$event.generation == min(event)) else
    stopifnot(is.na(row$event.generation))
}
statistics$events$event.generation <- NA_integer_
statistics$events$censored <- TRUE
statistics$events$last.generation <- 49L
plots <- plot.degree.comparisons(statistics)
stopifnot(length(plots) == 6,
  all(vapply(plots, inherits, logical(1), "ggplot")))
for (plot in plots) ggplot2::ggplot_build(plot)
# Rendering, rather than building alone, detects invalid boxplot groups.
multi <- statistics
multi$events <- rbind(multi$events, transform(multi$events,
                                           population.size = 80))
multi$boxes <- rbind(multi$boxes, transform(multi$boxes, population.size = 80))
for (plot in plot.degree.comparisons(multi)) ggplot2::ggplotGrob(plot)
# Whiskers use observed values inside the fences; zeros never affect ranks.
box <- degree.box.statistics(data.frame(degree = c(1, 2, 3, 100, Inf),
                                       count = c(2, 4, 2, 1, 4)))
stopifnot(box$ymin == 1, box$ymax == 3, box$unrelated.count == 4)
# Random small examples exercise rank interpolation and zero-count categories.
set.seed(99)
for (iteration in 1:50) {
  values <- sample(1:20, sample(1:100, 1), replace = TRUE)
  counts <- tabulate(values, nbins = 20)
  box <- degree.box.statistics(data.frame(degree = c(1:20, Inf),
                                          count = c(counts, 3)))
  quartiles <- quantile(values, c(.25, .5, .75), type = 7, names = FALSE)
  fence <- 1.5 * (quartiles[3] - quartiles[1])
  inside <- values[values >= quartiles[1] - fence &
                     values <= quartiles[3] + fence]
  stopifnot(isTRUE(all.equal(unlist(box[1:5]),
    c(min(inside), quartiles, max(inside)), check.attributes = FALSE)))
}
# A censored middle N breaks both adjacent event segments.
events <- expand.grid(population.size = c(10, 100, 1000),
                      scheme = c("monogamous", "nonmonogamous"),
                      view = c("active", "newest"),
                      stringsAsFactors = FALSE)
events$event.generation <- rep(c(4L, NA_integer_, 9L), 4)
events$censored <- is.na(events$event.generation)
events$last.generation <- 49L
synthetic <- list(events = events, boxes = do.call(rbind,
  lapply(c("steps", "relationship"), function(metric) {
    data.frame(events[c("population.size", "scheme", "view")], metric = metric,
      generation = 49L, ymin = 1, lower = 2, middle = 3, upper = 4, ymax = 5,
      unrelated.count = 449985000, unrelated.percentage = 100)
  })))
plots <- plot.degree.comparisons(synthetic)
built <- ggplot2::ggplot_build(plots$event_active)
stopifnot(nrow(built$data[[1]]) == 0,
          identical(built$layout$panel_params[[1]]$x$breaks, c(1, 2, 3)))
for (plot in plots) ggplot2::ggplotGrob(plot)
empty <- synthetic
empty$boxes[c("ymin", "lower", "middle", "upper", "ymax")] <- NA_real_
for (plot in plot.degree.comparisons(empty)) ggplot2::ggplotGrob(plot)
cat("Event censoring, multi-N rendering and empty finite distributions: PASS\n")
invisible(grDevices::dev.off())
