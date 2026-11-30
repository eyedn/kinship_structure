# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# test_degree_annotation.R
# ______________________________________________________________________________


grDevices::pdf(NULL)
for (file in list.files("R_utils", "\\.R$", full.names = TRUE)) source(file)
events <- expand.grid(
  population.size = c(100, 250, 500, 750, 1000, 2500, 5000, 7500, 10000),
  scheme = c("monogamous", "nonmonogamous"), view = c("active", "newest"),
  stringsAsFactors = FALSE)
events$event.generation <- 20L
events$censored <- FALSE
events$last.generation <- 49L
boxes <- do.call(rbind, lapply(c("steps", "relationship"), function(metric) {
  data.frame(events[c("population.size", "scheme", "view")], metric = metric,
    generation = 49L, ymin = 1, lower = 2, middle = 3, upper = 4, ymax = 5,
    unrelated.count = 449985000, unrelated.percentage = 100)
}))
counts <- do.call(rbind, lapply(seq_len(nrow(boxes)), function(i) {
  data.frame(boxes[i, c("population.size", "scheme", "view", "metric")],
    generation = 49L, degree = c(1:5, Inf),
    count = c(1, 2, 4, 2, 1, boxes$unrelated.count[i]), row.names = NULL)
}))
plots <- plot.degree.comparisons(list(events = events, boxes = boxes,
                                     counts = counts))
for (name in names(plots)[startsWith(names(plots), "final_")]) {
  built <- ggplot2::ggplot_build(plots[[name]])
  text <- built$data[[3]]
  # Each label fits one population column; schemes occupy separate rows.
  stopifnot(all(lengths(strsplit(text$label, "\n")) == 3L),
    all(vapply(strsplit(text$label, "\n"), function(x)
      max(nchar(x)) <= 9L, logical(1))))
  offsets <- split(text$vjust, text$colour)
  stopifnot(length(unique(vapply(offsets, unique, numeric(1)))) == 2L)
  ggplot2::ggplotGrob(plots[[name]])
}
dir.create("tests/artifacts", recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave("tests/artifacts/comparison_annotation.png",
  plots$final_steps_active, width = 13, height = 8, dpi = 100, bg = "white")
cat("Nine-size Unrelated annotation layout: PASS\n")
invisible(grDevices::dev.off())
