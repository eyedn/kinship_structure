# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# plot.degree.comparisons.R
# ______________________________________________________________________________


plot.degree.comparisons <- function(statistics) {
  if (is.null(statistics$events)) return(list())
  sizes <- sort(unique(statistics$events$population.size))
  schemes <- c("monogamous", "nonmonogamous")
  colors <- c(monogamous = "#0072B2", nonmonogamous = "#D55E00")
  labels <- c("Monogamous", "Not strictly monogamous")
  position <- function(data) {
    data$x <- match(data$population.size, sizes) +
      ifelse(data$scheme == "monogamous", -.16, .16)
    data[order(match(data$scheme, schemes), data$x), ]
  }
  # Only adjacent observed categories can be joined across population sizes.
  segments <- function(data, value) {
    data$y <- data[[value]]
    data$xend <- c(tail(data$x, -1), NA_real_)
    data$yend <- c(tail(data$y, -1), NA_real_)
    next.scheme <- c(tail(data$scheme, -1), "")
    data[is.finite(data$y) & is.finite(data$yend) &
           data$scheme == next.scheme, ]
  }
  style <- function(plot, view, y) {
    plot + ggplot2::scale_x_continuous(breaks = seq_along(sizes),
      labels = sizes, limits = c(.5, length(sizes) + .5)) +
      ggplot2::scale_color_manual(values = colors, breaks = schemes,
        labels = labels, drop = FALSE) +
      ggplot2::labs(x = "Population size (N)", y = y, color = "Mating scheme",
        subtitle = if (view == "active") "All active cohorts" else
          "Newest cohort") + theme.manuscript() +
      ggplot2::theme(legend.position = "bottom")
  }
  plots <- list()
  for (view in c("active", "newest")) {
    events <- position(statistics$events[statistics$events$view == view, ])
    events$display.y <- ifelse(events$censored, events$last.generation + 1,
                               events$event.generation)
    events$censor.label <- paste0(">", events$last.generation)
    lines <- segments(events, "event.generation")
    plot <- ggplot2::ggplot(events,
      ggplot2::aes(x, display.y, color = scheme)) +
      ggplot2::geom_segment(data = lines,
        ggplot2::aes(x = x, xend = xend, y = y, yend = yend)) +
      ggplot2::geom_point(data = events[!events$censored, ], size = 2.5) +
      ggplot2::geom_point(data = events[events$censored, ],
        shape = 2, size = 3, stroke = 1) +
      ggplot2::geom_text(data = events[events$censored, ],
        ggplot2::aes(label = censor.label), vjust = -.8, show.legend = FALSE) +
      ggplot2::scale_y_continuous(limits = c(0, NA),
        expand = ggplot2::expansion(mult = c(.02, .12)))
    plots[[paste0("event_", view)]] <- style(plot, view,
      "First generation with zero Unrelated pairs")
    for (metric in c("steps", "relationship")) {
      boxes <- position(statistics$boxes[statistics$boxes$view == view &
                                           statistics$boxes$metric == metric, ])
      boxes$annotation <- sprintf("Unrelated\n%s\n(%.2f%%)",
        format(boxes$unrelated.count, scientific = FALSE, trim = TRUE),
        boxes$unrelated.percentage)
      boxes$annotation.vjust <- ifelse(boxes$scheme == "monogamous", 1.1, 2.5)
      finite <- boxes[is.finite(boxes$middle), ]
      lines <- segments(boxes, "middle")
      plot <- ggplot2::ggplot(boxes, ggplot2::aes(x = x, color = scheme)) +
        ggplot2::geom_boxplot(data = finite, stat = "identity", width = .26,
          ggplot2::aes(group = x, ymin = ymin, lower = lower, middle = middle,
                       upper = upper, ymax = ymax), outlier.shape = NA) +
        ggplot2::geom_segment(data = lines,
          ggplot2::aes(xend = xend, y = y, yend = yend)) +
        ggplot2::geom_text(ggplot2::aes(y = Inf, label = annotation,
          vjust = annotation.vjust), size = 2.5, show.legend = FALSE) +
        ggplot2::scale_y_continuous(limits = c(0, NA),
          expand = ggplot2::expansion(mult = c(.02, .4)))
      plots[[paste0("final_", metric, "_", view)]] <- style(plot, view,
        if (metric == "steps") "Pedigree steps" else
          "Closest-relationship degree")
    }
  }
  plots
}
