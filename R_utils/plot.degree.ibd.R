# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# plot.degree.ibd.R
# ______________________________________________________________________________


plot.degree.ibd <- function(ibd) {
  data <- ibd$histograms
  x.maximum <- max(data$bin.right.cm)
  y.maximum <- max(c(data$proportion, data$expected.proportion, 0.01)) * 1.1
  plots <- list()
  for (name in unique(data$combination)) {
    group <- data[data$combination == name, ]
    scheme <- unique(group$scheme)
    colour <- if (is.na(scheme)) "grey50" else
      if (scheme == "monogamous") "#BA63A6" else "#499EA2"
    label <- if (is.na(scheme)) "Historical scheme unspecified" else
      if (scheme == "monogamous") "Monogamous" else "Not strictly monogamous"
    plots[[name]] <- list()
    for (selection in c("first10", "snapshots")) {
      selected <- group[group[[if (selection == "first10") "first10" else
        "snapshot"]], ]
      selected$panel <- factor(paste0("G", selected$generation),
        levels = paste0("G", sort(unique(selected$generation))))
      empty <- unique(selected[selected$generated.segments == 0,
        c("panel", "generation")])
      plot <- ggplot2::ggplot(selected) +
        ggplot2::geom_rect(ggplot2::aes(xmin = bin.left.cm,
          xmax = bin.right.cm, ymin = 0, ymax = proportion),
          fill = colour, alpha = 0.65) +
        ggplot2::geom_step(ggplot2::aes(
          x = (bin.left.cm + bin.right.cm) / 2, y = expected.proportion,
          linetype = "Expected mixture"), colour = "black", linewidth = 0.5) +
        ggplot2::geom_text(data = empty,
          ggplot2::aes(x = x.maximum * 0.55, y = y.maximum * 0.6),
          label = "No simulated IBD segments", size = 3) +
        ggplot2::facet_wrap(~panel, ncol = 2, drop = FALSE) +
        ggplot2::coord_cartesian(xlim = c(0, x.maximum),
          ylim = c(0, y.maximum), expand = FALSE) +
        ggplot2::scale_linetype_manual(values = c("Expected mixture" = 1)) +
        ggplot2::labs(x = "Simulated IBD segment length (cM)",
          y = "Fraction of generated segments per bin", linetype = NULL,
          subtitle = paste(name, label, sep = "; "),
          caption = paste0("Illustrative degree mixture; ",
            ibd$settings$bin.width.cm, "-cM bins. Black: expected segment-",
            "weighted bin probability.\nEmpty panels have zero generated ",
            "segments; axes are shared across schemes and generations.")) +
        theme.manuscript()
      plots[[name]][[paste0("ibd_", selection, "_faceted")]] <- plot
    }
  }
  plots
}
