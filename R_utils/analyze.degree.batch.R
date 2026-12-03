# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# analyze.degree.batch.R
# ______________________________________________________________________________


analyze.degree.batch <- function(batch.dir, width = 1400L, height = 800L,
                                 ibd.settings = make.ibd.config()) {
  ensure.degree.dependencies()
  summaries <- read.degree.batch(batch.dir)
  ibd.settings <- do.call(make.ibd.config, ibd.settings)
  output.dir <- tempfile(paste0("analysis_",
    format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
    tmpdir = normalizePath(path.expand(batch.dir), mustWork = TRUE))
  if (!dir.create(output.dir)) stop("Cannot create analysis directory")
  plots <- setNames(vector("list", length(summaries)), names(summaries))
  for (name in names(summaries)) {
    rendered <- render.degree.figures(summaries[[name]],
      file.path(output.dir, name), width, height)
    plots[[name]] <- rendered$plots
  }
  statistics <- degree.comparison.statistics(summaries)
  comparisons <- plot.degree.comparisons(statistics)
  if (length(comparisons)) {
    nanoparquet::write_parquet(statistics$events,
      file.path(output.dir, "event_statistics.parquet"), compression = "snappy")
    nanoparquet::write_parquet(statistics$boxes,
      file.path(output.dir, "boxplot_statistics.parquet"),
      compression = "snappy")
    for (name in names(comparisons)) {
      saveRDS(comparisons[[name]], file.path(output.dir, paste0(name, ".rds")))
      ggplot2::ggsave(file.path(output.dir, paste0(name, ".png")),
        comparisons[[name]], width = 13, height = 8, dpi = 150, bg = "white")
    }
  }
  relationship.statistics <- relationship.time.statistics(summaries)
  relationship.plots <- plot.relationship.timeseries(relationship.statistics)
  ibd <- simulate.degree.ibd(summaries, ibd.settings)
  ibd.plots <- plot.degree.ibd(ibd)
  tables <- list(relationship_timeseries_statistics = relationship.statistics,
    ibd_settings = ibd$settings, ibd_parameters = ibd$parameters,
    ibd_segment_totals = ibd$totals, ibd_length_histograms = ibd$histograms)
  for (name in names(tables)) nanoparquet::write_parquet(tables[[name]],
    file.path(output.dir, paste0(name, ".parquet")), compression = "snappy")
  for (name in names(relationship.plots)) {
    plot <- relationship.plots[[name]]
    saveRDS(plot, file.path(output.dir, paste0(name, ".rds")))
    ggplot2::ggsave(file.path(output.dir, paste0(name, ".png")), plot,
      width = 13, height = 8, dpi = 150, bg = "white")
  }
  for (combination in names(ibd.plots)) {
    for (name in names(ibd.plots[[combination]])) {
      plot <- ibd.plots[[combination]][[name]]
      path <- file.path(output.dir, combination, name)
      saveRDS(plot, paste0(path, ".rds"))
      ggplot2::ggsave(paste0(path, ".png"), plot, width = 13,
        height = max(8, 3 * ceiling(length(unique(plot$data$generation)) / 2)),
        dpi = 150, bg = "white")
    }
  }
  message("Analysis directory: ", output.dir)
  list(output.dir = output.dir, summaries = summaries, plots = plots,
    statistics = statistics, comparison.plots = comparisons,
    relationship.statistics = relationship.statistics,
    relationship.plots = relationship.plots, ibd = ibd, ibd.plots = ibd.plots)
}
