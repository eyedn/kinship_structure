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


analyze.degree.batch <- function(batch.dir, width = 1600L, height = 600L) {
  ensure.degree.dependencies()
  summaries <- read.degree.batch(batch.dir)
  relationship.statistics <- relationship.time.statistics(summaries)
  relationship.plots <- c(plot.relationship.snapshots(summaries),
    plot.relationship.timeseries(relationship.statistics))
  output.dir <- tempfile(paste0("analysis_",
    format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
    tmpdir = normalizePath(path.expand(batch.dir), mustWork = TRUE))
  if (!dir.create(output.dir)) stop("Cannot create analysis directory")
  nanoparquet::write_parquet(relationship.statistics,
    file.path(output.dir, "relationship_timeseries_statistics.parquet"),
    compression = "snappy")
  for (name in names(relationship.plots)) {
    plot <- relationship.plots[[name]]
    saveRDS(plot, file.path(output.dir, paste0(name, ".rds")))
    ggplot2::ggsave(file.path(output.dir, paste0(name, ".png")), plot,
      width = width / 100, height = height / 100, dpi = 150, bg = "white")
  }
  message("Analysis directory: ", output.dir)
  list(output.dir = output.dir, summaries = summaries,
    plots = relationship.plots, relationship.statistics = relationship.statistics,
    relationship.plots = relationship.plots)
}
