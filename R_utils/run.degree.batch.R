# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# run.degree.batch.R
# ______________________________________________________________________________


run.degree.batch <- function(config = make.degree.config(),
                              batch.dir = NULL, task.index = NULL) {
  config <- do.call(make.degree.config, config)
  ensure.degree.dependencies()
  if (is.null(batch.dir)) {
    root <- path.expand(config$output.dir)
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    batch.dir <- tempfile(paste0("degrees_",
      format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = root)
    if (!dir.create(batch.dir)) stop("Cannot create unique batch directory")
  }
  batch.dir <- normalizePath(path.expand(batch.dir), mustWork = TRUE)
  mapping <- degree.task.mapping(config)
  if (!is.null(task.index)) {
    if (length(task.index) != 1L || is.na(task.index) ||
        task.index != floor(task.index) || task.index < 1 ||
        task.index > nrow(mapping)) stop("Invalid task index")
    mapping <- mapping[task.index, , drop = FALSE]
  }
  message("Batch directory: ", batch.dir)
  for (k in seq_len(nrow(mapping))) {
    population.size <- mapping$population.size[k]
    scheme <- mapping$scheme[k]
    output <- file.path(batch.dir, paste0("N_", population.size), scheme)
    if (file.exists(output)) stop("Refusing to overwrite size: ", output)
    result <- run.degree.simulation(config, population.size, scheme)
    write.degree.results(result, output)
    message("Numerical outputs saved: ", output)
    rm(result)
    invisible(gc())
  }
  invisible(batch.dir)
}
