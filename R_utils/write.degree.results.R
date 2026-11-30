# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# write.degree.results.R
# ______________________________________________________________________________


write.degree.results <- function(result, output.dir,
                                   rows.per.part = 1000000L) {
  if (!requireNamespace("nanoparquet", quietly = TRUE)) stop("Install nanoparquet")
  parent <- dirname(path.expand(output.dir))
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  output.dir <- file.path(normalizePath(parent, mustWork = TRUE),
                          basename(output.dir))
  lock <- paste0(output.dir, ".lock")
  if (!dir.create(lock, showWarnings = FALSE))
    stop("Size is already being written")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if (file.exists(output.dir)) stop("Refusing to overwrite size: ", output.dir)
  staging <- tempfile(paste0(".", basename(output.dir), "_staging_"),
                       tmpdir = parent)
  if (!dir.create(staging)) stop("Cannot create staging directory")
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  config <- result$config
  configuration <- data.frame(
    format.version = 2L, scheme = result$scheme,
    expected.schemes = "monogamous,nonmonogamous",
    population.size = result$population.size,
    expected.population.sizes = paste(config$population.sizes, collapse = ","),
    generations = config$generations, seed = config$seed,
    block.size = config$block.size, fps = config$fps,
    rng.kind = "Mersenne-Twister", normal.kind = "Inversion",
    sample.kind = "Rejection")
  packages <- sort(loadedNamespaces())
  versions <- data.frame(package = c("R", packages),
    version = c(as.character(getRversion()), vapply(packages,
      function(x) as.character(utils::packageVersion(x)), character(1))))
  tables <- list(configuration = configuration, parents = result$parents,
                 generations = result$generations,
                 steps_histograms = result$steps,
                 relationship_histograms = result$relationship,
                 newest_steps_histograms = result$newest.steps,
                 newest_relationship_histograms = result$newest.relationship,
                 mating_pairs = result$mating.pairs,
                 package_versions = versions)
  for (name in names(tables)) {
    nanoparquet::write_parquet(tables[[name]],
      file.path(staging, paste0(name, ".parquet")), compression = "snappy")
  }
  write.degree.pairs(result$final.state, file.path(staging, "final_pairs"),
                      rows.per.part)
  if (file.exists(output.dir) || !file.rename(staging, output.dir))
    stop("Cannot publish completed size: ", output.dir)
  invisible(output.dir)
}
