# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# audit_degree_cluster.R
# ______________________________________________________________________________


args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
project.dir <- normalizePath(args[1], mustWork = TRUE)
batch.dir <- normalizePath(args[2], mustWork = TRUE)
for (file in list.files(file.path(project.dir, "R_utils"), "\\.R$",
                       full.names = TRUE)) source(file)
ensure.degree.dependencies()
summaries <- read.degree.batch(batch.dir)
stopifnot(length(summaries) == 4L)
for (name in names(summaries)) {
  saved <- summaries[[name]]
  stopifnot(saved$population.size %in% c(10L, 20L),
            saved$config$generations == 4L)
  expected <- run.degree.simulation(saved$config, saved$population.size,
                                   saved$scheme)
  directory <- file.path(batch.dir, name)
  parents <- nanoparquet::read_parquet(file.path(directory, "parents.parquet"))
  mating.pairs <- nanoparquet::read_parquet(
    file.path(directory, "mating_pairs.parquet"))
  stopifnot(isTRUE(all.equal(parents, expected$parents,
                            check.attributes = FALSE)),
    isTRUE(all.equal(mating.pairs, expected$mating.pairs,
                     check.attributes = FALSE)))
  for (metric in c("steps", "relationship", "newest.steps",
                   "newest.relationship")) {
    stopifnot(isTRUE(all.equal(saved[[metric]], expected[[metric]],
                              check.attributes = FALSE)))
  }
  parts <- list.files(file.path(directory, "final_pairs"),
                      full.names = TRUE, pattern = "\\.parquet$")
  # These audited test sizes have at most 1,770 pairs per combination.
  pairs <- do.call(rbind, lapply(parts, nanoparquet::read_parquet))
  stopifnot(nrow(pairs) == choose(3 * saved$population.size, 2),
            !anyDuplicated(pairs[c("id.1", "id.2")]),
            all(pairs$id.1 < pairs$id.2))
  state <- expected$final.state
  for (metric in c("steps", "relationship")) {
    values <- degree.values(state, match(pairs$id.1, state$individuals$id),
                            match(pairs$id.2, state$individuals$id), metric)
    stopifnot(identical(pairs[[metric]], values))
  }
  for (file in list.files(directory, "\\.parquet$", recursive = TRUE,
                         full.names = TRUE)) {
    metadata <- nanoparquet::read_parquet_metadata(file)
    stopifnot(grepl("nanoparquet", metadata$file_meta_data$created_by),
              all(metadata$column_chunks$codec == "SNAPPY"))
  }
}
analysis <- list.dirs(batch.dir, recursive = FALSE, full.names = TRUE)
analysis <- analysis[startsWith(basename(analysis), "analysis_")]
stopifnot(length(analysis) == 1L)
files <- list.files(analysis, recursive = TRUE, full.names = TRUE)
stopifnot(sum(endsWith(files, ".png")) == 22L,
          sum(endsWith(files, ".rds")) == 22L,
          sum(endsWith(files, ".gif")) == 8L,
          all(file.info(files)$size > 0))
for (file in files[endsWith(files, ".rds")])
  stopifnot(inherits(readRDS(file), "ggplot"))
for (file in files[endsWith(files, ".gif")])
  stopifnot(nrow(magick::image_info(magick::image_read(file))) == 4L)
stopifnot(nrow(nanoparquet::read_parquet(file.path(analysis,
  "event_statistics.parquet"))) == 8L,
  nrow(nanoparquet::read_parquet(file.path(analysis,
    "boxplot_statistics.parquet"))) == 16L)
cat("Cluster audit: four combinations; seeded pedigrees and both metrics;\n",
    "both cohort views; Snappy pairs; 22 PNG/RDS and eight GIFs: PASS\n")
