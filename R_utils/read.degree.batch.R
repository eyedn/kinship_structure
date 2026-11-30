# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# read.degree.batch.R
# ______________________________________________________________________________


read.degree.batch <- function(batch.dir) {
  if (!requireNamespace("nanoparquet", quietly = TRUE)) stop("Install nanoparquet")
  if (!is.character(batch.dir) || length(batch.dir) != 1L ||
      is.na(batch.dir) || !nzchar(trimws(batch.dir)))
    stop("Select an explicit batch directory")
  batch.dir <- normalizePath(path.expand(batch.dir), mustWork = TRUE)
  directories <- list.files(batch.dir, pattern = "^N_[0-9]+$",
                              full.names = TRUE)
  if (!length(directories)) stop("Batch has no completed sizes")
  roots <- directories
  directories <- unlist(lapply(roots, function(directory) {
    if (file.exists(file.path(directory, "configuration.parquet"))) {
      directory
    } else list.dirs(directory, recursive = FALSE, full.names = TRUE)
  }), use.names = FALSE)
  if (!length(directories)) stop("Batch has no completed combinations")
  required <- c("configuration", "parents", "generations", "steps_histograms",
                 "relationship_histograms", "package_versions")
  configurations <- vector("list", length(directories))
  for (k in seq_along(directories)) {
    directory <- directories[k]
    paths <- file.path(directory, paste0(required, ".parquet"))
    parts <- list.files(file.path(directory, "final_pairs"),
                          pattern = "^part-[0-9]+\\.parquet$",
                          full.names = TRUE)
    if (!all(file.exists(paths)) || !length(parts) ||
        any(file.info(c(paths, parts))$size <= 0))
      stop("Incomplete size: ", directory)
    # Inspect required table footers without materializing parents or pairs.
    schemas <- list(
      c("format.version", "population.size", "expected.population.sizes"),
      c("id", "generation", "parent.1", "parent.2"),
      c("generation", "label", "cohort.sizes", "active.size", "pair.count"),
      c("generation", "label", "degree", "count", "proportion"),
      c("generation", "label", "degree", "count", "proportion"),
      c("package", "version"))
    for (j in seq_along(paths)) {
      schema <- nanoparquet::read_parquet_schema(paths[j])
      if (!all(schemas[[j]] %in% schema$name))
        stop("Invalid required table schema: ", paths[j])
    }
    pair.rows <- 0
    for (part in parts) {
      metadata <- nanoparquet::read_parquet_metadata(part)
      if (!all(c("id.1", "id.2", "steps", "relationship") %in%
                 metadata$schema$name))
        stop("Invalid final-pair schema: ", part)
      pair.rows <- pair.rows + metadata$file_meta_data$num_rows
    }
    configuration <- as.data.frame(nanoparquet::read_parquet(paths[1]))
    columns <- c("format.version", "population.size",
      "expected.population.sizes", "generations", "seed", "block.size", "fps",
      "rng.kind", "normal.kind", "sample.kind")
    if (nrow(configuration) != 1L || !all(columns %in% names(configuration)) ||
        anyNA(configuration) || !configuration$format.version %in% c(1L, 2L))
      stop("Unsupported or invalid configuration: ", directory)
    if (configuration$format.version == 2L) {
      if (!all(c("scheme", "expected.schemes") %in% names(configuration)) ||
          !configuration$scheme %in% c("monogamous", "nonmonogamous") ||
          configuration$expected.schemes != "monogamous,nonmonogamous" ||
          basename(directory) != configuration$scheme ||
          basename(dirname(directory)) !=
            paste0("N_", configuration$population.size))
        stop("Invalid mating scheme configuration: ", directory)
      extra <- c("newest_steps_histograms", "newest_relationship_histograms",
                 "mating_pairs")
      extra.schemas <- list(schemas[[4]], schemas[[4]],
        c("generation", "mother", "father", "offspring.count"))
      for (j in seq_along(extra)) {
        path <- file.path(directory, paste0(extra[j], ".parquet"))
        if (!file.exists(path)) stop("Incomplete combination: ", directory)
        schema <- nanoparquet::read_parquet_schema(path)
        if (!all(extra.schemas[[j]] %in% schema$name))
          stop("Invalid required table schema: ", path)
      }
      schema <- nanoparquet::read_parquet_schema(paths[2])
      if (!"sex" %in% schema$name)
        stop("Missing individual sex: ", directory)
    } else if (basename(directory) !=
               paste0("N_", configuration$population.size)) {
      stop("Invalid historical size directory")
    }
    active.size <- min(configuration$generations, 3) *
      configuration$population.size
    if (pair.rows != choose(active.size, 2))
      stop("Incomplete final-pair dataset: ", directory)
    configurations[[k]] <- configuration
  }
  first <- configurations[[1]]
  if (!grepl("^[0-9]+(,[0-9]+)*$", first$expected.population.sizes))
    stop("Invalid expected population sizes")
  sizes <- as.numeric(strsplit(first$expected.population.sizes, ",")[[1]])
  # Historical batches may contain odd N and have no mating labels.
  if (any(!is.finite(sizes)) || any(sizes < 2 | sizes != floor(sizes)) ||
      any(sizes > floor(.Machine$integer.max / 3)) || anyDuplicated(sizes))
    stop("Invalid historical population sizes")
  config <- make.degree.config(generations = first$generations,
    population.sizes = if (first$format.version == 1L) 2L else sizes,
    seed = first$seed, output.dir = batch.dir,
    block.size = first$block.size, fps = first$fps)
  config$population.sizes <- as.integer(sizes)
  expected <- paste0("N_", sizes)
  if (first$format.version == 2L) {
    mapping <- degree.task.mapping(config)
    expected <- paste0("N_", mapping$population.size, "/", mapping$scheme)
  }
  relative <- substring(directories, nchar(batch.dir) + 2L)
  if (!setequal(relative, expected) ||
      !setequal(basename(roots), paste0("N_", sizes)))
    stop("Batch does not contain exactly the expected combinations")
  shared <- setdiff(names(first), c("population.size", "scheme"))
  for (k in seq_along(configurations)) {
    current <- configurations[[k]]
    if (!all(shared %in% names(current)) ||
        !identical(current[shared], first[shared]))
      stop("Inconsistent batch configuration")
  }
  summaries <- setNames(vector("list", length(expected)), expected)
  for (name in expected) {
    directory <- file.path(batch.dir, name)
    tables <- c("generations", "steps_histograms", "relationship_histograms")
    if (first$format.version == 2L) tables <- c(tables,
      "newest_steps_histograms", "newest_relationship_histograms")
    saved <- lapply(tables, function(table) {
      as.data.frame(nanoparquet::read_parquet(
        file.path(directory, paste0(table, ".parquet"))))
    })
    generations <- saved[[1]]
    columns <- c("generation", "label", "cohort.sizes", "active.size",
                   "pair.count", "elapsed.seconds")
    if (!all(columns %in% names(generations)) ||
        !identical(as.integer(generations$generation),
                    seq.int(0L, config$generations - 1L)) ||
        anyNA(generations) ||
        any(generations$active.size !=
          sizes[match(sub("/.*", "", name), paste0("N_", sizes))] *
          pmin(generations$generation + 1, 3)) ||
        any(generations$pair.count != choose(generations$active.size, 2)))
      stop("Invalid generation summaries: ", name)
    for (j in seq.int(2L, length(saved))) {
      histogram <- saved[[j]]
      columns <- c("generation", "label", "degree", "count", "proportion")
      if (!all(columns %in% names(histogram)) || anyNA(histogram) ||
          any(!is.finite(histogram$count)) || any(histogram$count < 0) ||
          any(histogram$count != floor(histogram$count)) ||
          anyDuplicated(histogram[c("generation", "degree")]) ||
          !setequal(histogram$generation, generations$generation))
        stop("Invalid histogram summaries: ", name)
      categories <- unique(histogram$degree)
      if (!Inf %in% categories || any(categories <= 0) ||
          any(is.finite(categories) & categories != floor(categories)))
        stop("Invalid distance categories: ", name)
      for (generation in generations$generation) {
        rows <- histogram[histogram$generation == generation, ]
        total <- generations$pair.count[generations$generation == generation]
        if (j >= 4L) total <- choose(
          sizes[match(sub("/.*", "", name), paste0("N_", sizes))], 2)
        if (!setequal(rows$degree, categories) || sum(rows$count) != total ||
            any(abs(rows$proportion - rows$count / total) > 1e-12))
          stop("Incomplete histogram categories or denominator: ", name)
      }
    }
    result <- list(config = config, generations = generations,
                   steps = saved[[2]], relationship = saved[[3]])
    if (first$format.version == 2L) {
      result$population.size <- mapping$population.size[match(name, expected)]
      result$scheme <- mapping$scheme[match(name, expected)]
      result$newest.steps <- saved[[4]]
      result$newest.relationship <- saved[[5]]
    }
    for (prefix in if (first$format.version == 2L) c("", "newest.") else "") {
      a <- result[[paste0(prefix, "steps")]]
      b <- result[[paste0(prefix, "relationship")]]
      if (!identical(a$count[is.infinite(a$degree)],
                     b$count[is.infinite(b$degree)]))
        stop("Inconsistent Unrelated classification: ", name)
    }
    summaries[[name]] <- result
  }
  summaries
}
