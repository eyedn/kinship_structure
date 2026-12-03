# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# test_degree_pipeline.R
# ______________________________________________________________________________


for (helper.file in list.files("R_utils", pattern = "\\.R$",
                                full.names = TRUE)) source(helper.file)
stopifnot(exists("write.degree.pairs"), exists("read.degree.batch"))
stopifnot(requireNamespace("nanoparquet", quietly = TRUE))
estimate <- degree.estimates(make.degree.config(), 10000)
stopifnot(estimate$output.bytes >= 32 * choose(30000, 2))
config <- make.degree.config(generations = 5, population.sizes = 4,
                             block.size = 2)
result <- run.degree.simulation(config, 4, "monogamous")
stopifnot(min(result$final.state$individuals$generation) == 2)
dir.create("tests/artifacts", recursive = TRUE, showWarnings = FALSE)
root <- tempfile("degree_test_", tmpdir = "tests/artifacts")
dir.create(root)
batch <- file.path(root, "batch")
dir.create(batch)
output <- file.path(batch, "N_4", "monogamous")
write.degree.results(result, output, rows.per.part = 7)
stopifnot(all(grepl("\\.parquet$", list.files(output, recursive = TRUE))))
parts <- list.files(file.path(output, "final_pairs"), full.names = TRUE)
stopifnot(length(parts) > 1,
          all(vapply(parts, function(x) nrow(nanoparquet::read_parquet(x)) <= 7,
                     logical(1))))
pairs <- do.call(rbind, lapply(parts, nanoparquet::read_parquet))
pairs <- pairs[order(pairs$id.2, pairs$id.1), ]
rownames(pairs) <- NULL
state <- result$final.state
expected <- pairs
expected$steps <- degree.values(state, match(pairs$id.1, state$individuals$id),
  match(pairs$id.2, state$individuals$id), "steps")
expected$relationship <- degree.values(state,
  match(pairs$id.1, state$individuals$id),
  match(pairs$id.2, state$individuals$id), "relationship")
stopifnot(nrow(pairs) == choose(12, 2), !anyDuplicated(pairs[1:2]),
          all(pairs$id.1 < pairs$id.2),
          isTRUE(all.equal(pairs, expected, check.attributes = FALSE)))
parents <- nanoparquet::read_parquet(file.path(output, "parents.parquet"))
stopifnot(all(is.na(parents$parent.1[parents$generation == 0])))
# A single packed tile larger than the production buffer limit is sliced.
large.state <- initialize.degree.state(1500, block.size = 4096)
large.dir <- file.path(root, "large_pairs")
write.degree.pairs(large.state, large.dir)
large.parts <- list.files(large.dir, full.names = TRUE)
large.tables <- lapply(large.parts, nanoparquet::read_parquet)
stopifnot(length(large.parts) == 2,
          identical(vapply(large.tables, nrow, integer(1)),
                      c(1000000L, 124250L)),
          all(vapply(large.tables, function(x) all(is.infinite(x$steps)) &&
            all(x$id.1 < x$id.2), logical(1))))
rm(large.state, large.tables)
# Missing pair parts fail metadata preflight before analysis creates a directory.
held.part <- file.path(root, "held_part.parquet")
stopifnot(file.rename(parts[1], held.part))
stopifnot(inherits(try(analyze.degree.batch(batch), silent = TRUE),
                   "try-error"),
          !length(list.files(batch, pattern = "^analysis_")))
stopifnot(file.rename(held.part, parts[1]))
write.degree.results(run.degree.simulation(config, 4, "nonmonogamous"),
  file.path(batch, "N_4", "nonmonogamous"))
loaded <- read.degree.batch(batch)
stopifnot(identical(names(loaded), c("N_4/monogamous", "N_4/nonmonogamous")),
          isTRUE(all.equal(loaded[["N_4/monogamous"]]$steps, result$steps,
                           check.attributes = FALSE)))
failed <- try(write.degree.results(result, output), silent = TRUE)
stopifnot(inherits(failed, "try-error"))
broken <- result
broken$final.state$tiles <- new.env(parent = emptyenv())
failed <- try(write.degree.results(broken, file.path(batch, "N_broken")),
              silent = TRUE)
stopifnot(inherits(failed, "try-error"),
          !dir.exists(file.path(batch, "N_broken")),
          !any(grepl("staging", list.files(batch, all.files = TRUE))))
# Required batch sizes are validated before any rendering/output creation.
configuration <- nanoparquet::read_parquet(file.path(output, "configuration.parquet"))
configuration$expected.population.sizes <- "4,6"
nanoparquet::write_parquet(configuration,
                     file.path(output, "configuration.parquet"))
stopifnot(inherits(try(read.degree.batch(batch), silent = TRUE),
                   "try-error"))
configuration$expected.population.sizes <- "4"
nanoparquet::write_parquet(configuration,
                     file.path(output, "configuration.parquet"))
# Numeric infinities and counts above R's integer limit round-trip unchanged.
large <- data.frame(degree = c(Inf, 1), count = c(2^32, 0),
                    parent = c(NA_real_, 1))
nanoparquet::write_parquet(large, file.path(root, "roundtrip.parquet"))
stopifnot(identical(as.data.frame(nanoparquet::read_parquet(
  file.path(root, "roundtrip.parquet"))), large))
cat("Simulation baseline, Parquet, pairs, publication and validation: PASS\n")
# Analysis must not invoke simulation, even if that function would fail.
simulate <- run.degree.simulation
run.degree.simulation <- function(...) stop("Analysis called simulation")
simulation.files <- list.files(output, recursive = TRUE, full.names = TRUE)
simulation.hashes <- tools::md5sum(simulation.files)
first <- analyze.degree.batch(batch, width = 300, height = 200)
first.files <- list.files(first$output.dir, recursive = TRUE, full.names = TRUE)
first.hashes <- tools::md5sum(first.files)
second <- analyze.degree.batch(batch, width = 300, height = 200)
stopifnot(first$output.dir != second$output.dir,
          dir.exists(first$output.dir), length(first$plots[["N_4/monogamous"]]) == 4,
          length(first$comparison.plots) == 6,
          length(first$relationship.plots) == 0,
          length(first$ibd.plots) == 2,
          identical(first$ibd, second$ibd))
for (combination in names(first$plots)) {
  for (metric in c("steps", "relationship")) {
    for (selection in c("first10", "snapshots")) stopifnot(file.exists(
      file.path(first$output.dir, combination,
        paste0(metric, "_", selection, "_faceted.png"))))
    stopifnot(file.exists(file.path(first$output.dir, combination,
      paste0(metric, "_histogram.gif"))))
  }
  for (plot.name in names(first$ibd.plots[[combination]]))
    stopifnot(inherits(first$ibd.plots[[combination]][[plot.name]], "ggplot"))
}
for (name in c("relationship_timeseries_statistics", "ibd_settings",
  "ibd_parameters", "ibd_segment_totals", "ibd_length_histograms")) {
  path <- file.path(first$output.dir, paste0(name, ".parquet"))
  stopifnot(file.exists(path), nrow(nanoparquet::read_parquet(path)) > 0)
}
saved.histograms <- nanoparquet::read_parquet(
  file.path(first$output.dir, "ibd_length_histograms.parquet"))
stopifnot(identical(saved.histograms$expected.count,
  first$ibd$histograms$expected.count),
  !any(file.exists(file.path(first$output.dir, paste0(c(
    "relationship_mode_timeseries", "unrelated_percentage_timeseries",
    "relationship_timeseries_n1000"), ".png")))))
figures <- list.files(first$output.dir, recursive = TRUE, full.names = TRUE)
stopifnot(sum(grepl("\\.png$", figures)) == 18,
          sum(grepl("\\.rds$", figures)) == 18,
          sum(grepl("\\.gif$", figures)) == 4)
for (path in figures[grepl("\\.rds$", figures)]) {
  stopifnot(inherits(readRDS(path), "ggplot"))
}
# Source ignores commandArgs(); the caller environment can set the default.
source.env <- new.env(parent = globalenv())
source.env$DEFAULT.DEGREE.BATCH.DIR <- normalizePath(batch)
source("analyze_simulated_kinship_degrees.R",
         local = source.env)
stopifnot(length(source.env$SUMMARIES) == 2,
          length(source.env$COMPARISON.PLOTS) == 6,
          length(source.env$IBD.PLOTS) == 2,
          length(source.env$RELATIONSHIP.PLOTS) == 0,
          source.env$IBD$settings$genome.length.cm == 250)
stopifnot(identical(tools::md5sum(simulation.files), simulation.hashes),
  identical(tools::md5sum(first.files), first.hashes))
cat("Analysis reruns, static plot objects and sourced execution: PASS\n")
# Historical fixture uses its actual labels and distances, without new fields.
legacy <- file.path(root, "legacy", "N_4")
dir.create(legacy, recursive = TRUE)
reference <- dget("tests/fixtures/degree_baseline.R")
reference$generations$elapsed.seconds <- 0
configuration$format.version <- 1L
configuration$scheme <- configuration$expected.schemes <- NULL
for (name in c("configuration", "package_versions")) {
  table <- if (name == "configuration") configuration else
    nanoparquet::read_parquet(file.path(output, paste0(name, ".parquet")))
  nanoparquet::write_parquet(table, file.path(legacy, paste0(name, ".parquet")))
}
for (name in c("parents", "generations", "steps", "relationship")) {
  filename <- if (name %in% c("steps", "relationship"))
    paste0(name, "_histograms") else name
  nanoparquet::write_parquet(reference[[name]],
    file.path(legacy, paste0(filename, ".parquet")))
}
dir.create(file.path(legacy, "final_pairs"))
nanoparquet::write_parquet(reference$final.pairs,
  file.path(legacy, "final_pairs", "part-00000001.parquet"))
old <- analyze.degree.batch(dirname(legacy), width = 300, height = 200)
stopifnot(identical(names(old$summaries), "N_4"),
  is.null(old$summaries$N_4$scheme), is.null(old$statistics$events),
  !length(old$comparison.plots), length(old$plots$N_4) == 4,
  isTRUE(all.equal(old$summaries$N_4$steps, reference$steps,
                        check.attributes = FALSE)))
# Founders-only historical odd N is valid and receives no new labels.
odd <- file.path(root, "odd", "N_3")
dir.create(file.path(odd, "final_pairs"), recursive = TRUE)
configuration$population.size <- 3L
configuration$expected.population.sizes <- "3"
configuration$generations <- 1L
histogram <- data.frame(generation = 0L, label = "G0", degree = Inf,
                        count = 3, proportion = 1)
odd.tables <- list(configuration = configuration,
  parents = data.frame(id = 1:3, generation = 0L,
                       parent.1 = NA_integer_, parent.2 = NA_integer_),
  generations = data.frame(generation = 0L, label = "G0", cohort.sizes = "G0=3",
    active.size = 3L, pair.count = 3, elapsed.seconds = 0),
  steps_histograms = histogram, relationship_histograms = histogram,
  package_versions = data.frame(package = "R", version = as.character(getRversion())))
for (name in names(odd.tables)) nanoparquet::write_parquet(odd.tables[[name]],
  file.path(odd, paste0(name, ".parquet")))
nanoparquet::write_parquet(data.frame(id.1 = c(1, 1, 2), id.2 = c(2, 3, 3),
  steps = Inf, relationship = Inf),
  file.path(odd, "final_pairs", "part-00000001.parquet"))
odd.loaded <- read.degree.batch(dirname(odd))
stopifnot(odd.loaded$N_3$config$population.sizes == 3L,
          is.null(odd.loaded$N_3$scheme))
cat("Historical version-1 analysis, including odd N: PASS\n")
# A small N=1,000 pilot exercises publication and interactive exposure.
n1000.batch <- file.path(root, "n1000")
n1000.config <- make.degree.config(generations = 2, population.sizes = 1000,
  block.size = 256)
for (scheme in c("monogamous", "nonmonogamous")) {
  pilot <- simulate(n1000.config, 1000, scheme)
  write.degree.results(pilot, file.path(n1000.batch, "N_1000", scheme))
}
source.env$DEFAULT.DEGREE.BATCH.DIR <- normalizePath(n1000.batch)
source("analyze_simulated_kinship_degrees.R", local = source.env)
stopifnot(identical(names(source.env$RELATIONSHIP.PLOTS),
  "relationship_timeseries_n1000"))
combined.path <- file.path(source.env$ANALYSIS.DIR,
  "relationship_timeseries_n1000")
stopifnot(file.exists(paste0(combined.path, ".png")),
  inherits(readRDS(paste0(combined.path, ".rds")), "ggplot"),
  nrow(source.env$RELATIONSHIP.STATISTICS) == 4)
for (name in c("relationship_mode_timeseries",
  "unrelated_percentage_timeseries")) {
  stopifnot(!any(file.exists(file.path(source.env$ANALYSIS.DIR,
    paste0(name, c(".png", ".rds"))))))
}
file.copy(paste0(combined.path, ".png"),
  "tests/artifacts/n1000_integration.png", overwrite = TRUE)
cat("N=1,000 combined figure publication and interactive exposure: PASS\n")
unlink(root, recursive = TRUE)
