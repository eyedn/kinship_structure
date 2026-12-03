# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# test_degree_mapping.R
# ______________________________________________________________________________


helpers <- new.env(parent = globalenv())
for (file in list.files("R_utils", "\\.R$", full.names = TRUE))
  sys.source(file, helpers)
dir.create("tests/artifacts", recursive = TRUE, showWarnings = FALSE)
root <- tempfile("mapping_", tmpdir = "tests/artifacts")
dir.create(root)
outputs <- list()
helpers$run.degree.simulation <- function(config, population.size, scheme) {
  list(population.size = population.size, scheme = scheme,
       seed = config$seed)
}
helpers$write.degree.results <- function(result, output) {
  outputs[[length(outputs) + 1L]] <<- c(result, list(output = output))
}
for (sizes in list(helpers$make.degree.config()$population.sizes, c(8L, 4L))) {
  config <- helpers$make.degree.config(population.sizes = sizes)
  outputs <- list()
  for (index in seq_len(2 * length(sizes)))
    helpers$run.degree.batch(config, root, index)
  for (index in seq_along(outputs)) {
    expected.size <- sizes[ceiling(index / 2)]
    expected.scheme <- c("monogamous", "nonmonogamous")[(index - 1) %% 2 + 1]
    stopifnot(outputs[[index]]$population.size == expected.size,
      outputs[[index]]$scheme == expected.scheme, outputs[[index]]$seed == 1,
      outputs[[index]]$output == file.path(normalizePath(root),
        paste0("N_", expected.size), expected.scheme))
  }
  for (index in c(0, length(outputs) + 1, NA, 1.5))
    stopifnot(inherits(try(helpers$run.degree.batch(config, root, index),
                          silent = TRUE), "try-error"))
  outputs <- list()
  helpers$run.degree.batch(config, root)
  stopifnot(length(outputs) == 2 * length(sizes))
}
unlink(root, recursive = TRUE)
cat("Default two-task array mappings, custom lists and sequential parity: PASS\n")
