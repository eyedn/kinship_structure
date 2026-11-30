# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# test_degree_parquet_backend.R
# ______________________________________________________________________________


for (file in list.files("R_utils", "\\.R$", full.names = TRUE)) source(file)
packages <- eval(formals(ensure.degree.dependencies)$packages)
stopifnot("nanoparquet" %in% packages, !"arrow" %in% packages)
dir.create("tests/artifacts", recursive = TRUE, showWarnings = FALSE)
root <- tempfile("nanoparquet_", tmpdir = "tests/artifacts")
dir.create(root)
config <- make.degree.config(generations = 1, population.sizes = 4)
for (scheme in c("monogamous", "nonmonogamous")) {
  result <- run.degree.simulation(config, 4, scheme)
  write.degree.results(result, file.path(root, "N_4", scheme), rows.per.part = 3)
}
files <- list.files(root, "\\.parquet$", recursive = TRUE, full.names = TRUE)
for (file in files) {
  metadata <- nanoparquet::read_parquet_metadata(file)
  stopifnot(grepl("nanoparquet", metadata$file_meta_data$created_by),
            all(metadata$column_chunks$codec == "SNAPPY"))
}
loaded <- read.degree.batch(root)
stopifnot(length(loaded) == 2,
  nrow(nanoparquet::read_parquet(file.path(root, "N_4", "monogamous",
                                        "mating_pairs.parquet"))) == 0)
unlink(root, recursive = TRUE)
cat("Nanoparquet writer provenance, Snappy, empty tables and preflight: PASS\n")
# Saved version-1 files were written by Arrow before the backend migration.
legacy <- read.degree.batch("tests/fixtures/version1_batch")
reference <- dget("tests/fixtures/degree_baseline.R")
stopifnot(isTRUE(all.equal(legacy$N_4$steps, reference$steps,
                          check.attributes = FALSE)),
  is.null(legacy$N_4$scheme))
cat("Historical Arrow-written version-1 files read with nanoparquet: PASS\n")
