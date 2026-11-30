# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# test_degree_entrypoints.R
# ______________________________________________________________________________


for (helper.file in list.files("R_utils", pattern = "\\.R$",
                                full.names = TRUE)) source(helper.file)
dir.create("tests/artifacts", recursive = TRUE, showWarnings = FALSE)
root <- tempfile("entrypoints_", tmpdir = "tests/artifacts")
dir.create(root)
root <- normalizePath(root)
batch <- file.path(root, "batch with spaces")
dir.create(batch)
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(script, args = character()) {
  status <- system2(rscript, shQuote(c(script, args)))
  stopifnot(status == 0)
}
args <- c("--generations", "2", "--population-sizes", "4,6", "--seed", "1",
          "--batch-dir", batch)
run("simulated_kinship_degrees.R", c(args, "--task-index", "2"))
stopifnot(dir.exists(file.path(batch, "N_4/nonmonogamous")),
          !dir.exists(file.path(batch, "N_6")))
for (index in c(1, 3, 4)) run("simulated_kinship_degrees.R",
  c(args, "--task-index", as.character(index)))
loaded <- read.degree.batch(batch)
stopifnot(identical(names(loaded), c("N_4/monogamous", "N_4/nonmonogamous",
  "N_6/monogamous", "N_6/nonmonogamous")))
files <- list.files(batch, full.names = TRUE, recursive = TRUE)
hashes <- tools::md5sum(files)
run("analyze_simulated_kinship_degrees.R", c("--batch-dir", batch))
first <- list.files(batch, pattern = "^analysis_", full.names = TRUE)
stopifnot(length(first) == 1)
plot.path <- file.path(first, "final_steps_active.rds")
# A fresh R session loads the serialized ggplot and performs local SVG export.
driver <- file.path(root, "source_and_svg.R")
writeLines(c(
  paste0("DEFAULT.DEGREE.BATCH.DIR <- ", deparse(batch)),
  'source("analyze_simulated_kinship_degrees.R")',
  'stopifnot(length(SUMMARIES) == 4, length(COMPARISON.PLOTS) == 6)',
  'library(ggplot2)',
  paste0("plot <- readRDS(", deparse(plot.path), ")"),
  paste0("ggplot2::ggsave(", deparse(file.path(root, "local.svg")),
           ', plot, width = 8, height = 6, device = svglite::svglite)')),
  driver)
run(driver, "--unrelated-argument")
# Also deserialize and export in a session that has never run analysis.
fresh.driver <- file.path(root, "fresh_svg.R")
writeLines(c('library(ggplot2)',
  paste0("plot <- readRDS(", deparse(plot.path), ")"),
  paste0("ggsave(", deparse(file.path(root, "fresh.svg")),
           ', plot, width = 8, height = 6, device = svglite::svglite)')),
  fresh.driver)
run(fresh.driver)
stopifnot(file.info(file.path(root, "fresh.svg"))$size > 0)
stopifnot(file.info(file.path(root, "local.svg"))$size > 0,
          length(list.files(batch, pattern = "^analysis_")) == 2,
          identical(tools::md5sum(files), hashes))
second <- setdiff(list.files(batch, pattern = "^analysis_", full.names = TRUE),
                   first)
for (name in c("N_4/monogamous", "N_4/nonmonogamous",
  "N_6/monogamous", "N_6/nonmonogamous")) {
  for (metric in c("steps", "relationship")) {
    file <- paste0(metric, "_first10_faceted.rds")
    cli <- readRDS(file.path(first, name, file))
    sourced <- readRDS(file.path(second, name, file))
    stopifnot(identical(cli$data, sourced$data),
              isTRUE(all.equal(cli$labels, sourced$labels)))
  }
}
cat("Array selection, CLI/source parity, immutable data and fresh SVG: PASS\n")
unlink(root, recursive = TRUE)
