# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# parse.degree.analysis.cli.R
# ______________________________________________________________________________


parse.degree.analysis.cli <- function(args = character(), batch.dir = "") {
  if (length(args)) {
    if (length(args) != 2L || args[1] != "--batch-dir")
      stop("Usage: --batch-dir <explicit batch directory>")
    batch.dir <- args[2]
  }
  if (length(batch.dir) != 1L || is.na(batch.dir) ||
      !nzchar(trimws(batch.dir))) stop("Select an explicit batch directory")
  batch.dir
}
