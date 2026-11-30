# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# parse.degree.task.cli.R
# ______________________________________________________________________________


parse.degree.task.cli <- function(args, defaults) {
  batch.dir <- NULL
  task.index <- NULL
  simulation.args <- character()
  seen <- character()
  while (length(args)) {
    if (length(args) < 2L || args[1] %in% seen)
      stop("Invalid or duplicate argument")
    name <- args[1]
    value <- args[2]
    if (name == "--batch-dir") {
      if (!nzchar(trimws(value))) stop("Invalid batch directory")
      batch.dir <- value
    } else if (name == "--task-index") {
      if (!grepl("^[0-9]+$", value)) stop("Invalid task index")
      task.index <- as.numeric(value)
    } else simulation.args <- c(simulation.args, name, value)
    seen <- c(seen, name)
    args <- args[-c(1, 2)]
  }
  list(config = parse.degree.cli(simulation.args, defaults),
       batch.dir = batch.dir, task.index = task.index)
}
