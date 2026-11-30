# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# ensure.degree.dependencies.R
# ______________________________________________________________________________


ensure.degree.dependencies <- function(
    packages = c("nanoparquet", "ggplot2", "scales", "magick", "svglite"),
    library = NULL, installer = utils::install.packages,
    available = requireNamespace, lock.timeout = 1800) {
  if (is.null(library)) {
    library <- Sys.getenv("KINSHIP_DEGREE_R_LIBRARY", unset = "")
    if (!nzchar(library)) library <- strsplit(
      Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1]
    if (is.na(library) || !nzchar(library)) {
      library <- file.path("~", "R", "kinship_structure", R.version$platform,
        paste(R.version$major,
          strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = "."))
    }
  }
  library <- path.expand(library)
  if (dir.exists(library)) .libPaths(c(library, .libPaths()))
  missing <- packages[!vapply(packages, available, logical(1), quietly = TRUE)]
  if (!length(missing)) return(invisible(packages))
  dir.create(library, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(library) || file.access(library, 2) != 0L) {
    stop("Cannot write R library: ", library,
         ". Set KINSHIP_DEGREE_R_LIBRARY to a writable directory.")
  }
  library <- normalizePath(library, mustWork = TRUE)
  .libPaths(c(library, .libPaths()))
  # Array tasks share one installer; recheck after the preceding task finishes.
  lock <- file.path(library, ".kinship-degree-install.lock")
  start <- Sys.time()
  waiting <- FALSE
  while (!dir.create(lock, showWarnings = FALSE)) {
    if (!waiting) message("Waiting for dependency installation: ", lock)
    waiting <- TRUE
    if (as.numeric(difftime(Sys.time(), start, units = "secs")) >= lock.timeout)
      stop("Timed out waiting for dependency installation lock: ", lock)
    Sys.sleep(2)
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  missing <- packages[!vapply(packages, available, logical(1), quietly = TRUE)]
  if (!length(missing)) return(invisible(packages))
  message("Installing missing R packages into ", library, ": ",
          paste(missing, collapse = ", "))
  repositories <- getOption("repos")
  if (!length(repositories))
    repositories <- c(CRAN = "https://cloud.r-project.org")
  repositories[repositories == "@CRAN@"] <- "https://cloud.r-project.org"
  old.timeout <- getOption("timeout")
  options(timeout = max(600, old.timeout))
  on.exit(options(timeout = old.timeout), add = TRUE)
  installer(missing, lib = library, repos = repositories, Ncpus = 1L)
  missing <- packages[!vapply(packages, available, logical(1), quietly = TRUE)]
  if (length(missing)) stop("R packages still unavailable after installation: ",
    paste(missing, collapse = ", "), ". Check the installation log above; ",
    "network access and required system libraries must be available.")
  invisible(packages)
}
