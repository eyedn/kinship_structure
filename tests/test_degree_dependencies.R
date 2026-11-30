# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# test_degree_dependencies.R
# ______________________________________________________________________________


for (file in list.files("R_utils", "\\.R$", full.names = TRUE)) source(file)
dir.create("tests/artifacts", recursive = TRUE, showWarnings = FALSE)
root <- tempfile("dependencies_", tmpdir = "tests/artifacts")
dir.create(root)
original.paths <- .libPaths()
available.packages <- "present"
calls <- list()
available <- function(package, ...) package %in% available.packages
installer <- function(pkgs, lib, repos, ...) {
  calls[[length(calls) + 1L]] <<- list(pkgs = pkgs, lib = lib, repos = repos)
  available.packages <<- union(available.packages, pkgs)
}
library <- file.path(root, "library")
ensure.degree.dependencies(c("present", "missing"), library = library,
                           available = available, installer = installer)
stopifnot(length(calls) == 1L, identical(calls[[1]]$pkgs, "missing"),
          dir.exists(library), !dir.exists(file.path(library,
            ".kinship-degree-install.lock")))
ensure.degree.dependencies(c("present", "missing"), library = library,
                           available = available, installer = installer)
stopifnot(length(calls) == 1L)
# Failed installation stops before numerical work and releases the lock.
failed <- try(ensure.degree.dependencies("broken", library = library,
  available = available, installer = function(...) NULL), silent = TRUE)
stopifnot(inherits(failed, "try-error"), grepl("broken", failed),
          !dir.exists(file.path(library, ".kinship-degree-install.lock")))
# A task cannot install while another array task holds the shared lock.
dir.create(file.path(library, ".kinship-degree-install.lock"))
failed <- try(ensure.degree.dependencies("missing-again", library = library,
  available = available, installer = installer, lock.timeout = 0), silent = TRUE)
stopifnot(inherits(failed, "try-error"), length(calls) == 1L,
          dir.exists(file.path(library, ".kinship-degree-install.lock")))
unlink(file.path(library, ".kinship-degree-install.lock"), recursive = TRUE)
# Both public pipeline paths perform preflight before doing simulation/analysis.
helpers <- new.env(parent = globalenv())
for (file in list.files("R_utils", "\\.R$", full.names = TRUE))
  sys.source(file, helpers)
helpers$ensure.degree.dependencies <- function(...) stop("dependency sentinel")
for (run in list(function() helpers$run.degree.batch(),
                 function() helpers$analyze.degree.batch(root))) {
  failure <- try(run(), silent = TRUE)
  stopifnot(inherits(failure, "try-error"),
            grepl("dependency sentinel", failure))
}
.libPaths(original.paths)
unlink(root, recursive = TRUE)
cat("Dependency preflight, missing-only installs, locks and failures: PASS\n")
# Two independent R sessions contend for one library and install only once.
dir.create(root)
library <- file.path(root, "concurrent_library")
dir.create(library)
worker <- file.path(root, "worker.R")
writeLines(c(
  paste0("source(", deparse(normalizePath(
    "R_utils/ensure.degree.dependencies.R")), ")"),
  'args <- commandArgs(trailingOnly = TRUE)',
  'available <- function(package, ...) file.exists(file.path(args[1], "ready"))',
  'installer <- function(pkgs, lib, ...) {',
  '  cat("installed\\n", file = file.path(lib, "calls"), append = TRUE)',
  '  Sys.sleep(.3)',
  '  file.create(file.path(lib, "ready"))',
  '}',
  'ensure.degree.dependencies("fake", library = args[1],',
  '  available = available, installer = installer)',
  'file.create(args[2])'), worker)
rscript <- file.path(R.home("bin"), "Rscript")
for (index in 1:2) {
  system2(rscript, shQuote(c(worker, normalizePath(library),
    file.path(normalizePath(root), paste0("done_", index)))),
    stdout = file.path(root, paste0("worker_", index, ".log")),
    stderr = file.path(root, paste0("worker_", index, ".log")), wait = FALSE)
}
deadline <- Sys.time() + 20
while (!all(file.exists(file.path(root, paste0("done_", 1:2))))) {
  if (Sys.time() > deadline) stop("Concurrent dependency workers timed out")
  Sys.sleep(.1)
}
stopifnot(length(readLines(file.path(library, "calls"))) == 1L,
          !dir.exists(file.path(library, ".kinship-degree-install.lock")))
unlink(root, recursive = TRUE)
cat("Concurrent array dependency installation and recheck: PASS\n")
