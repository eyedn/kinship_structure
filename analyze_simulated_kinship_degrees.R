# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# analyze_simulated_kinship_degrees.R
# ______________________________________________________________________________


# Set this explicitly before sourcing, or edit the default below.
if (!exists("DEFAULT.DEGREE.BATCH.DIR", inherits = FALSE)) {
  DEFAULT.DEGREE.BATCH.DIR <- ""
}

# Illustrative IBD mixture settings; separate from the pedigree simulation seed.
if (!exists("DEFAULT.IBD.SETTINGS", inherits = FALSE)) {
  DEFAULT.IBD.SETTINGS <- list(genome.length.cm = 3000, meioses.offset = 1,
    bin.width.cm = 1, chunk.size = 100000L, seed = 2L)
}

# Locate helpers when sourced, run line by line, or called with Rscript.
SCRIPT.CANDIDATES <- c(
  rev(unlist(lapply(sys.frames(), `[[`, "ofile"), use.names = FALSE)),
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)),
  "analyze_simulated_kinship_degrees.R")
SCRIPT.FILE <- SCRIPT.CANDIDATES[
  !is.na(SCRIPT.CANDIDATES) & file.exists(SCRIPT.CANDIDATES)][1]
SCRIPT.DIR <- dirname(normalizePath(SCRIPT.FILE, mustWork = TRUE))
for (HELPER.FILE in list.files(file.path(SCRIPT.DIR, "R_utils"),
                                pattern = "\\.R$", full.names = TRUE)) {
  source(HELPER.FILE, local = TRUE)
}
BATCH.DIR <- parse.degree.analysis.cli(
  if (!interactive() && sys.nframe() == 0L)
    commandArgs(trailingOnly = TRUE) else character(),
  DEFAULT.DEGREE.BATCH.DIR)
ANALYSIS <- analyze.degree.batch(BATCH.DIR, ibd.settings = DEFAULT.IBD.SETTINGS)
ANALYSIS.DIR <- ANALYSIS$output.dir
SUMMARIES <- ANALYSIS$summaries
PLOTS <- ANALYSIS$plots
STATISTICS <- ANALYSIS$statistics
COMPARISON.PLOTS <- ANALYSIS$comparison.plots
RELATIONSHIP.STATISTICS <- ANALYSIS$relationship.statistics
RELATIONSHIP.PLOTS <- ANALYSIS$relationship.plots
IBD <- ANALYSIS$ibd
IBD.PLOTS <- ANALYSIS$ibd.plots
