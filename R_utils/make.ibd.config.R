# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# make.ibd.config.R
# ______________________________________________________________________________


make.ibd.config <- function(genome.length.cm = 3000, meioses.offset = 1,
                            bin.width.cm = 1, chunk.size = 100000L,
                            seed = 2L) {
  values <- list(genome.length.cm = genome.length.cm,
    meioses.offset = meioses.offset, bin.width.cm = bin.width.cm,
    chunk.size = chunk.size, seed = seed)
  for (name in names(values)) {
    value <- values[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < if (name == "seed") 0 else .Machine$double.eps)
      stop("Invalid IBD setting: ", name)
  }
  for (name in c("chunk.size", "seed")) {
    if (values[[name]] != floor(values[[name]]) ||
        values[[name]] > .Machine$integer.max)
      stop("Invalid integer IBD setting: ", name)
  }
  values
}
