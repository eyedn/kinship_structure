# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# degree.ibd.parameters.R
# ______________________________________________________________________________


degree.ibd.parameters <- function(degrees, settings = make.ibd.config()) {
  if (anyNA(degrees) || any(degrees <= 0) ||
      any(is.finite(degrees) & degrees != floor(degrees)))
    stop("Invalid relationship degrees for IBD mixture")
  degrees <- sort(unique(degrees))
  meioses <- degrees + settings$meioses.offset
  mean.length <- 100 / meioses
  segments <- numeric(length(degrees))
  finite <- is.finite(degrees)
  segments[finite] <- 2 * settings$genome.length.cm * 2^(-degrees[finite]) /
    mean.length[finite]
  data.frame(degree = degrees, meioses = meioses,
    mean.length.cm = mean.length, segments.per.pair = segments)
}
