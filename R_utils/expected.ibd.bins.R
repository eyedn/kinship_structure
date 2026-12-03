# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# expected.ibd.bins.R
# ______________________________________________________________________________


expected.ibd.bins <- function(parameters, pair.counts, breaks) {
  weights <- pair.counts * parameters$segments.per.pair
  probabilities <- numeric(length(breaks) - 1L)
  if (sum(weights) == 0) return(probabilities)
  for (k in which(weights > 0)) {
    probabilities <- probabilities + weights[k] / sum(weights) *
      (-diff(exp(-breaks / parameters$mean.length.cm[k])))
  }
  probabilities
}
