# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# degree.violin.density.R
# ______________________________________________________________________________


degree.violin.density <- function(histogram) {
  finite <- histogram[is.finite(histogram$degree) & histogram$count > 0, ]
  if (!nrow(finite)) {
    return(data.frame(degree = numeric(), density = numeric(),
                      width = numeric()))
  }
  # Evaluate the count-weighted Gaussian mixture on a common degree grid.
  bandwidth <- .5
  grid <- seq(max(0, min(finite$degree) - 3 * bandwidth),
              max(finite$degree) + 3 * bandwidth, length.out = 512L)
  weights <- finite$count / sum(finite$count)
  density <- vapply(grid, function(value) {
    sum(weights * stats::dnorm(value, finite$degree, bandwidth))
  }, numeric(1))
  data.frame(degree = grid, density = density, width = density / max(density))
}
