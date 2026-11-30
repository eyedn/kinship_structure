# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# sample.degree.sex.R
# ______________________________________________________________________________


sample.degree.sex <- function(population.size) {
  if (population.size %% 2 != 0) stop("Dioecious cohorts require even N")
  sample(rep(c("female", "male"), each = population.size / 2))
}
