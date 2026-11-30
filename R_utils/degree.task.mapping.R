# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# degree.task.mapping.R
# ______________________________________________________________________________


degree.task.mapping <- function(config) {
  data.frame(population.size = rep(config$population.sizes, each = 2L),
    scheme = rep(c("monogamous", "nonmonogamous"),
                 length(config$population.sizes)))
}
