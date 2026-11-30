# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# sample.parents.R
# ______________________________________________________________________________


sample.parents <- function(previous, population.size,
                           scheme = "monogamous") {
  scheme <- match.arg(scheme, c("monogamous", "nonmonogamous"))
  females <- previous$id[previous$sex == "female"]
  males <- previous$id[previous$sex == "male"]
  if (length(females) != population.size / 2 ||
      length(males) != population.size / 2) stop("Invalid breeding sex balance")
  if (scheme == "monogamous") {
    couples <- data.frame(mother = females,
      father = males[sample.int(length(males))])
    selected <- sample.int(nrow(couples), population.size, replace = TRUE)
    parents <- as.matrix(couples[selected, ])
    couples$offspring.count <- tabulate(selected, nbins = nrow(couples))
  } else {
    parents <- cbind(
      females[sample.int(length(females), population.size, replace = TRUE)],
      males[sample.int(length(males), population.size, replace = TRUE)])
    couples <- unique(data.frame(mother = parents[, 1], father = parents[, 2]))
    keys <- paste(parents[, 1], parents[, 2], sep = ":")
    couples$offspring.count <- tabulate(match(keys,
      paste(couples$mother, couples$father, sep = ":")), nbins = nrow(couples))
  }
  colnames(parents) <- c("parent.1", "parent.2")
  list(parents = parents, mating.pairs = couples)
}
