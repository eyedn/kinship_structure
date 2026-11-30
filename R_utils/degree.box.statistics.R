# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# degree.box.statistics.R
# ______________________________________________________________________________


degree.box.statistics <- function(histogram) {
  finite <- histogram[is.finite(histogram$degree) & histogram$count > 0, ]
  finite <- finite[order(finite$degree), ]
  n <- sum(finite$count)
  total <- sum(histogram$count)
  unrelated <- sum(histogram$count[is.infinite(histogram$degree)])
  box <- rep(NA_real_, 5)
  if (n > 0) {
    cumulative <- cumsum(finite$count)
    at.rank <- function(rank) {
      vapply(rank, function(k) finite$degree[which(cumulative >= k)[1]],
             numeric(1))
    }
    h <- 1 + (n - 1) * c(.25, .5, .75)
    quartiles <- at.rank(floor(h)) +
      (h - floor(h)) * (at.rank(ceiling(h)) - at.rank(floor(h)))
    iqr <- quartiles[3] - quartiles[1]
    inside <- finite$degree >= quartiles[1] - 1.5 * iqr &
      finite$degree <= quartiles[3] + 1.5 * iqr
    box <- c(min(finite$degree[inside]), quartiles,
             max(finite$degree[inside]))
  }
  data.frame(ymin = box[1], lower = box[2], middle = box[3], upper = box[4],
    ymax = box[5], finite.count = n, unrelated.count = unrelated,
    unrelated.percentage = if (total > 0) 100 * unrelated / total else NA_real_)
}
