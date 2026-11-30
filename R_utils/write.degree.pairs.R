# ______________________________________________________________________________
# Aydin Karatas
# ___
# University of Southern California
# Department of Quantitative and Computational Biology
# Mooney Lab
# kinship_structure
# ___
# write.degree.pairs.R
# ______________________________________________________________________________


write.degree.pairs <- function(state, output.dir, rows.per.part = 1000000L) {
  if (length(rows.per.part) != 1L || !is.finite(rows.per.part) ||
      rows.per.part < 1 || rows.per.part > 1000000 ||
      rows.per.part != floor(rows.per.part)) stop("Invalid rows.per.part")
  dir.create(output.dir, showWarnings = FALSE)
  part <- 0L
  total <- 0
  for (b in seq_along(state$blocks)) for (a in seq_len(b)) {
    left <- state$blocks[[a]]
    right <- state$blocks[[b]]
    key <- paste(left$key, right$key, sep = ":")
    tile <- get(key, envir = state$tiles, inherits = FALSE)
    count <- if (a == b) choose(length(left$ids), 2) else
      as.double(length(left$ids)) * length(right$ids)
    if (length(tile$steps) != count || length(tile$relationship) != count)
      stop("Incomplete final tile: ", key)
    if (count == 0) next
    for (start in seq(1, count, by = rows.per.part)) {
      index <- seq(start, min(count, start + rows.per.part - 1))
      if (a == b) {
        j <- floor((1 + sqrt(8 * (index - 1) + 1)) / 2) + 1
        i <- index - (j - 1) * (j - 2) / 2
      } else {
        i <- (index - 1) %% length(left$ids) + 1
        j <- (index - 1) %/% length(left$ids) + 1
      }
      steps <- as.double(tile$steps[index])
      relationship <- as.double(tile$relationship[index])
      steps[steps == 255] <- Inf
      relationship[relationship == 255] <- Inf
      pairs <- data.frame(id.1 = left$ids[i], id.2 = right$ids[j],
                          steps = steps, relationship = relationship)
      part <- part + 1L
      nanoparquet::write_parquet(pairs, file.path(output.dir,
        sprintf("part-%08d.parquet", part)), compression = "snappy")
      total <- total + length(index)
    }
  }
  if (total != choose(as.double(nrow(state$individuals)), 2))
    stop("Final pair count mismatch")
  invisible(total)
}
