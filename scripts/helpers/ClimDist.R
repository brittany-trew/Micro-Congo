clim_dist <- function(x) {
  #' Convert the vector of climate values into a matrix where:
  #' rows = heights within the forest column
  #' columns = climate variables
  mat <- matrix(
    x,
    ncol = 4,
    byrow = FALSE
  )
  #' Remove heights containing missing values
  mat <- mat[complete.cases(mat), , drop = FALSE]
  #' Require at least two valid heights to calculate
  #' pairwise climatic distinctness
  if(nrow(mat) < 2) {
    return(c(mean_dist = NA_real_, sd_dist = NA_real_))}
  #' Calculate Euclidean pairwise climatic distance
  #' among all heights within the vertical column
  d <- as.numeric(dist(mat))
  #' mean_dist:
  #' Average climatic distinctness among heights
  #' sd_dist:
  #' Variability in climatic distinctness within the column
  c(mean_dist = mean(d),
    sd_dist   = sd(d))
}

