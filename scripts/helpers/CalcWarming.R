#' Calculate linear warming rate in degrees C per decade
calc_warming <- function(r, years) {
  
  vals <- values(r)
  n_years <- rowSums(is.finite(vals))
  
  #' Retain cells with at least 20 years of temperature data
  cells <- which(n_years >= 20)
  vals <- vals[cells, , drop = FALSE]
  
  #' Calculate ordinary least squares slopes
  warming <- apply(vals, 1, function(x) {
    ok <- is.finite(x)
    cov(years[ok], x[ok]) / var(years[ok])
  })
  
  data.frame(
    cell = cells,
    n_years = n_years[cells],
    warming = warming * 10
  )
}
