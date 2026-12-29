#' Calculate annual mean Tmax across selected heights
mean_tmax <- function(r, years) {
  
  idx <- rep(years, times = nlyr(r) / length(years))
  
  annual <- tapp(r, index = idx, fun = mean, na.rm = TRUE)
  annual[!is.finite(annual)] <- NA
  names(annual) <- as.character(years)
  
  return(annual)
}
