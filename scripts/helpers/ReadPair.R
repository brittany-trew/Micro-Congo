#' Read the raster files
#' Each row represents one cell with both temperature measures.
read_pair <- function(predictor, vertical_file, temporal_file) {
  vertical <- rast(vertical_file)
  temporal <- rast(temporal_file)
  compareGeom(predictor, vertical, temporal, stopOnError = TRUE)
  stopifnot(nlyr(vertical) == 1, nlyr(temporal) == 1)
  
  names(vertical) <- "vertical"
  names(temporal) <- "temporal"
  data <- as.data.frame(c(predictor, vertical, temporal), cells = TRUE, xy = TRUE, na.rm = FALSE)
  data$x_m <- data$x - xmin(predictor)
  data$y_m <- data$y - ymin(predictor)
  dplyr::filter(data, is.finite(vertical) | is.finite(temporal))
}
