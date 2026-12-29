#' Sort climate raster files by numerical height
sort_heights <- function(files) {
  heights <- as.numeric(
    sub(".*_([0-9.]+)\\.tif$", "\\1", files)
  )
  
  files[order(heights)]
}
