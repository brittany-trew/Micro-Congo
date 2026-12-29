build_tmax_stack <- function(tmaxpath, site) {
  
  #' Load files in ascending height order
  files <- list.files(
    tmaxpath,
    pattern = "^MeanDailyMax_[0-9.]+m\\.tif$",
    full.names = TRUE
  )
  
  heights <- as.numeric(
    sub("m\\.tif$", "", sub(".*MeanDailyMax_", "", files))
  )
  
  ord <- order(heights)
  heights <- heights[ord]
  files <- files[ord]
  
  stopifnot(length(files) > 0, all(diff(heights) > 0))
  
  #' Build temperature stack
  r <- rast(files)
  stopifnot(nlyr(r) == length(heights))
  
  names(r) <- paste0("h_", gsub("\\.", "p", heights))
  r[!is.finite(r)] <- NA
  
  #' Apply study area mask
  template <- rast(
    file.path(out.data, "pca_clusters",
              paste0(site, "_pca_masked.tif"))
  )
  
  compareGeom(r, template, stopOnError = TRUE)
  r <- mask(r, template)
  
  return(list(r = r, heights = heights))
}
