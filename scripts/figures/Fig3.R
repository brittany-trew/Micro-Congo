# =============================================================================
# Vertical Thermal Heterogeneity
# Computes spatial maps of peak temperature and vertical thermal spread
# across the forest column for each year, then takes the mean across 2004-2024
# =============================================================================
terraOptions(
  tempdir = "/Volumes/MicroMaze2/tmp",
  memfrac = 0.7
)

scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' ----------------------------------------------------------------------------
#' ----------------------------------------------------------------------------

for(b in 1:length(all.samples)){
  sample.name <- all.samples[[b]]
  outpath <- paste0(out.data, sample.name, "/verticalSummary/")

  # 3A: Mean of vertical standard deviation in Daily Tmax
  colsd_all <- rast(list.files(outpath, pattern = "^verticalSD_.*.tif$", full.names = TRUE))
  mean_sd <- app(colsd_all, mean, na.rm = TRUE)

  #' Remove LiDAR artefacts.
  if(sample.name != "MondoBai"){
    outline <- vect(paste0(shp.path,"boundaries/CHM_boundary_",sample.name,".shp"))
    crs(outline) <- defined_proj
  }else{
    r <- ifel(!is.na(mean_sd), 1, NA)
    outline <- as.polygons(
      r,
      aggregate = TRUE,
      na.rm = TRUE
    )
  }
  
  mean_sd <- mask(mean_sd, outline)
  r <- ifel(!is.na(mean_sd), 1, NA)
  outline_small <- as.polygons(
    r,
    aggregate = TRUE,
    na.rm = TRUE
  )
  # Separate individual polygon components
  outline_small <- disagg(outline_small)
  # Retain only the largest polygon
  outline_small <- outline_small[which.max(expanse(outline_small)), ]
  outline_small <- fillHoles(outline_small)
  outline_test <- buffer(outline_small, width = -20)
  plot(mean_sd)
  lines(outline_test, col = "red", lwd = 2)
  
  mean_sd <- mask(mean_sd, outline_test)
  # Remove values above the 98th percentile
  sd_q98 <- terra::global(
    mean_sd,
    fun = stats::quantile,
    probs = 0.98,
    na.rm = TRUE
  )[1, 1]
  mean_sd <- ifel(mean_sd > sd_q98, NA, mean_sd)
  plot(mean_sd)
  
  writeRaster(
    mean_sd,
    paste0(plot.path, "Fig3A_",sample.name,".tif"),
    overwrite = TRUE
  )
  message("  Fig 3A written for: ",sample.name,".")
  
  #' --------------------------------------------------------------------------
  #' Vertical range in daily maximum temperatures
  
  max_files <- sort(list.files(
    outpath,
    pattern = "^colmax_[0-9]{4}\\.tif$",
    full.names = TRUE
  ))
  
  range_files <- sort(list.files(
    outpath,
    pattern = "^verticalRange_[0-9]{4}\\.tif$",
    full.names = TRUE
  ))
  
  # Check that the same years are available
  max_years <- sub(
    "^colmax_([0-9]{4})\\.tif$",
    "\\1", basename(max_files)
  )
  
  range_years <- sub(
    "^verticalRange_([0-9]{4})\\.tif$",
    "\\1", basename(range_files)
  )
  
  stopifnot(
    length(max_files) > 0,
    identical(max_years, range_years)
  )
  
  # Load daily raster stacks
  colmax_all <- rast(max_files)
  colrange_all <- rast(range_files)
  
  stopifnot(
    compareGeom(colmax_all, colrange_all),
    nlyr(colmax_all) == nlyr(colrange_all)
  )
  
  #' Mean daily vertical range across all days
  mean_range <- app(colrange_all, mean, na.rm = TRUE)
  mean_range <- mask(mean_range, mean_sd)
  
  writeRaster(
    mean_range,
    paste0(plot.path, "mean_range_", sample.name, ".tif"),
    overwrite = TRUE
  )
  
  message("Mean vertical range written for: ", sample.name)
  
  #' Maximum daily vertical range across all days
  max_range <- app(colrange_all, max, na.rm = TRUE)
  max_range <- mask(max_range, mean_sd)
  
  writeRaster(
    max_range,
    paste0(plot.path, "max_range_", sample.name, ".tif"),
    overwrite = TRUE
  )
  
  message("Maximum vertical range written for: ", sample.name)
  
  #' --------------------------------------------------------------------------
  #' Fig. 3B: Mean vertical range on the hottest 5% of days
  
  # Restrict calculation to the study area
  colmax_all <- mask(colmax_all, mean_sd)
  
  # Spatial mean of column Tmax for each day
  daily_forest_tmax <- terra::global(
    colmax_all,
    fun = "mean",
    na.rm = TRUE
  )[, 1]
  
  # Identify the hottest 5% of days at each site
  hot_cutoff <- quantile(
    daily_forest_tmax,
    probs = 0.95,
    na.rm = TRUE
  )
  
  hot_day_indices <- which(daily_forest_tmax >= hot_cutoff)
  
  message(
    sample.name, ": ",
    length(hot_day_indices),
    " hot days selected from ",
    nlyr(colmax_all)
  )
  
  # Mean daily vertical range during extreme heat
  mean_range_hot_days <- mean(
    colrange_all[[hot_day_indices]],
    na.rm = TRUE
  )
  
  mean_range_hot_days <- mask(mean_range_hot_days, mean_sd)
  
  writeRaster(
    mean_range_hot_days,
    paste0(plot.path, "Fig3B_", sample.name, ".tif"),
    overwrite = TRUE
  )
  
  message("Fig 3B written for: ", sample.name)
  
  rm(colmax_all, colrange_all)
  gc()
  
}
