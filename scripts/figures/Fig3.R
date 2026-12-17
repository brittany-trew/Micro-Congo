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
  # Remove values above the 95th percentile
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
  
  #' Additional Info: Vertical Range in daily tmax
  colrange_all <- rast(list.files(outpath, pattern = "^verticalRange_.*.tif$", full.names = TRUE))
  max_range <- app(colrange_all, max, na.rm = TRUE)
  
  #' Remove LiDAR artefacts.
  max_range <- mask(max_range, outline_test)
  max_range <- mask(max_range, mean_sd)
  plot(max_range)

  writeRaster(
    max_range,
    paste0(plot.path, "max_range_",sample.name,".tif"),
    overwrite = TRUE
  )
  message("  Max range written for: ",sample.name,".")
  
  #' 3B Mean Vertical range on the hottest 5% of days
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
  
  # Check that the same years are available for both variables
  max_years <- sub(
    "^colmax_([0-9]{4})\\.tif$",
    "\\1",
    basename(max_files)
  )
  range_years <- sub(
    "^verticalRange_([0-9]{4})\\.tif$",
    "\\1",
    basename(range_files)
  )
  
  stopifnot(
    length(max_files) > 0,
    length(range_files) > 0,
    identical(max_years, range_years)
  )
  
  # Load daily raster stacks
  colmax_all <- rast(max_files)
  colrange_all <- rast(range_files)
  
  # Confirm matching geometry and number/order of days
  stopifnot(nlyr(colmax_all) == nlyr(colrange_all))
  
  #' Calc spatial mean of col Tmax for each day to find the hottest days
  daily_forest_tmax <- terra::global(
    colmax_all,
    fun = "mean",
    na.rm = TRUE
  )[, 1]
  
  # Overall hottest 5% of days
  hot_cutoff <- quantile(
    daily_forest_tmax,
    probs = 0.95,
    na.rm = TRUE
  )
  
  hot_day_indices <- which(
    daily_forest_tmax >= hot_cutoff
  )
  
  message(
    "  ", sample.name, ": ",
    length(hot_day_indices),
    " hot days selected from ",
    nlyr(colmax_all)
  )
  
  # Select matching vertical-range layers
  ranges_hot_days <- colrange_all[[hot_day_indices]]
  
  # Mean vertical range during hot days for each forest column
  mean_range_hot_days <- mean(
    ranges_hot_days,
    na.rm = TRUE
  )
  
  #' Remove LiDAR artefacts.
  mean_range_hot_days <- mask(mean_range_hot_days, outline_test)
  mean_range_hot_days <- mask(mean_range_hot_days, mean_sd)
  plot(mean_range_hot_days)
  
  writeRaster(
    mean_range_hot_days,
    paste0(plot.path, "Fig3B_",sample.name,".tif"),
    overwrite = TRUE
  )
  message("  Fig 3B written for: ",sample.name,".")
  
  
  #' 3C Temporal microclimate heterogeneity
  temporal_files <- sort(list.files(
    outpath,
    pattern = "^temporalSD_.*\\.tif$",
    full.names = TRUE
  ))
  
  # Skip sites that have not finished processing
  if (length(temporal_files) == 0) {
    message("  No temporal SD files found for: ",
            sample.name,
            ". Skipping.")
    next
  }
  
  message("  Processing ",
          sample.name,
          " using ",
          length(temporal_files),
          " height layers.")
  
  # Load temporal SD rasters from all heights
  colsd_all <- rast(temporal_files)
  
  # Calculate mean temporal SD across heights
  mean_sd <- app(colsd_all,
                 mean,
                 na.rm = TRUE)
  
  # Apply the existing forest mask
  mean_sd <- mask(mean_sd,
                  mean_range_hot_days)
  plot(mean_sd)
  
  writeRaster(mean_sd,
              paste0(plot.path,
                     "Fig3C_",
                     sample.name,
                     ".tif"),
              overwrite = TRUE)
  
  message("  Fig S4 written for: ",
          sample.name,
          ".")
  
}
