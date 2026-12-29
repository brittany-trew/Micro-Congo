#' Analyse coarse model.
#' 
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' Helpers:
collapse_vertical <- function(files, chm) {
  r.lst <- lapply(files, load_masked, chm = chm)
  r.stk <- rast(r.lst)
  
  r.stk[r.stk < 0] <- NA
  
  n_days <- nlyr(r.lst[[1]])
  index  <- rep(seq_len(n_days), times = length(r.lst))
  print("stack created")
  colmax <- tapp(
    r.stk, index,
    fun = max,
    na.rm = TRUE
  )
  print("colmax created")
  colmin <- tapp(
    r.stk, index,
    fun = min,
    na.rm = TRUE
  )
  
  colsd <- tapp(
    r.stk, index,
    fun = sd,
    na.rm = TRUE
  )
  print("col sd created")
  col95 <- tapp(
    r.stk,
    index,
    fun = function(x, ...) {
      quantile(
        x,
        probs = 0.95,
        na.rm = TRUE,
        names = FALSE
      )
    }
  )
  print("col95 created")
  gc()
  
  return(list(
    colmax = colmax,
    colmin = colmin,
    colsd  = colsd,
    col95  = col95
  ))
}

# Extract height (metres) from parent folder name
# e.g. ".../dailyTemps/5.0m/DailyMax_2009.tif" -> 5
get_height <- function(f) {
  as.numeric(sub(".*_([0-9.]+)m\\.tif$", "\\1", basename(f)))
}

# Load a single height-band raster, resample to CHM grid, then mask pixels
# where canopy height is below this height band (i.e. above canopy)
load_masked <- function(f, chm) {
  hh <- get_height(f)
  r  <- terra::resample(rast(f), chm)
  ifel(chm <= hh, NA, r)
}

chm <- rast(paste0(head.path,"chm.tif"))
inpath <- paste0(out.data,"coarse_results/")
outpath <- paste0(out.data,"coarse_rasters/")
dir.create(outpath)

#' [Loop for each year]
#' Loads daily max for each year.
#' Calculates summaries of the vertical columns for each day.
#' and saves as yearly files: eg., verticalSD_2018.tif.
yr.seq <- seq(2004, 2024, 1)

for(i in 1:length(yr.seq)){
  yr <- yr.seq[[i]]
  
  message("Processing ", yr, " ...")
  
  files_max <- list.files(
    inpath,
    pattern    = paste0("DailyMax_", yr, ".*.tif$"),
    recursive = T,
    full.names = TRUE
  )
  print(head(files_max))
  heights <- as.numeric(
    sub(".*_([0-9.]+)m\\.tif$", "\\1", basename(files_max))
  )
  files_max <- files_max[order(heights)]
  
  # Max, Min and SD of vertical columns.
  minmax <- collapse_vertical(files_max, chm)
  gc()
  # Daily vertical spread in peak temperatures
  r_range <- minmax$colmax - minmax$colmin
  
  print("writing rasters.")
  writeRaster(minmax$colmax, paste0(outpath, "colmax_", yr, ".tif"), overwrite = TRUE)
  writeRaster(r_range, paste0(outpath, "verticalRange_", yr, ".tif"), overwrite = TRUE)
  writeRaster(minmax$colsd, paste0(outpath, "verticalSD_", yr, ".tif"), overwrite = TRUE)
  writeRaster(minmax$col95, paste0(outpath, "colmax95_", yr, ".tif"), overwrite = TRUE)
  
  message("Output written for ", yr)
  rm(minmax, r_range)
  gc()
}


plot.out <- paste0(out.data,"plots/")

sample.name <- all.samples[[1]]
outpath <- paste0(out.data, sample.name, "/coarse_verticalSummary/")
dir.create(outpath)

inpath <- paste0(out.data, "coarse_rasters/")

# MAP 1: Mean of vertical standard deviation in Daily Tmax
colsd_all <- rast(list.files(inpath, pattern = "^verticalSD_.*.tif$", full.names = TRUE))
mean_sd <- app(colsd_all, mean, na.rm = TRUE)
  
# Remove values above the 95th percentile
sd_q95 <- terra::global(
  mean_sd,
  fun = stats::quantile,
  probs = 0.95,
  na.rm = TRUE
)[1, 1]
mean_sd <- ifel(mean_sd > sd_q95, NA, mean_sd)
plot(mean_sd)

writeRaster(
  mean_sd,
  paste0(plot.out, "FigS1_VerticalHet.tif"),
  overwrite = TRUE
)

#' Vertical Range in daily tmax
colrange_all <- rast(list.files(inpath, pattern = "^verticalRange_.*.tif$", full.names = TRUE))
max_range <- app(colrange_all, max, na.rm = TRUE)
# Remove values above the 95th percentile
sd_q95 <- terra::global(
  max_range,
  fun = stats::quantile,
  probs = 0.95,
  na.rm = TRUE
)[1, 1]
max_range <- ifel(max_range > sd_q95, NA, max_range)
max_range <- terra::ifel(chm <= 0.5, NA, max_range)
plot(max_range)
writeRaster(
  max_range,
  paste0(plot.out, "max_range_coarse.tif"),
  overwrite = TRUE
)

#' Mean Vertical range on the hottest 5% of days
outpath <- file.path(
  out.data,
  "coarse_rasters"
)

# Find and explicitly sort yearly files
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

#' Calc spatial mean of col Tmax for each day
#' So that we can find the hottest days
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

hot_range_q95 <- terra::global(
  mean_range_hot_days,
  fun = stats::quantile,
  probs = 0.95,
  na.rm = TRUE
)[1, 1]

mean_range_hot_days <- ifel(
  mean_range_hot_days > hot_range_q95,
  NA,
  mean_range_hot_days
)
names(mean_range_hot_days) <- "mean_range_hot_days"
plot(mean_range_hot_days)

writeRaster(
  mean_range_hot_days,
  file.path(
    plot.out,
    paste0(
      "mean_vertical_range_hottest5pct_Coarse.tif"
    )
  ),
  overwrite = TRUE
)

#' Table:
plot.out <- paste0(out.data,"plots/")
table.out <- paste0(out.data,"tables/")

metric_files <- list(
  "Mean daily vertical SD" =
    file.path(plot.out, "FigS1_VerticalHet.tif"),
  "Maximum daily vertical range" =
    file.path(plot.out, "max_range_coarse.tif"),
  "Mean vertical range on hottest 5% of days" =
    file.path(plot.out, "mean_vertical_range_hottest5pct_Coarse.tif")
)

# Calculate statistics for one metric raster
summarise_metric <- function(file, metric_name) {
  if (!file.exists(file)) {
    message(metric_name, " — raster file missing: ", file)
    return(NULL)
  }
  
  x <- terra::values(terra::rast(file), mat = FALSE)
  x <- x[is.finite(x)]
  
  if (length(x) == 0) {
    message(metric_name, " — raster contains no valid cells.")
    return(NULL)
  }
  
  qs <- quantile(
    x,
    probs = c(0.05, 0.25, 0.50, 0.75, 0.95),
    names = FALSE
  )
  
  data.frame(
    metric = metric_name,
    valid_cells = length(x),
    mean = mean(x),
    sd = sd(x),
    minimum = min(x),
    percentile_05 = qs[1],
    percentile_25 = qs[2],
    median = qs[3],
    percentile_75 = qs[4],
    percentile_95 = qs[5],
    maximum = max(x)
  )
}

# Summarise each raster
metric_results <- lapply(names(metric_files), function(metric_name) {
  summarise_metric(
    file = metric_files[[metric_name]],
    metric_name = metric_name
  )
})

metric_results <- Filter(Negate(is.null), metric_results)


metric_statistics <- do.call(rbind, metric_results)
rownames(metric_statistics) <- NULL

# Round summary statistics and keep the cell counts exact
stat_columns <- setdiff(names(metric_statistics), c("metric", "valid_cells"))
metric_statistics[stat_columns] <- round(metric_statistics[stat_columns], 3)

print(metric_statistics)

write.csv(
  metric_statistics,
  file.path(table.out, "table_coarseModels.csv"),
  row.names = FALSE
)
