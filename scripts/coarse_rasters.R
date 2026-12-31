#' =============================================================================
#' Table S7. Comparison of MODIS-driven and LiDAR-driven microclimate models
#' Study site: Imbalanga
#' =============================================================================
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

sample.name <- "Imbalanga"

plot.out <- file.path(out.data, "plots")
table.out <- file.path(out.data, "tables")

coarse.path <- file.path(out.data, "coarse_rasters")
fine.path <- file.path(out.data, sample.name, "verticalSummary")

#' [1. Load LiDAR-derived study area mask] -------------------------------------

template <- rast(
  file.path(plot.out, "Fig3A_Imbalanga.tif")
)

#' [2. Load daily temperature summaries] ---------------------------------------

read_stack <- function(path, prefix) {
  
  files <- sort(list.files(
    path,
    pattern = paste0("^", prefix, "_[0-9]{4}\\.tif$"),
    full.names = TRUE
  ))
  
  years <- as.integer(
    sub(".*_([0-9]{4})\\.tif$", "\\1", basename(files))
  )
  
  stopifnot(identical(years, 2004:2024))
  
  rast(files)
}

coarse_sd <- read_stack(coarse.path, "verticalSD")
coarse_range <- read_stack(coarse.path, "verticalRange")

fine_max <- read_stack(fine.path, "colmax")
fine_range <- read_stack(fine.path, "verticalRange")


#' [3. MODIS-driven vertical thermal heterogeneity] -----------------------------

# Mean daily vertical SD
mean_sd <- app(coarse_sd, mean, na.rm = TRUE)
mean_sd <- mask(mean_sd, template)
plot(mean_sd)
writeRaster(
  mean_sd,
  file.path(plot.out, "FigS1_VerticalHet.tif"),
  overwrite = TRUE
)

# Mean daily vertical range
mean_range <- app(coarse_range, mean, na.rm = TRUE)
mean_range <- mask(mean_range, template)

writeRaster(
  mean_range,
  file.path(plot.out, "mean_range_coarse.tif"),
  overwrite = TRUE
)

# Maximum daily vertical range
max_range <- app(coarse_range, max, na.rm = TRUE)
max_range <- mask(max_range, template)

writeRaster(
  max_range,
  file.path(plot.out, "max_range_coarse.tif"),
  overwrite = TRUE
)

#' [4. Identify the hottest 5% of days] ----------------------------------------
# Use the same LiDAR-defined hot days for both models.
fine_max <- mask(fine_max, template)

daily_forest_tmax <- terra::global(
  fine_max,
  fun = "mean",
  na.rm = TRUE
)[, 1]

hot_cutoff <- quantile(
  daily_forest_tmax,
  probs = 0.95,
  na.rm = TRUE
)

hot_days <- which(daily_forest_tmax >= hot_cutoff)

message(length(hot_days), " hot days selected.")

# MODIS-driven model
coarse_hot <- mean(coarse_range[[hot_days]], na.rm = TRUE)
coarse_hot <- mask(coarse_hot, template)

writeRaster(
  coarse_hot,
  file.path(plot.out, "mean_vertical_range_hottest5pct_Coarse.tif"),
  overwrite = TRUE
)

# LiDAR-driven model
fine_hot <- mean(fine_range[[hot_days]], na.rm = TRUE)
fine_hot <- mask(fine_hot, template)

#' [5. Match LiDAR-driven and MODIS-driven results] ----------------------------

fine_metrics <- list(
  "Mean daily vertical SD" = template,
  
  "Mean daily vertical range" =
    rast(file.path(plot.out, "mean_range_Imbalanga.tif")),
  
  "Maximum daily vertical range" =
    rast(file.path(plot.out, "max_range_Imbalanga.tif")),
  
  "Mean vertical range on hottest 5% of days" = fine_hot
)

coarse_metrics <- list(
  "Mean daily vertical SD" = mean_sd,
  
  "Mean daily vertical range" = mean_range,
  
  "Maximum daily vertical range" = max_range,
  
  "Mean vertical range on hottest 5% of days" = coarse_hot
)

#' [6. Calculate summary statistics] -------------------------------------------

get_stats <- function(x) {
  
  qs <- quantile(
    x,
    probs = c(0.05, 0.25, 0.50, 0.75, 0.95),
    names = FALSE
  )
  
  c(
    Mean = mean(x),
    SD = sd(x),
    P05 = qs[1],
    P25 = qs[2],
    Median = qs[3],
    P75 = qs[4],
    P95 = qs[5]
  )
}

#' Compare models using only columns with valid estimates in both
compare_models <- function(metric) {
  
  fine <- fine_metrics[[metric]]
  coarse <- coarse_metrics[[metric]]
  
  compareGeom(fine, coarse, stopOnError = TRUE)
  
  x <- values(fine, mat = FALSE)
  y <- values(coarse, mat = FALSE)
  
  # Identical spatial coverage for both models
  valid <- is.finite(x) & is.finite(y)
  
  stopifnot(sum(valid) > 1)
  
  fine_stats <- get_stats(x[valid])
  coarse_stats <- get_stats(y[valid])
  
  # Percentage difference relative to LiDAR-driven estimates
  difference <- 100 * (coarse_stats - fine_stats) / fine_stats
  
  dplyr::bind_rows(
    data.frame(
      Variable = metric,
      Model = "LiDAR",
      N = sum(valid),
      t(fine_stats)
    ),
    data.frame(
      Variable = metric,
      Model = "MODIS",
      N = sum(valid),
      t(coarse_stats)
    ),
    data.frame(
      Variable = metric,
      Model = "Percentage difference",
      N = sum(valid),
      t(difference)
    )
  )
}

#' [7. Combine results] --------------------------------------------------------

comparison <- lapply(
  names(fine_metrics),
  compare_models
) |>
  dplyr::bind_rows()

print(comparison)

#' [8. Format supplementary table] ---------------------------------------------

tableS7 <- comparison |>
  dplyr::filter(Model == "Percentage difference") |>
  dplyr::select(-Model) |>
  dplyr::mutate(
    dplyr::across(
      Mean:P95,
      ~ sprintf("%+.1f%%", .x)
    )
  ) |>
  dplyr::rename(
    "No. of columns" = N,
    "5th percentile" = P05,
    "25th percentile" = P25,
    "75th percentile" = P75,
    "95th percentile" = P95
  )

print(tableS7)

write.csv(
  tableS7,
  file.path(table.out, "tableS7.csv"),
  row.names = FALSE
)
