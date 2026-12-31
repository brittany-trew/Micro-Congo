#' ----------------------------------------------------------------------------
#' Table S6
#' Summary statistics of thermal heterogeneity across all study sites.

scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

plot.out <- file.path(out.data, "plots")
table.out <- file.path(out.data, "tables")

#' [1. Identify raster files] -------------------------------------------------

metric_files <- list(
  "Mean daily vertical SD" = "Fig3A_",
  "Mean daily vertical range" = "mean_range_",
  "Maximum daily vertical range" = "max_range_",
  "Mean daily vertical range on the hottest 5% of days" = "Fig3B_",
  "Mean temporal SD across heights" = "Fig3C_"
)

#' [2. Calculate pooled summary statistics] ------------------------------------

summarise_metric <- function(metric_name) {
  
  prefix <- metric_files[[metric_name]]
  
  files <- file.path(
    plot.out,
    paste0(prefix, all.samples, ".tif")
  )
  
  # Extract valid forest columns across all sites
  x <- unlist(lapply(files, function(f) {
    r <- terra::rast(f)
    terra::values(r, mat = FALSE)
  }), use.names = FALSE)
  
  x <- x[is.finite(x)]
  
  qs <- quantile(
    x,
    probs = c(0.05, 0.25, 0.50, 0.75, 0.95),
    names = FALSE
  )
  
  data.frame(
    metric = metric_name,
    n_columns = length(x),
    mean = mean(x),
    sd = sd(x),
    minimum = min(x),
    p05 = qs[1],
    p25 = qs[2],
    median = qs[3],
    p75 = qs[4],
    p95 = qs[5],
    maximum = max(x)
  )
}

#' [3. Combine and save results] ----------------------------------------------

pooled_statistics <- lapply(
  names(metric_files),
  summarise_metric
) |>
  dplyr::bind_rows() |>
  dplyr::mutate(
    dplyr::across(mean:maximum, ~ round(.x, 3))
  )

print(pooled_statistics)

write.csv(
  pooled_statistics,
  file.path(table.out, "tableS6.csv"),
  row.names = FALSE
)
