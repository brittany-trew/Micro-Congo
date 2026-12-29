#' Daily max temperatures (summary)
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

table.out <- paste0(out.data,"tables/")

# Point these to the folders containing each site's MeanDailyMax files
site_paths <- setNames(
  file.path(out.data, all.samples, "MeanDailyTemps"),
  all.samples
)

# Summary statistics
summarise_tmax <- function(x, site) {
  
  x <- x[is.finite(x)]
  qs <- quantile(
    x,
    probs = c(0.05, 0.25, 0.50, 0.75, 0.95),
    names = FALSE)
  
  data.frame(
    site   = site,
    n      = length(x),
    mean   = mean(x),
    sd     = sd(x),
    min    = min(x),
    p05    = qs[1],
    p25    = qs[2],
    median = qs[3],
    p75    = qs[4],
    p95    = qs[5],
    max    = max(x))
}

#' Extract all valid voxel temperatures
site_values <- lapply(names(site_paths), function(site) {
  
  stack <- build_tmax_stack(site_paths[[site]], site)
  
  x <- as.vector(terra::values(stack$r, mat = TRUE))
  x[is.finite(x)]
})

names(site_values) <- names(site_paths)

# Individual-site statistics
site_summary <- do.call(
  rbind,
  lapply(names(site_values), function(site) {
    summarise_tmax(site_values[[site]], site)
  })
)

# Pooled statistics: all values from all sites
all_summary <- summarise_tmax(
  unlist(site_values, use.names = FALSE),
  site = "All sites"
)

# Final table
tmax_summary <- rbind(all_summary, site_summary)
rownames(tmax_summary) <- NULL
tmax_summary <- tmax_summary %>%
  dplyr::mutate(dplyr::across(
    where(is.numeric) & !dplyr::all_of("n"),
    ~ round(.x, 1)
  ))


# Calculate statistics across heights within each column
column_stats <- function(x) {
  
  x <- x[is.finite(x)]
  if (!length(x)) return(rep(NA_real_, 6))
  
  c(
    length(x),
    median(x),
    min(x),
    max(x),
    max(x) - min(x),
    sd(x)
  )
}

# Build a table of column-level statistics for every site
column_tables <- lapply(names(site_paths), function(site) {
  
  stack <- build_tmax_stack(site_paths[[site]], site)
  
  stats <- terra::app(stack$r, fun = column_stats)
  names(stats) <- c(
    "n_heights",
    "median_tmax",
    "minimum_tmax",
    "maximum_tmax",
    "vertical_range",
    "vertical_sd"
  )
  
  df <- as.data.frame(stats, na.rm = NA) |>
    dplyr::filter(n_heights >= 2)
  
  df$site <- site
  df
})

column_table <- dplyr::bind_rows(column_tables)

# Summarise individual sites and all sites pooled
vertical_summary <- dplyr::bind_rows(
  column_table,
  dplyr::mutate(column_table, site = "All sites")
) |>
  dplyr::group_by(site) |>
  dplyr::summarise(
    n_columns = dplyr::n(),
    dplyr::across(
      c(median_tmax, minimum_tmax, maximum_tmax,
        vertical_range, vertical_sd),
      ~ median(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    dplyr::across(
      where(is.numeric) & !dplyr::all_of("n_columns"),
      ~ round(.x, 1)
    )
  )

print(tmax_summary)
print(vertical_summary)

#' 	Distribution of mean daily maximum temperatures across the entire three-dimensional forest volume
write.csv(
  tmax_summary,
  file.path(table.out, "tableS5_voxels.csv"),
  row.names = FALSE
)

#' 	Typical variation in mean daily maximum temperatures among heights within individual forest columns
write.csv(
  vertical_summary,
  file.path(table.out, "tableS5_columns.csv"),
  row.names = FALSE
)
