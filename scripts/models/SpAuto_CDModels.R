#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Author: Brittany Trew
#' Description: Empirical residual semivariograms and available spatial blocks.
source("scripts/parameters.R")

if (!exists("table.path")) table.path <- table_dir
output <- file.path(table.path, "CD_models")
main_models <- readRDS(file.path(output, "CD_main_models.rds"))
stopifnot(all(paste0("M", 1:8) %in% names(main_models)))
seed <- 123L
profiles <- as.data.frame(readRDS(file.path(output, "cd_profiles_xy.rds")))
strata <- as.data.frame(readRDS(file.path(output, "cd_strata_xy.rds")))
# Use only matching files from one run. Never sort coordinates before joining.
for (id in names(main_models)) {
  fit <- main_models[[id]]
  xy <- if (id == "M1") profiles else strata
  stopifnot(nobs(fit) == nrow(xy), is.null(fit$na.action),
            identical(rownames(fit$model), rownames(xy)))
  for (v in intersect(c("zone_id", "forest_class"), names(fit$model))) {
    stopifnot(identical(as.character(xy[[v]]), as.character(fit$model[[v]])))
  }
}
for (xy in list(profiles, strata)) {
  keys <- intersect(c("sample", "cell", "zone_id"), names(xy))
  stopifnot(!anyNA(xy[keys]), !anyDuplicated(xy[keys]),
            all(is.finite(xy$x)), all(is.finite(xy$y)))
}
rm(xy, fit)

block_sizes_m <- c(150, 300, 500, 700)
diagnostic_dir <- file.path(output, "diagnostics")
dir.create(diagnostic_dir, showWarnings = FALSE)
cutoff_m <- 1000
width_m <- 20
n_profile <- 3000L
n_stratum <- 1000L

# Sample once per site and stratum. Never pair heights at the same cell.
get_variograms <- function(data, models, max_cells) {
  groups <- intersect(c("sample", "zone_id"), names(data))
  for (id in models) data[[id]] <- unname(residuals(main_models[[id]]))
  sampled <- data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::slice_sample(n = max_cells) |>
    dplyr::group_split()

  results <- list()
  for (d in sampled) {
    site <- as.character(d$sample[1])
    zone <- if ("zone_id" %in% groups) as.character(d$zone_id[1]) else "Whole column"
    message(site, " / ", zone, " / ", nrow(d), " cells")
    
    for (id in models) {
      d$e <- d[[id]]
      vg <- NULL
      if (nrow(d) >= 2) {
        vg <- gstat::variogram(e ~ 1, locations = ~ x + y, data = as.data.frame(d),
                               cutoff = cutoff_m, width = width_m)
      }
      if (is.null(vg) || nrow(vg) == 0) {
        warning("No pairs within cutoff for ", site, " / ", zone, " / ", id)
        vg <- data.frame(np = 0, dist = NA_real_, gamma = NA_real_)
      }
      results[[length(results) + 1]] <- data.frame(
        sample = site, zone_id = zone, Model = id, N_sampled = nrow(d),
        np = vg$np, dist = vg$dist, gamma = vg$gamma
      )
    }
  }
  dplyr::bind_rows(results)
}


set.seed(seed)
profile_variograms <- get_variograms(profiles, "M1", n_profile)
stratum_variograms <- get_variograms(strata, paste0("M", 2:8), n_stratum)
write.csv(profile_variograms, file.path(output, "09_CD_whole_column_variograms.csv"),
          row.names = FALSE)
write.csv(stratum_variograms, file.path(output, "10_CD_stratum_variograms.csv"),
          row.names = FALSE)

# Distances are in metres. np records pair counts for each distance bin.
# Dashed lines show candidate block widths, not fitted correlation ranges.
draw_plot <- function(d, title) {
  ggplot(d, aes(dist, gamma)) +
    geom_vline(xintercept = block_sizes_m, colour = "grey65", linetype = 2) +
    geom_line(colour = "#852e47", linewidth = 0.5, na.rm = TRUE) +
    geom_point(colour = "#852e47", size = 0.7, na.rm = TRUE) +
    facet_grid(Model ~ sample, scales = "free_y") +
    scale_x_continuous(limits = c(0, cutoff_m)) +
    labs(title = title, x = "Distance (m)", y = "Residual semivariance",
         caption = paste("Block widths (m)", paste(block_sizes_m, collapse = ", "))) +
    theme_classic(base_size = 11)
}
p_variogram <- draw_plot(profile_variograms, "Whole column")
ggsave(file.path(diagnostic_dir, "whole_column_variograms.pdf"),
       p_variogram, width = 12, height = 4)
zones <- unique(stratum_variograms$zone_id)
zones <- zones[order(sub("_.*", "", zones), as.numeric(sub("to.*", "", sub(".*_", "", zones))))]

datasets <- list(profiles = profiles, strata = strata)
block_counts <- list()

for (dataset in names(datasets)) {
  
  dat <- datasets[[dataset]]
  
  for (size in block_sizes_m) {
    
    counts <- dat |>
      dplyr::mutate(
        block_x = floor(x / size),
        block_y = floor(y / size)
      ) |>
      dplyr::group_by(sample) |>
      dplyr::summarise(
        Blocks = dplyr::n_distinct(block_x, block_y),
        Cells = dplyr::n_distinct(cell),
        .groups = "drop"
      )
    
    counts$Dataset <- dataset
    counts$Block_size <- size
    
    block_counts[[paste(dataset, size)]] <- counts
  }
}

block_counts <- dplyr::bind_rows(block_counts)

write.csv(
  block_counts,
  file.path(output, "11_CD_spatial_block_counts.csv"),
  row.names = FALSE
)

block_counts |>
  dplyr::select(Dataset, sample, Block_size, Blocks) |>
  tidyr::pivot_wider(
    names_from = Block_size,
    values_from = Blocks
  ) |>
  print(n = Inf)
