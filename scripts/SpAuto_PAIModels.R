#' Manuscript: Vertical microclimate diversity shapes thermal refugia
#' in Congolese rainforests.
#' Author: Brittany Trew
#' Description: Residual spatial autocorrelation of PAI models.

#' [1. Setup] -----------------------------------------------------------------

scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

seed <- 123L
block_sizes_m <- c(150, 300, 500)
cutoff_m <- 1000
width_m <- 20
n_profile <- 3000L  # Maximum cells per site and response
n_stratum <- 1000L  # Maximum cells per site, stratum and response

output <- file.path(table.path, "PAI_models")
diagnostic_dir <- file.path(output, "diagnostics")
dir.create(diagnostic_dir, recursive = TRUE, showWarnings = FALSE)

#' [2. Read fitted models and matching coordinates] ----------------------------
# Save each coordinate table in the original fitting order, before sorting.
# x and y are projected coordinates in metres. No models are refitted here.
main_models <- readRDS(file.path(output, "PAI_main_models.rds"))
profile_v <- readRDS(file.path(output, "profile_v_xy.rds"))
profile_t <- readRDS(file.path(output, "profile_t_xy.rds"))
strata_v <- readRDS(file.path(output, "strata_v_xy.rds"))
strata_t <- readRDS(file.path(output, "strata_t_xy.rds"))

stopifnot(all(paste0("M", 1:10) %in% names(main_models)))

#' [3. Calculate empirical variograms] ----------------------------------------
# Compare cells within the same site and, where relevant, the same stratum.
# Use the same sampled cells for all models of a given response and scale.
# np is the number of pairs, dist their mean distance and gamma the semivariance.
get_variograms <- function(data, models, max_cells) {
  groups <- intersect(c("sample", "zone_id"), names(data))
  stopifnot(all(c("sample", "cell", "x", "y") %in% names(data)),
            !anyNA(data[c(groups, "cell")]),
            !anyDuplicated(data[c(groups, "cell")]),
            all(is.finite(data$x)), all(is.finite(data$y)))
  
  for (id in models) {
    # Row names cannot detect a reordered table if rows have been renumbered.
    fit <- main_models[[id]]
    if (nobs(fit) != nrow(data) || !is.null(fit$na.action) ||
        !identical(rownames(fit$model), rownames(data))) {
      stop("Check the saved rows and fitting order for ", id)
    }
    if ("zone_id" %in% names(fit$model)) {
      stopifnot(identical(as.character(fit$model$zone_id), as.character(data$zone_id)))
    }
    data[[id]] <- unname(residuals(fit))
    stopifnot(all(is.finite(data[[id]])))
  }
  
  sampled <- data |>
    group_by(across(all_of(groups))) |>
    slice_sample(n = max_cells) |>
    group_split()
  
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
  bind_rows(results)
}

#' [4. Whole-column residuals] -------------------------------------------------
set.seed(seed)
profile_variograms <- bind_rows(
  Vertical = get_variograms(profile_v, "M1", n_profile),
  Temporal = get_variograms(profile_t, "M2", n_profile),
  .id = "Response"
)

write.csv(profile_variograms, file.path(output, "10_whole_column_variograms.csv"),
          row.names = FALSE)

p_variogram <- ggplot(profile_variograms, aes(dist, gamma)) +
  geom_vline(xintercept = block_sizes_m, linetype = "dashed", colour = "grey55") +
  geom_line(colour = "#852e47", linewidth = 0.7) +
  geom_point(colour = "#852e47", size = 1.2) +
  facet_grid(Response ~ sample, scales = "free_y") +
  labs(x = "Distance (m)", y = "Residual semivariance",
       caption = paste("Candidate block widths (m)", paste(block_sizes_m, collapse = ", "))) +
  theme_classic(base_size = 12)

print(p_variogram)
ggsave(file.path(diagnostic_dir, "whole_column_variograms.pdf"),
       p_variogram, width = 12, height = 6)

#' [5. Within-stratum residuals] -----------------------------------------------
set.seed(seed)
stratum_variograms <- bind_rows(
  Vertical = get_variograms(strata_v, c("M3", "M4", "M7", "M8"), n_stratum),
  Temporal = get_variograms(strata_t, c("M5", "M6", "M9", "M10"), n_stratum),
  .id = "Response"
) |>
  mutate(
    Predictor = ifelse(Model %in% c("M3", "M5", "M7", "M9"), "Total PAI", "Stratum PAI"),
    Identity = ifelse(Model %in% c("M3", "M4", "M5", "M6"), "Pooled", "Identity adjusted")
  )

write.csv(stratum_variograms, file.path(output, "11_stratum_variograms.csv"),
          row.names = FALSE)


#' [7. Spatial block availability] --------------------------------------------

block_sizes_m <- c(150, 300, 500, 700)

datasets <- list(
  profile_v = profile_v,
  profile_t = profile_t,
  strata_v = strata_v,
  strata_t = strata_t
)

block_counts <- list()

for (dataset in names(datasets)) {
  
  dat <- datasets[[dataset]]
  
  for (size in block_sizes_m) {
    
    counts <- dat |>
      mutate(
        block_x = floor(x / size),
        block_y = floor(y / size)
      ) |>
      group_by(sample) |>
      summarise(
        Blocks = n_distinct(block_x, block_y),
        Cells = n_distinct(cell),
        .groups = "drop"
      )
    
    counts$Dataset <- dataset
    counts$Block_size <- size
    
    block_counts[[paste(dataset, size)]] <- counts
  }
}

block_counts <- bind_rows(block_counts)

write.csv(
  block_counts,
  file.path(output, "12_spatial_block_counts.csv"),
  row.names = FALSE
)

block_counts |>
  select(Dataset, sample, Block_size, Blocks) |>
  tidyr::pivot_wider(
    names_from = Block_size,
    values_from = Blocks
  ) |>
  print(n = Inf)
