#' Manuscript: Vertical microclimate diversity shapes thermal refugia
#' in Congolese rainforests.
#' Author: Brittany Trew
#' Description: Empirical residual variograms for the ten fitted PAI models.

scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

block_sizes_m <- c(150, 300, 500, 700)
primary_m <- 500
B <- 4999L
seed <- 123L
stopifnot(primary_m %in% block_sizes_m)

output <- file.path(table.path, "PAI_models")
boot_dir <- file.path(output, "bootstrap")
dir.create(boot_dir, recursive = TRUE, showWarnings = FALSE)

#' [2. Read the original fits and their coordinates] ---------------------------
# Use the four coordinate tables saved in fitting order from the same run.
# x and y are absolute UTM coordinates in metres.
main_models <- readRDS(file.path(output, "PAI_main_models.rds"))
profile_v <- readRDS(file.path(output, "profile_v_xy.rds"))
profile_t <- readRDS(file.path(output, "profile_t_xy.rds"))
strata_v <- readRDS(file.path(output, "strata_v_xy.rds"))
strata_t <- readRDS(file.path(output, "strata_t_xy.rds"))

datasets <- list(profile_v = profile_v, profile_t = profile_t,
                 strata_v = strata_v, strata_t = strata_t)

models <- list(profile_v = "M1", profile_t = "M2",
               strata_v = c("M3", "M4", "M7", "M8"),
               strata_t = c("M5", "M6", "M9", "M10"))

# Check alignment before resampling. Row names cannot detect a separately
# reordered table if its rows have subsequently been renumbered.
for (dataset in names(datasets)) {
  xy <- datasets[[dataset]]
  keys <- c("sample", "cell")
  if (startsWith(dataset, "strata")) keys <- c(keys, "zone_id")
  stopifnot(all(c(keys, "x", "y") %in% names(xy)), !anyNA(xy[keys]),
            !anyDuplicated(xy[keys]), all(is.finite(xy$x)), all(is.finite(xy$y)))
  for (id in models[[dataset]]) {
    fit <- main_models[[id]]
    stopifnot(inherits(fit, "lm"), !is.null(fit$model), is.null(fit$na.action),
              nobs(fit) == nrow(xy), identical(rownames(fit$model), rownames(xy)))
    if ("zone_id" %in% names(fit$model)) {
      stopifnot(identical(as.character(xy$zone_id), as.character(fit$model$zone_id)))
    }
  }
}

#' [3. Calculate slopes from block totals] -------------------------------------
# For a single intercept, all observations share one group. For M7-M10,
# centre PAI and log(SD) separately within each stratum in every replicate.
# This gives the OLS common slope without rebuilding a large lm object.
block_slope <- function(totals, group, weights) {
  s <- rowsum(totals * weights, group, reorder = FALSE)
  s <- s[s[, "n"] > 0, , drop = FALSE]
  xy <- s[, "sxy"] - s[, "sx"] * s[, "sy"] / s[, "n"]
  xx <- s[, "sxx"] - s[, "sx"]^2 / s[, "n"]
  if (sum(xx) <= 0) stop("No usable PAI variation in a replicate.")
  sum(xy) / sum(xx)
}

#' [4. Resample occupied blocks within each site] ------------------------------
# Every draw contains the original number of blocks per site, with replacement.
# Each selected block contributes every eligible cell and all its strata.
# Reuse the same draws for all models within a dataset and block width.
set.seed(seed)
intervals <- list()
counts <- list()
draws <- list()

for (size in block_sizes_m) {
  for (dataset in names(datasets)) {
    message(dataset, " / ", size, " m")
    d <- datasets[[dataset]]
    d$block <- as.integer(interaction(d$sample, floor(d$x / size),
                                      floor(d$y / size), drop = TRUE))
    blocks <- d |>
      group_by(sample, block) |>
      summarise(Cells = n_distinct(cell), Rows = n(), .groups = "drop")
    
    counts[[paste(dataset, size)]] <- blocks |>
      group_by(sample) |>
      summarise(Dataset = dataset, Block_m = size, Blocks = n(),
                Min_cells = min(Cells), Median_cells = median(Cells),
                Max_cells = max(Cells), Largest_block_pct = 100 * max(Rows) / sum(Rows),
                .groups = "drop")
    
    by_site <- split(blocks$block, blocks$sample, drop = TRUE)
    if (any(lengths(by_site) < 2)) stop("Too few occupied blocks in a site.")
    weights <- matrix(0L, nrow = nrow(blocks), ncol = B)
    for (ids in by_site) {
      n_blocks <- length(ids)
      weights[ids, ] <- rmultinom(B, size = n_blocks, prob = rep(1, n_blocks))
      stopifnot(all(colSums(weights[ids, , drop = FALSE]) == n_blocks))
    }
    
    for (id in models[[dataset]]) {
      fit <- main_models[[id]]
      term <- if ("pai_total" %in% names(fit$model)) "pai_total" else "pai"
      beta <- unname(coef(fit)[term])
      adjusted <- "zone_id" %in% names(fit$model)
      d$group <- if (adjusted) as.integer(factor(d$zone_id)) else 1L
      d$x_pai <- fit$model[[term]]
      d$y_log <- model.response(fit$model)
      
      sums <- d |>
        group_by(block, group) |>
        summarise(n = n(), sx = sum(x_pai), sy = sum(y_log),
                  sxx = sum(x_pai^2), sxy = sum(x_pai * y_log), .groups = "drop")
      totals <- as.matrix(sums[c("n", "sx", "sy", "sxx", "sxy")])
      
      # With every block included once the slope must match the saved fit.
      check <- block_slope(totals, sums$group, rep(1, nrow(sums)))
      if (!is.finite(beta) || abs(check - beta) > 1e-8) {
        stop("Slope check failed for ", id, " at ", size, " m.")
      }
      
      slopes <- numeric(B)
      for (i in seq_len(B)) {
        slopes[i] <- block_slope(totals, sums$group, weights[sums$block, i])
      }
      
      key <- paste(id, size, sep = "_")
      draws[[key]] <- slopes
      ci <- unname(quantile(slopes, c(0.025, 0.975)))
      intervals[[key]] <- data.frame(
        Model = id, Dataset = dataset, Predictor = term, Stratum_identity = adjusted,
        N = nrow(d), Block_m = size, Blocks = nrow(blocks), Replicates = B,
        Beta = beta, Beta_low = ci[1], Beta_high = ci[2],
        Percent_change = 100 * expm1(beta),
        Percent_low = 100 * expm1(ci[1]), Percent_high = 100 * expm1(ci[2])
      )
    }
  }
}

#' [5. Supplementary tables and full-precision results] -------------------------
results <- bind_rows(intervals)
results <- results[order(as.integer(sub("M", "", results$Model)), results$Block_m), ]
block_counts <- bind_rows(counts)
stopifnot(nrow(results) == 10 * length(block_sizes_m))
saveRDS(list(results = results, draws = draws, counts = block_counts,
             seed = seed, primary_m = primary_m), file.path(boot_dir, "PAI_bootstrap.rds"))

all_sizes <- results |>
  mutate(across(c(Beta, Beta_low, Beta_high), ~ round(.x, 4)),
         across(c(Percent_change, Percent_low, Percent_high), ~ round(.x, 2)))
primary <- dplyr::filter(all_sizes, Block_m == primary_m)

write.csv(primary, file.path(boot_dir, "13_PAI_bootstrap_primary.csv"), row.names = FALSE)
write.csv(all_sizes, file.path(boot_dir, "14_PAI_bootstrap_all_sizes.csv"), row.names = FALSE)
write.csv(block_counts, file.path(boot_dir, "15_PAI_block_coverage.csv"), row.names = FALSE)
print(primary)


#' [6. Sensitivity to spatial block size] --------------------------------------
bootstrap_comparison <- all_sizes |>
  mutate(
    CI = sprintf("[%.2f, %.2f]", Percent_low, Percent_high)
  ) |>
  select(Model, Percent_change, Block_m, CI) |>
  tidyr::pivot_wider(
    names_from = Block_m,
    values_from = CI,
    names_prefix = "Block_"
  )

print(bootstrap_comparison, width = Inf)

write.csv(
  bootstrap_comparison,
  file.path(boot_dir, "16_bootstrap_sensitivity.csv"),
  row.names = FALSE
)
