#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Author: Brittany Trew
#' Description: Site-stratified spatial block bootstrap of warming slopes.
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

primary_m <- 500
B <- 4999L
stopifnot(primary_m %in% block_sizes_m)
boot_dir <- file.path(output, "bootstrap")
dir.create(boot_dir, showWarnings = FALSE)
tab <- readRDS(file.path(output, "CD_tables.rds"))

# Each column is a draw. Column one includes every occupied block once
# to check the arithmetic against the fitted models. The rest are resamples.
make_weights <- function(blocks) {
  w <- matrix(1L, nrow(blocks), B + 1L)
  for (ids in split(seq_len(nrow(blocks)), blocks$sample, drop = TRUE)) {
    k <- length(ids)
    if (k < 2) stop("Fewer than two occupied blocks in a site")
    w[ids, -1] <- rmultinom(B, size = k, prob = rep(1, k))
  }
  w
}

# Within each group, recalculate centred sums in every bootstrap draw.
# The ratio of summed cross-products to summed squares is the common
# slope with group intercepts. Individual ratios give interaction slopes.
group_sums <- function(i, x, y, block, weights) {
  u <- x[i] - mean(x[i])
  v <- y[i] - mean(y[i])
  totals <- rowsum(cbind(n = rep(1, length(i)), sx = u, sy = v,
                         sxx = u*u, sxy = u*v), block[i])
  ids <- as.integer(rownames(totals))
  a <- crossprod(weights[ids, , drop = FALSE], totals)
  n <- pmax(1, a[, "n"])
  list(xx = pmax(0, a[, "sxx"] - a[, "sx"]^2/n),
       xy = a[, "sxy"] - a[, "sx"]*a[, "sy"]/n,
       N = length(i), Blocks = length(ids))
}

# Use fixed observed quartiles for M1, M2, M6 and M8, matching CD_models.R.
# M5 and M7 report adjusted common slopes only.
report <- function(id, label, stats, reference, quartiles = NULL) {
  b <- ifelse(stats$xx > 0, stats$xy / stats$xx, NA_real_)
  if (!is.finite(b[1]) || abs(b[1] - reference) > 1e-7)
    stop("Check saved fit and group labels for ", id, " / ", label)
  draws <- b[-1]
  valid <- is.finite(draws)
  if (!all(valid)) warning(sum(!valid), " undefined draws for ", id, " / ", label)
  if (sum(valid) < 2) stop("Insufficient valid replicates")
  ci <- quantile(draws[valid], c(.025, .975), names = FALSE)
  gap <- if (is.null(quartiles)) NA_real_ else log10(quartiles$Dist_75 / quartiles$Dist_25)
  row <- data.frame(Model = id, Group = label, N = stats$N, Blocks = stats$Blocks,
                    Valid_draws = sum(valid), Beta = b[1], Beta_low = ci[1],
                    Beta_high = ci[2], Warming_difference = b[1]*gap,
                    CI_low = ci[1]*gap, CI_high = ci[2]*gap)
  list(row = row, draws = draws)
}

run_boot <- function(d, dataset, size) {
  message(dataset, " / ", size, " m")
  group <- interaction(d$sample, floor(d$x/size), floor(d$y/size), drop = TRUE)
  block <- as.integer(group)
  blocks <- data.frame(sample = d$sample[match(seq_len(nlevels(group)), block)])
  weights <- make_weights(blocks)
  # One block index per site and horizontal location across all strata.
  pooled <- if (dataset == "profiles") "M1" else "M2"
  x <- main_models[[pooled]]$model$log_dist
  y <- main_models[[pooled]]$model$warming
  sums <- function(i) group_sums(i, x, y, block, weights)
  res <- list()
  ref <- subset(tab$overall_effects, Model == pooled)
  res[[pooled]] <- report(pooled, as.character(ref$Scale), sums(seq_len(nrow(d))),
                          ref$Beta, ref)

  if (dataset == "strata") {
    for (key in c("forest_class", "zone_id")) {
      by_class <- key == "forest_class"
      common <- if (by_class) "M5" else "M7"
      varying <- if (by_class) "M6" else "M8"
      effects <- if (by_class) tab$class_effects else tab$stratum_effects
      indices <- split(seq_len(nrow(d)), d[[key]], drop = TRUE)
      total <- list(xx = numeric(B+1L), xy = numeric(B+1L),
                    N = nrow(d), Blocks = nrow(blocks))
      for (label in as.character(effects[[key]])) {
        ref <- effects[as.character(effects[[key]]) == label, ]
        i <- indices[[label]]
        stopifnot(nrow(ref) == 1, length(i) == ref$N)
        a <- sums(i)
        total$xx <- total$xx + a$xx
        total$xy <- total$xy + a$xy
        res[[paste(varying, label, sep = "_")]] <- report(varying, label, a, ref$Beta, ref)
      }
      res[[common]] <- report(common, paste("Adjusted for", key), total,
                              coef(main_models[[common]])[["log_dist"]])
    }
  }
  rows <- dplyr::bind_rows(lapply(res, function(r) r$row))
  rows$Block_m <- size
  counts <- dplyr::count(blocks, sample, name = "Blocks")
  counts$Dataset <- dataset
  counts$Block_m <- size
  list(results = rows, counts = counts, draws = lapply(res, function(r) r$draws))
}

set.seed(seed)
runs <- list()
for (size in block_sizes_m) {
  runs[[paste0("profiles_", size)]] <- run_boot(profiles, "profiles", size)
  runs[[paste0("strata_", size)]] <- run_boot(strata, "strata", size)
}

results <- dplyr::bind_rows(lapply(runs, function(r) r$results)) |>
  dplyr::arrange(Model, Block_m)
counts <- dplyr::bind_rows(lapply(runs, function(r) r$counts))
primary <- subset(results, Block_m == primary_m)

#' [Sensitivity to spatial block size]

bootstrap_comparison <- results |>
  dplyr::mutate(
    Beta = round(Beta, 4),
    CI = sprintf("[%.4f, %.4f]", Beta_low, Beta_high)
  ) |>
  dplyr::select(Model, Group, Beta, Block_m, CI) |>
  tidyr::pivot_wider(
    names_from = Block_m,
    values_from = CI,
    names_prefix = "Block_"
  )

print(bootstrap_comparison, n = Inf, width = Inf)

write.csv(
  bootstrap_comparison,
  file.path(boot_dir, "15_CD_slope_sensitivity.csv"),
  row.names = FALSE
)
saveRDS(list(results = results, counts = counts, draws = lapply(runs, function(r) r$draws),
             seed = seed, B = B, primary_m = primary_m), file.path(boot_dir, "CD_bootstrap.rds"))
write.csv(primary, file.path(boot_dir, "12_CD_bootstrap_primary.csv"), row.names = FALSE)
write.csv(results, file.path(boot_dir, "13_CD_bootstrap_all_sizes.csv"), row.names = FALSE)
write.csv(counts, file.path(boot_dir, "14_CD_block_coverage.csv"), row.names = FALSE)
write.csv(bootstrap_comparison, file.path(boot_dir, "15_CD_slope_sensitivity.csv"), row.names = FALSE)
print(primary)
print(bootstrap_comparison, width = Inf)
