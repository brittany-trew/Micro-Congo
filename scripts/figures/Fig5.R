#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew
#' Description: Figure 5 - Climatic distinctness and warming rates.

scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

block_m <- 500
B <- 4999L
seed <- 123L

cd.path <- file.path(out.data, "climate_distinctness")
fig.path <- file.path(out.data, "figures")
dir.create(fig.path, recursive = TRUE, showWarnings = FALSE)

#' [2. Match warming and climatic distinctness] --------------------------------
# Use the corrected annual distinctness files, with one layer per calendar year.
# Warming is already in degrees C per decade. Cell numbers restart at each site.
w <- readRDS(file.path(out.data, "tmax_warming", "warming_strata.rds"))
w$distinctness <- NA_real_
w$block <- NA_character_

for (s in unique(as.character(w$sample))) {
  message("Reading ", s)
  pca <- rast(file.path(out.data, "pca_clusters", paste0(s, "_pca_masked.tif")))
  stopifnot(!is.lonlat(pca))  # Projected UTM coordinates in metres
  rows <- which(w$sample == s)
  xy <- xyFromCell(pca, w$cell[rows])
  w$block[rows] <- paste(s, floor(xy[, 1] / block_m), floor(xy[, 2] / block_m), sep = "_")
  
  for (idx in split(rows, w$zone_id[rows], drop = TRUE)) {
    z <- w[idx[1], ]
    ft <- sub("^f", "", z$forest_class)
    filename <- paste0("ft_", ft, "_Mean_allyears_", z$zone_start, "_", z$zone_end, ".tif")
    cd <- rast(file.path(cd.path, s, filename))
    compareGeom(pca, cd, stopOnError = TRUE)
    stopifnot(nlyr(cd) == 21L)
    # Empty years are NA. Average annual pairwise distances before taking log10.
    cd.mean <- mean(cd, na.rm = TRUE)
    w$distinctness[idx] <- values(cd.mean, mat = FALSE)[w$cell[idx]]
  }
}

# Both panels use exactly the cells eligible for the log10 regression.
slopes <- w |>
  dplyr::filter(is.finite(warming), is.finite(distinctness), distinctness > 0) |>
  mutate(log_dist = log10(distinctness))
message(nrow(slopes), " cells across strata retained, ", nrow(w) - nrow(slopes), " excluded")
stopifnot(n_distinct(slopes$zone_id) == 18L,
          !anyDuplicated(slopes[c("sample", "cell", "zone_id")]))

#' [3. Draw spatial blocks within each site] ------------------------------------
# Each column contains the number of times each block was drawn in one replicate.
# Use the same draws for all strata, keeping a cell's observations together.
blocks <- distinct(slopes, sample, block)
slopes$block_id <- match(slopes$block, blocks$block)
set.seed(seed)
weights <- matrix(0L, nrow(blocks), B)
for (ids in split(seq_len(nrow(blocks)), blocks$sample, drop = TRUE)) {
  k <- length(ids)
  weights[ids, ] <- rmultinom(B, size = k, prob = rep(1, k))
}
print(dplyr::count(blocks, sample, name = "Occupied_blocks"))

#' [4. Summarise each stratum across the four sites] ----------------------------
# A. Median and interquartile range of cell-level warming.
# B. Fitted warming at P75 minus fitted warming at P25 of distinctness.
# Keep the observed stratum-specific percentiles fixed across bootstrap draws.
summarise_zone <- function(d) {
  fit <- lm(warming ~ log_dist, data = d)
  beta <- unname(coef(fit)[2])
  q <- quantile(d$distinctness, c(0.25, 0.75), names = FALSE)
  gap <- log10(q[2] / q[1])
  
  # Block sums give the same OLS slopes as refitting the resampled cells.
  x <- d$log_dist - mean(d$log_dist)
  y <- d$warming - mean(d$warming)
  totals <- rowsum(cbind(n = rep(1, length(x)), sx = x, sy = y,
                         sxx = x*x, sxy = x*y), d$block_id)
  ids <- as.integer(rownames(totals))
  draws <- crossprod(weights[ids, , drop = FALSE], totals)
  slope <- function(m) {
    xx <- m[, "sxx"] - m[, "sx"]^2 / m[, "n"]
    xy <- m[, "sxy"] - m[, "sx"] * m[, "sy"] / m[, "n"]
    ifelse(is.finite(xx) & xx > 0, xy / xx, NA_real_)
  }
  # Verify the block calculation against the original cell-level regression.
  stopifnot(isTRUE(all.equal(unname(slope(t(colSums(totals)))), beta, tolerance = 1e-7)))
  contrast <- slope(draws) * gap
  valid <- is.finite(contrast)
  if (!all(valid)) warning(sum(!valid), " undefined draws for ", d$zone_id[1])
  stopifnot(sum(valid) > 1)
  ci <- quantile(contrast[valid], c(0.025, 0.975), names = FALSE)
  
  tibble(
    N = nrow(d), Sites = n_distinct(d$sample), Blocks = length(ids),
    Warm_25 = unname(quantile(d$warming, 0.25)), Warm_med = median(d$warming),
    Warm_75 = unname(quantile(d$warming, 0.75)),
    Dist_25 = q[1], Dist_75 = q[2], Beta = beta,
    Adjusted_R2 = summary(fit)$adj.r.squared,
    Warming_difference = beta * gap, CI_low = ci[1], CI_high = ci[2],
    Valid_draws = sum(valid)
  )
}

slopes_sum <- slopes |>
  group_by(forest_class, zone_id, zone_start, zone_end) |>
  group_modify(~ summarise_zone(.x), .keep = TRUE) |>
  ungroup() |>
  arrange(forest_class, zone_start)

write.csv(slopes_sum, file.path(fig.path, "Fig5_strata.csv"), row.names = FALSE)
saveRDS(slopes_sum, file.path(fig.path, "Fig5_strata.rds"))
print(slopes_sum, n = Inf, width = Inf)

#' ----------------------------------------------------------------------------
#' [5. Prepare figure data]

cols <- c(
  "f1" = "#ca763b",
  "f2" = "#852e47",
  "f3" = "#333333",
  "f4" = "#a09c33"
)

#' Calculate observed stratum medians
plot_data <- slopes |>
  dplyr::group_by(forest_class, zone_id, zone_start, zone_end) |>
  dplyr::summarise(
    Dist_med = median(distinctness),
    Warm_med = median(warming),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    midpoint = (zone_start + zone_end) / 2,
    zone = paste0(zone_start, "–", zone_end, " m")
  )

#' Sample observations for density contours
set.seed(seed)

plot_cells <- slopes |>
  dplyr::slice_sample(n = 50000)

#' Fit overall relationship using untransformed variables
m_overall <- lm(warming ~ log10(distinctness), data = slopes)
summary(m_overall)

#' Restrict displayed warming range
ylims <- quantile(
  slopes$warming,
  probs = c(0.005, 0.995),
  na.rm = TRUE
)

#' ----------------------------------------------------------------------------
#' [6. Figure 4. Climatic distinctness and warming]

p <- ggplot() +
  #' Underlying distribution of observations
  geom_density_2d_filled(
    data = plot_cells,
    aes(x = distinctness, y = warming),
    bins = 10,
    alpha = 0.8,
    show.legend = FALSE) +
  scale_fill_grey(
    start = 1,
    end = 0.45) +
  #' Overall fitted relationship
  geom_abline(
    intercept = coef(m_overall)[1],
    slope = coef(m_overall)[2],
    colour = "#252525",
    linewidth = 0.5,
    linetype = "longdash") +
  #' Stratum medians
  geom_point(
    data = plot_data,
    aes(
      x = Dist_med,
      y = Warm_med,
      colour = forest_class,
      size = midpoint),
    alpha = 0.95) +
  geom_point(
    data = plot_data,
    aes(x = Dist_med, y = Warm_med),
    colour = "grey10",
    size = 0.4) +
  #' Stratum labels
  ggrepel::geom_text_repel(
    data = plot_data,
    aes(
      x = Dist_med,
      y = Warm_med,
      label = zone),
    colour = "grey15",
    size = 3,
    box.padding = 0.7,
    point.padding = 0.5,
    segment.colour = "grey40",
    segment.size = 0.3,
    min.segment.length = 0,
    max.overlaps = Inf,
    max.iter = 100000,
    max.time = 10,
    force = 8,
    force_pull = 0.5,
    seed = 123) +
  scale_x_log10(
    breaks = c(0.001, 0.01, 0.1, 1, 10),
    labels = c("0.001", "0.01", "0.1", "1", "10"),
    expand = expansion(mult = 0.05)) +
  scale_y_continuous(
    breaks = scales::breaks_width(0.1),
    expand = expansion(mult = 0.05)) +
  coord_cartesian(
    ylim = c(0, 0.8),
    clip = "off") +
  scale_size_continuous(
    name = "Stratum midpoint (m)",
    range = c(5, 1.5),
    breaks = c(5, 15, 25, 35)) +
  scale_colour_manual(
    values = cols,
    labels = c("1", "2", "3", "4")) +
  guides(
    colour = guide_legend(
      order = 1,
      override.aes = list(size = 4)),
    size = guide_legend(
      order = 2,
      override.aes = list(colour = "grey30"))) +
  labs(
    x = "Vertical climatic distinctness (log scale)",
    y = expression(
      paste("Warming rate (", degree, "C decade"^-1, ")")),
    colour = "Forest class") +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 13),
    legend.position = "bottom",
    legend.box = "horizontal")
p

ggsave(
  file.path(fig.path, "Fig5.png"),
  plot = p,
  width = 9,
  height = 9,
  units = "in",
  dpi = 600
)
