#' Manuscript: Vertical microclimate diversity shapes thermal refugia
#' in Congolese rainforests.
#' Author: Brittany Trew
#' Description: Sensitivity of vertical heterogeneity models to height coverage.
#' Run from the project root. Existing temperature outputs are read only.

#' [1. Setup] -----------------------------------------------------------------
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))
require(splines)

min_heights <- 3L
output <- file.path(table.path, "PAI_models", "height_geometry")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

#' [2. Recreate the original vertical model samples] ---------------------------
profiles <- readRDS(file.path(table_dir, "profiles.rds"))
strata <- readRDS(file.path(table_dir, "strata.rds"))

profile_v <- profiles |>
  dplyr::filter(is.finite(pai_total), is.finite(vertical), vertical > 0) |>
  dplyr::select(sample, cell, x, y, chm, vertical, pai_total)

strata_v <- strata |>
  dplyr::filter(is.finite(pai_total), is.finite(pai), is.finite(vertical), vertical > 0) |>
  dplyr::select(sample, cell, x, y, chm, vertical, pai_total, pai, zone_id, zone_start, zone_end)

rm(profiles, strata)
strata_v$zone_id <- factor(strata_v$zone_id)
stopifnot(!anyDuplicated(profile_v[c("sample", "cell")]),
          !anyDuplicated(strata_v[c("sample", "cell", "zone_id")]),
          setequal(as.character(profile_v$sample), as.character(strata_v$sample)),
          all(is.finite(profile_v$chm)), all(is.finite(strata_v$chm)),
          all(is.finite(strata_v$zone_start)), all(is.finite(strata_v$zone_end)),
          all(strata_v$zone_end > strata_v$zone_start))

#' [3. Count geometrically eligible heights] -----------------------------------
# The intended grid is 0.2 m, then every whole metre. Upper limits come
# from the highest listed temperature level at each site. This test assumes
# the nominal grid even if a temporal summary file is missing (MondoBai).
# It does not check which temperatures were finite on individual days.
# The 0.5 m vegetation cutoff does not apply to temperature sampling.
max_height <- c(Imbalanga = 66, Lokoue = 50, MondoBai = 50, MobaCluster = 47)
stopifnot(all(as.character(profile_v$sample) %in% names(max_height)))

# Count grid points strictly below z. A height equal to CHM is excluded.
# Subtracting two such counts includes zone_start and excludes zone_end.
below <- function(z, grid) {
  findInterval(z, grid, left.open = TRUE)
}

# Boundary checks on the nominal grid.
grid <- c(0.2, 1:10)
stopifnot(below(0.2, grid) == 0, below(2, grid) == 2,
          below(2.01, grid) == 3, below(7, grid) - below(5, grid) == 2,
          below(8, grid) - below(4.5, grid) == 3)

profile_v$n_eligible <- integer(nrow(profile_v))
strata_v$n_eligible <- integer(nrow(strata_v))
inventory <- list()

for (site in unique(as.character(profile_v$sample))) {
  grid <- c(0.2, seq_len(max_height[[site]]))
  inventory[[site]] <- data.frame(sample = site, nominal_height_m = grid)
  
  p <- which(profile_v$sample == site)
  profile_v$n_eligible[p] <- below(profile_v$chm[p], grid)
  
  s <- which(strata_v$sample == site)
  bottom <- strata_v$zone_start[s]
  top <- pmin(strata_v$zone_end[s], strata_v$chm[s])
  strata_v$n_eligible[s] <- pmax(0L, below(top, grid) - below(bottom, grid))
}

height_grid <- bind_rows(inventory)
write.csv(height_grid, file.path(output, "17_nominal_grid.csv"), row.names = FALSE)

#' [4. Check coverage] ---------------------------------------------------------
coverage <- bind_rows(
  profile_v |> transmute(sample, zone_id = "Whole column", n_eligible),
  strata_v |> transmute(sample, zone_id = as.character(zone_id), n_eligible)
) |>
  group_by(sample, zone_id) |>
  summarise(
    N = n(), Below_two = sum(n_eligible < 2),
    Exactly_two = sum(n_eligible == 2),
    Retained = sum(n_eligible >= .env$min_heights),
    Retained_pct = round(100 * Retained / N, 2),
    .groups = "drop"
  )

write.csv(coverage, file.path(output, "18_height_coverage.csv"), row.names = FALSE)
print(coverage |> dplyr::filter(zone_id == "Whole column" | Retained == 0 | Below_two > 0),
      n = Inf, width = Inf)

if (any(coverage$Below_two > 0)) {
  stop("Finite vertical SD with fewer than two eligible heights. Check flagged groups against the actual temperature grid and CHM.")
}

profile_3 <- dplyr::filter(profile_v, n_eligible >= .env$min_heights)
strata_3 <- droplevels(dplyr::filter(strata_v, n_eligible >= .env$min_heights))
stopifnot(nrow(profile_3) > 1, nlevels(strata_3$zone_id) >= 2)

# Restrict the comparison baseline to site-stratum combinations that survive.
# This separates the loss of whole groups from cell exclusions within groups.
strata_common <- strata_v |>
  semi_join(distinct(strata_3, sample, zone_id), by = c("sample", "zone_id")) |>
  droplevels()

print(c(Profiles = nrow(profile_3), Strata = nrow(strata_3)))
print(setdiff(levels(strata_v$zone_id), levels(strata_3$zone_id)))

#' [5. Refit the vertical models only] -----------------------------------------
# Fit one model at a time. Report descriptive fit and slopes, without lm p-values.
# Percent changes describe the geometric mean. M4 is a pooled linear summary.
model_result <- function(id, formula, data, analysis) {
  fit <- lm(formula, data = data, na.action = na.fail)
  term <- intersect(c("pai_total", "pai"), names(coef(fit)))
  beta <- if (length(term)) unname(coef(fit)[term]) else NA_real_
  data.frame(Model = id, Analysis = analysis, N = nobs(fit),
             Beta = beta, Percent_change = 100 * expm1(beta),
             Adjusted_R2 = summary(fit)$adj.r.squared)
}

profile_results <- bind_rows(
  model_result("M1", log(vertical) ~ pai_total, profile_v, "Full"),
  model_result("M1", log(vertical) ~ pai_total, profile_3, "3+ eligible heights")
)

samples <- list("Full" = strata_v, "Common groups" = strata_common,
                "3+ eligible heights" = strata_3)
stratum_results <- list()

for (label in names(samples)) {
  message("Fitting vertical models for ", label)
  d <- samples[[label]]
  stratum_results[[label]] <- bind_rows(
    model_result("M3", log(vertical) ~ pai_total, d, label),
    model_result("M4", log(vertical) ~ pai, d, label),
    model_result("Identity", log(vertical) ~ zone_id, d, label),
    model_result("M7", log(vertical) ~ pai_total + zone_id, d, label),
    model_result("M8", log(vertical) ~ pai + zone_id, d, label),
    model_result("M3 spline", log(vertical) ~ ns(pai_total, df = 4), d, label),
    model_result("M4 spline", log(vertical) ~ ns(pai, df = 4), d, label)
  )
}

#' [6. Export the sensitivity comparison] --------------------------------------
results <- bind_rows(profile_results, bind_rows(stratum_results))
saveRDS(results, file.path(output, "height_models_unrounded.rds"))

model_print <- results |>
  mutate(Beta = round(Beta, 4), Percent_change = round(Percent_change, 2),
         Adjusted_R2 = round(Adjusted_R2, 4))

write.csv(model_print, file.path(output, "19_height_models.csv"), row.names = FALSE)
print(model_print)

# Difference in adjusted R2 on identical rows, in percentage points.
comparison <- results |>
  dplyr::filter(Model != "M1") |>
  group_by(Analysis) |>
  summarise(
    N = first(N),
    Total_PAI = Adjusted_R2[Model == "M3"],
    Stratum_PAI = Adjusted_R2[Model == "M4"],
    Linear_gap_pp = 100 * (Stratum_PAI - Total_PAI),
    Spline_gap_pp = 100 * (Adjusted_R2[Model == "M4 spline"] -
                             Adjusted_R2[Model == "M3 spline"]),
    Identity = Adjusted_R2[Model == "Identity"],
    .groups = "drop"
  ) |>
  dplyr::mutate(across(c(Total_PAI, Stratum_PAI, Identity), ~ round(.x, 4)),
                across(c(Linear_gap_pp, Spline_gap_pp), ~ round(.x, 2)))

write.csv(comparison, file.path(output, "20_height_comparison.csv"), row.names = FALSE)


print(model_print)
print(comparison, width = Inf)
