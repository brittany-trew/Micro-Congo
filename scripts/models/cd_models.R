#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew
#' Description: Model climatic distinctness and warming rates and save results.
#' Warming is in degrees C per decade. log_dist is log10(distinctness).
#' Diagnostics, residual variograms and spatial bootstrap intervals are separate.

scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' [(1) Read model datasets] --------------------------------------------------
# Set TRUE only for the separate cd_profiles_temp.rds and cd_strata_temp.rds.
cd_profiles <- readRDS(file.path(table_dir, paste0("cd_profiles.rds")))
cd_strata <- readRDS(file.path(table_dir, paste0("cd_strata.rds")))

if (!exists("table.path")) table.path <- table_dir
output <- file.path(table.path, if (temporary) "CD_models_temp" else "CD_models")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

# Keep the original row order and retain zero and negative warming rates.
for (d in list(cd_profiles, cd_strata)) {
  stopifnot(all(c("sample", "cell", "x", "y", "warming", "distinctness",
                  "log_dist") %in% names(d)),
            all(is.finite(d$warming)), all(is.finite(d$distinctness)),
            all(d$distinctness > 0),
            isTRUE(all.equal(d$log_dist, log10(d$distinctness))))
}
rm(d)
cd_strata$forest_class <- factor(cd_strata$forest_class)
cd_strata$zone_id <- factor(cd_strata$zone_id)

#' [(2) Whole-column climatic distinctness and warming] ------------------------
m1 <- lm(warming ~ log_dist, data = cd_profiles, na.action = na.fail)

#' [(3) Within-stratum climatic distinctness and warming] ----------------------
m2 <- lm(warming ~ log_dist, data = cd_strata, na.action = na.fail)
m3 <- lm(warming ~ forest_class, data = cd_strata, na.action = na.fail)
m4 <- lm(warming ~ zone_id, data = cd_strata, na.action = na.fail)

# Common slopes with separate intercepts, then separate slopes and intercepts
m5 <- lm(warming ~ log_dist + forest_class, data = cd_strata, na.action = na.fail)
m6 <- lm(warming ~ log_dist * forest_class, data = cd_strata, na.action = na.fail)
m7 <- lm(warming ~ log_dist + zone_id, data = cd_strata, na.action = na.fail)
m8 <- lm(warming ~ log_dist * zone_id, data = cd_strata, na.action = na.fail)

main_models <- list(M1 = m1, M2 = m2, M3 = m3, M4 = m4,
                    M5 = m5, M6 = m6, M7 = m7, M8 = m8)

# Save before generating tables. na.fail ensures residuals align with these rows.
saveRDS(main_models, file.path(output, "CD_main_models.rds"))
keys <- c("sample", "cell", "x", "y")
saveRDS(cd_profiles[, keys, drop = FALSE], file.path(output, "cd_profiles_xy.rds"))
saveRDS(cd_strata[, c(keys, "forest_class", "zone_id"), drop = FALSE],
        file.path(output, "cd_strata_xy.rds"))

#' [(4) Model comparisons] ----------------------------------------------------
# Beta is the change in warming rate per tenfold increase in distinctness.
# M3 and M4 have no slope. M6 and M8 have group-specific slopes below.
model_table <- data.frame(
  Model = names(main_models),
  Scale = c("Whole column", rep("Within stratum", 7)),
  Predictor = c("Climatic distinctness", "Climatic distinctness",
                "Forest class", "Stratum identity",
                "Distinctness + forest class", "Distinctness x forest class",
                "Distinctness + stratum identity", "Distinctness x stratum identity"),
  N = sapply(main_models, nobs),
  Beta = c(coef(m1)[["log_dist"]], coef(m2)[["log_dist"]], NA, NA,
           coef(m5)[["log_dist"]], NA, coef(m7)[["log_dist"]], NA),
  Adjusted_R2 = sapply(main_models, function(m) summary(m)$adj.r.squared),
  row.names = NULL)

main_print <- model_table |>
  dplyr::mutate(Beta = round(Beta, 4), Adjusted_R2 = round(Adjusted_R2, 4))
print(main_print)

# Compare models fitted to the same cell-stratum observations only.
r2 <- setNames(model_table$Adjusted_R2, model_table$Model)
comparisons <- data.frame(
  From = c("M2", "M2", "M3", "M4", "M5", "M7"),
  To   = c("M5", "M7", "M5", "M7", "M6", "M8"),
  Change = c("Add forest class", "Add stratum identity",
             "Add distinctness to forest class", "Add distinctness to stratum identity",
             "Allow slopes to vary by forest class", "Allow slopes to vary by stratum")
)
comparisons$Gain_pp <- 100 * (r2[comparisons$To] - r2[comparisons$From])

#' [(5) Forest class and stratum slopes] --------------------------------------
class_slopes <- emmeans::emtrends(m6, ~ forest_class, var = "log_dist") |>
  as.data.frame() |>
  dplyr::select(forest_class, Beta = log_dist.trend)

stratum_slopes <- emmeans::emtrends(m8, ~ zone_id, var = "log_dist") |>
  as.data.frame() |>
  dplyr::select(zone_id, Beta = log_dist.trend)

#' [(6) Observed distributions and fitted warming differences] -----------------
# Medians and quartiles describe observations. Warming_difference is fitted
# warming at P75 of distinctness minus fitted warming at P25 in that group.
describe_group <- function(d) {
  q <- quantile(d$distinctness, c(0.25, 0.50, 0.75), names = FALSE)
  w <- quantile(d$warming, c(0.25, 0.50, 0.75), names = FALSE)
  data.frame(
    N = nrow(d), Sites = dplyr::n_distinct(d$sample),
    Dist_min = min(d$distinctness), Dist_25 = q[1], Dist_med = q[2],
    Dist_mean = mean(d$distinctness), Dist_75 = q[3], Dist_max = max(d$distinctness),
    Warm_25 = w[1], Warm_med = w[2], Warm_75 = w[3]
  )
}

add_effect <- function(d) {
  stopifnot(all(is.finite(d$Beta)))
  dplyr::mutate(d, Warming_difference = Beta * log10(Dist_75 / Dist_25))
}

overall_effects <- dplyr::bind_cols(
  model_table[1:2, c("Model", "Scale", "Beta")],
  dplyr::bind_rows(describe_group(cd_profiles), describe_group(cd_strata))
) |> add_effect()
profile_effect <- overall_effects[1, ]
strata_effect <- overall_effects[2, ]

class_effects <- cd_strata |>
  dplyr::group_by(forest_class) |>
  dplyr::group_modify(~ describe_group(.x)) |>
  dplyr::ungroup() |>
  dplyr::left_join(class_slopes, by = "forest_class") |>
  dplyr::mutate(Model = "M6", .before = 1) |>
  add_effect()

stratum_effects <- cd_strata |>
  dplyr::group_by(forest_class, zone_id, zone_start, zone_end) |>
  dplyr::group_modify(~ describe_group(.x)) |>
  dplyr::ungroup() |>
  dplyr::left_join(stratum_slopes, by = "zone_id") |>
  dplyr::mutate(Model = "M8", .before = 1) |>
  dplyr::arrange(forest_class, zone_start) |>
  add_effect()

#' [(7) Save tables] ----------------------------------------------------------
# Raw model terms include reference-level contrasts. Use the effects tables
# for the actual M6 and M8 slopes. Spatial intervals are calculated separately.
coefficients_all <- dplyr::bind_rows(lapply(names(main_models), function(id) {
  b <- coef(main_models[[id]])
  data.frame(Model = id, Term = names(b), Estimate = unname(b))
}))

tables_cd <- list(
  models = model_table,
  comparisons = comparisons,
  overall_effects = overall_effects,
  class_effects = class_effects,
  stratum_effects = stratum_effects,
  coefficients = coefficients_all
)

saveRDS(tables_cd, file.path(output, "CD_tables.rds"))
for (i in seq_along(tables_cd)) {
  filename <- sprintf("%02d_CD_%s.csv", i, names(tables_cd)[i])
  write.csv(tables_cd[[i]], file.path(output, filename), row.names = FALSE)
}

print(comparisons)
print(overall_effects)
print(class_effects, width = Inf)
print(stratum_effects, n = Inf, width = Inf)
message("Saved models, coordinates and tables in ", output)
