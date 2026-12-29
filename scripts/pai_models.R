#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew (*brittany.trew@fas.harvard.edu*)
#' Description: Relationships between vegetation structure and vertical and temporal thermal heterogeneity.
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' Settings.
save_diagnostics <- TRUE
run_bootstrap <- TRUE
block_sizes_m <- c(150, 300, 500)
B <- 4999L
seed <- 123L

output <- file.path(table.path, "PAI_models")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

#' [1. Read model datasets]
profiles <- readRDS(file.path(table_dir, "profiles.rds"))
strata <- readRDS(file.path(table_dir, "strata.rds"))

#' [2. Prepare model datasets]
# The thermal intervals retain their original boundaries, including the ground layer.
strata$thickness <- strata$zone_end - strata$zone_start
strata$actual_thickness <- pmin(strata$chm, strata$zone_end) - strata$zone_start
strata$midpoint <- strata$zone_start + strata$actual_thickness / 2

# Number of observations per site
table(profiles$sample)
table(strata$sample)

#' Whole-column vertical thermal heterogeneity
profile_v <- profiles |>
  dplyr::filter(
    is.finite(pai_total),
    is.finite(vertical),
    vertical > 0
  )

#' Whole-column temporal thermal heterogeneity
profile_t <- profiles |>
  dplyr::filter(
    is.finite(pai_total),
    is.finite(temporal),
    temporal > 0
  )

#' Within-stratum vertical thermal heterogeneity
strata_v <- strata |>
  dplyr::filter(
    is.finite(pai_total),
    is.finite(pai),
    is.finite(vertical),
    vertical > 0
  )

#' Within-stratum temporal thermal heterogeneity
strata_t <- strata |>
  dplyr::filter(
    is.finite(pai_total),
    is.finite(pai),
    is.finite(temporal),
    temporal > 0
  )

sample_sizes <- data.frame(
  Scale = c(
    "Whole column",
    "Whole column",
    "Within stratum",
    "Within stratum"
  ),
  
  Response = c(
    "Vertical",
    "Temporal",
    "Vertical",
    "Temporal"
  ),
  
  Input_rows = c(
    nrow(profiles),
    nrow(profiles),
    nrow(strata),
    nrow(strata)
  ),
  
  Retained_rows = c(
    nrow(profile_v),
    nrow(profile_t),
    nrow(strata_v),
    nrow(strata_t)
  ),
  
  Horizontal_cells = c(
    n_distinct(profile_v$sample, profile_v$cell),
    n_distinct(profile_t$sample, profile_t$cell),
    n_distinct(strata_v$sample, strata_v$cell),
    n_distinct(strata_t$sample, strata_t$cell)
  )
)

sample_sizes$Percent_retained <- round(
  100 * sample_sizes$Retained_rows / sample_sizes$Input_rows, 2
)

print(sample_sizes)

write.csv(
  sample_sizes,
  file.path(output, "01_sample_sizes.csv"),
  row.names = FALSE
)


#' ----------------------------------------------------------------------------
#' ----------------------------------------------------------------------------
#' [4. Main regression models]
#' *4.1 Whole-column thermal heterogeneity*
# M1. Vertical heterogeneity and total PAI
m1 <- lm(log(vertical) ~ pai_total, data = profile_v)
# M2. Temporal heterogeneity and total PAI
m2 <- lm(log(temporal) ~ pai_total, data = profile_t)

#' *4.2 Within-stratum thermal heterogeneity*
# M3. Vertical heterogeneity and total PAI
m3 <- lm(log(vertical) ~ pai_total, data = strata_v)
# M4. Vertical heterogeneity and stratum PAI
m4 <- lm(log(vertical) ~ pai, data = strata_v)
# M5. Temporal heterogeneity and total PAI
m5 <- lm(log(temporal) ~ pai_total, data = strata_t)
# M6. Temporal heterogeneity and stratum PAI
m6 <- lm(log(temporal) ~ pai, data = strata_t)

#' *4.3 Accounting for vegetation-derived stratum identity*
#' Separate intercepts for each stratum and a common PAI slope.
# M7. Vertical heterogeneity and total PAI
m7 <- lm(log(vertical) ~ pai_total + zone_id, data = strata_v)
# M8. Vertical heterogeneity and stratum PAI
m8 <- lm(log(vertical) ~ pai + zone_id, data = strata_v)
# M9. Temporal heterogeneity and total PAI
m9 <- lm(log(temporal) ~ pai_total + zone_id, data = strata_t)
# M10. Temporal heterogeneity and stratum PAI
m10 <- lm(log(temporal) ~ pai + zone_id, data = strata_t)

#' *4.4 Supplementary table of main model results*
main_models <- list(
  M1 = m1, M2 = m2,
  M3 = m3, M4 = m4,
  M5 = m5, M6 = m6,
  M7 = m7, M8 = m8,
  M9 = m9, M10 = m10
)

# Extract PAI coefficients
beta <- c(
  coef(m1)["pai_total"],
  coef(m2)["pai_total"],
  coef(m3)["pai_total"],
  coef(m4)["pai"],
  coef(m5)["pai_total"],
  coef(m6)["pai"],
  coef(m7)["pai_total"],
  coef(m8)["pai"],
  coef(m9)["pai_total"],
  coef(m10)["pai"]
)

model_table <- data.frame(
  Model = names(main_models),
  Response = c(
    "Vertical", "Temporal",
    "Vertical", "Vertical",
    "Temporal", "Temporal",
    "Vertical", "Vertical",
    "Temporal", "Temporal"),
  Scale = c(
    rep("Whole column", 2),
    rep("Within stratum", 8)),
  Predictor = c(
    "Total PAI", "Total PAI",
    rep(c("Total PAI", "Stratum PAI"), 4)),
  Stratum_identity = c(rep("No", 6), rep("Yes", 4)),
  N = sapply(main_models, nobs),
  Beta = unname(beta),
  Percent_change = 100 * expm1(unname(beta)),
  Adjusted_R2 = sapply(
    main_models, function(m) summary(m)$adj.r.squared),
  row.names = NULL)

# Round for supplementary information
main_print <- model_table |>
  mutate(
    Beta = round(Beta, 4),
    Percent_change = round(Percent_change, 2),
    Adjusted_R2 = round(Adjusted_R2, 4)
  )

print(main_print)
write.csv(
  main_print,
  file.path(output, "02_PAI_main_models.csv"),
  row.names = FALSE
)

#' *4.5 Stratum identity and interactions*

# Stratum identity alone
m_identity <- lm(log(vertical) ~ zone_id, data = strata_v)
m_identity_t <- lm(log(temporal) ~ zone_id, data = strata_t)

# Vertical heterogeneity
m7_interaction <- lm(log(vertical) ~ pai_total * zone_id, data = strata_v)
m8_interaction <- lm(log(vertical) ~ pai * zone_id, data = strata_v)

# Temporal heterogeneity
m9_interaction <- lm(log(temporal) ~ pai_total * zone_id, data = strata_t)
m10_interaction <- lm(log(temporal) ~ pai * zone_id, data = strata_t)

#' Compare explanatory power
stratum_models <- data.frame(
  Model = c(
    "Total PAI",
    "Stratum PAI",
    "Stratum identity",
    "Total PAI + identity",
    "Stratum PAI + identity",
    "Total PAI x identity",
    "Stratum PAI x identity"),
  Vertical = c(
    summary(m3)$adj.r.squared,
    summary(m4)$adj.r.squared,
    summary(m_identity)$adj.r.squared,
    summary(m7)$adj.r.squared,
    summary(m8)$adj.r.squared,
    summary(m7_interaction)$adj.r.squared,
    summary(m8_interaction)$adj.r.squared),
  Temporal = c(
    summary(m5)$adj.r.squared,
    summary(m6)$adj.r.squared,
    summary(m_identity_t)$adj.r.squared,
    summary(m9)$adj.r.squared,
    summary(m10)$adj.r.squared,
    summary(m9_interaction)$adj.r.squared,
    summary(m10_interaction)$adj.r.squared))

stratum_print <- stratum_models |>
  mutate(across(where(is.numeric), ~ round(.x, 4)))

print(stratum_print)

write.csv(
  stratum_print,
  file.path(output, "03_PAI_stratum_models.csv"),
  row.names = FALSE
)
print(stratum_print)

write.csv(
  stratum_print,
  file.path(output, "03_PAI_stratum_models.csv"),
  row.names = FALSE)


#' [5. Sensitivity to stratum geometry and forest structure]
#' *5.1 Linear effects of vertical position and thickness*
# Vertical thermal heterogeneity
m_class <- lm(log(vertical) ~ forest_class, data = strata_v)

m_height <- lm(log(vertical) ~ midpoint, data = strata_v)

m_thickness <- lm(log(vertical) ~ thickness, data = strata_v)

m_actual <- lm(log(vertical) ~ actual_thickness, data = strata_v)

m_geometry <- lm(
  log(vertical) ~ midpoint + actual_thickness,
  data = strata_v)

m_structure <- lm(
  log(vertical) ~ midpoint + actual_thickness + forest_class,
  data = strata_v)

# Temporal thermal heterogeneity
m_class_t <- lm(log(temporal) ~ forest_class, data = strata_t)

m_height_t <- lm(log(temporal) ~ midpoint, data = strata_t)

m_thickness_t <- lm(log(temporal) ~ thickness, data = strata_t)

m_actual_t <- lm(log(temporal) ~ actual_thickness, data = strata_t)

m_geometry_t <- lm(
  log(temporal) ~ midpoint + actual_thickness,
  data = strata_t)

m_structure_t <- lm(
  log(temporal) ~ midpoint + actual_thickness + forest_class,
  data = strata_t)

#' *5.2 Nonlinear effects of vertical position and thickness*
# Vertical thermal heterogeneity
m_height_spline <- lm(
  log(vertical) ~ splines::ns(midpoint, df = 4),
  data = strata_v)

m_thickness_spline <- lm(
  log(vertical) ~ splines::ns(actual_thickness, df = 4),
  data = strata_v)

m_geometry_spline <- lm(
  log(vertical) ~ splines::ns(midpoint, df = 4) +
    splines::ns(actual_thickness, df = 4),
  data = strata_v)

m_structure_spline <- update(
  m_geometry_spline, . ~ . + forest_class)


# Temporal thermal heterogeneity
m_height_spline_t <- lm(
  log(temporal) ~ splines::ns(midpoint, df = 4),
  data = strata_t)

m_thickness_spline_t <- lm(
  log(temporal) ~ splines::ns(actual_thickness, df = 4),
  data = strata_t)

m_geometry_spline_t <- lm(
  log(temporal) ~ splines::ns(midpoint, df = 4) +
    splines::ns(actual_thickness, df = 4),
  data = strata_t)

m_structure_spline_t <- update(
  m_geometry_spline_t, . ~ . + forest_class)

#' *5.3 Compare stratum geometry models*
geometry_models <- data.frame(
  Model = c(
    "Forest class",
    "Midpoint",
    "Nominal thickness",
    "Realised thickness",
    "Linear geometry",
    "Linear geometry + forest class",
    "Nonlinear midpoint",
    "Nonlinear thickness",
    "Nonlinear geometry",
    "Nonlinear geometry + forest class",
    "Stratum identity"),
  Vertical = c(
    summary(m_class)$adj.r.squared,
    summary(m_height)$adj.r.squared,
    summary(m_thickness)$adj.r.squared,
    summary(m_actual)$adj.r.squared,
    summary(m_geometry)$adj.r.squared,
    summary(m_structure)$adj.r.squared,
    summary(m_height_spline)$adj.r.squared,
    summary(m_thickness_spline)$adj.r.squared,
    summary(m_geometry_spline)$adj.r.squared,
    summary(m_structure_spline)$adj.r.squared,
    summary(m_identity)$adj.r.squared),
  Temporal = c(
    summary(m_class_t)$adj.r.squared,
    summary(m_height_t)$adj.r.squared,
    summary(m_thickness_t)$adj.r.squared,
    summary(m_actual_t)$adj.r.squared,
    summary(m_geometry_t)$adj.r.squared,
    summary(m_structure_t)$adj.r.squared,
    summary(m_height_spline_t)$adj.r.squared,
    summary(m_thickness_spline_t)$adj.r.squared,
    summary(m_geometry_spline_t)$adj.r.squared,
    summary(m_structure_spline_t)$adj.r.squared,
    summary(m_identity_t)$adj.r.squared))

geometry_print <- geometry_models |>
  mutate(across(where(is.numeric), ~ round(.x, 4)))

print(geometry_print)

write.csv(
  geometry_print,
  file.path(output, "04_stratum_geometry.csv"),
  row.names = FALSE
)


#' *5.4 Additional explanatory power of vegetation density*
#' Vertical thermal heterogeneity
# Nonlinear geometry and PAI
m_geometry_total <- update(m_geometry_spline, . ~ . + pai_total)
m_geometry_pai <- update(m_geometry_spline, . ~ . + pai)

# Nonlinear geometry, forest class and PAI
m_structure_total <- update(m_structure_spline, . ~ . + pai_total)
m_structure_pai <- update(m_structure_spline, . ~ . + pai)

#' Temporal thermal heterogeneity
# Nonlinear geometry and PAI
m_geometry_total_t <- update(m_geometry_spline_t, . ~ . + pai_total)
m_geometry_pai_t <- update(m_geometry_spline_t, . ~ . + pai)

# Nonlinear geometry, forest class and PAI
m_structure_total_t <- update(m_structure_spline_t, . ~ . + pai_total)
m_structure_pai_t <- update(m_structure_spline_t, . ~ . + pai)

#' *5.5 Compare vegetation density models*
structure_models <- data.frame(
  Model = c(
    "Geometry",
    "Geometry + total PAI",
    "Geometry + stratum PAI",
    "Geometry + forest class",
    "Geometry + forest class + total PAI",
    "Geometry + forest class + stratum PAI"),
  Vertical = c(
    summary(m_geometry_spline)$adj.r.squared,
    summary(m_geometry_total)$adj.r.squared,
    summary(m_geometry_pai)$adj.r.squared,
    summary(m_structure_spline)$adj.r.squared,
    summary(m_structure_total)$adj.r.squared,
    summary(m_structure_pai)$adj.r.squared),
  Temporal = c(
    summary(m_geometry_spline_t)$adj.r.squared,
    summary(m_geometry_total_t)$adj.r.squared,
    summary(m_geometry_pai_t)$adj.r.squared,
    summary(m_structure_spline_t)$adj.r.squared,
    summary(m_structure_total_t)$adj.r.squared,
    summary(m_structure_pai_t)$adj.r.squared))

structure_print <- structure_models |>
  mutate(across(where(is.numeric), ~ round(.x, 4)))

print(structure_print)

write.csv(
  structure_print,
  file.path(output, "05_geometry_PAI.csv"),
  row.names = FALSE
)

#' *5.6 PAI effects controlling for geometry and forest class*
structure_effects <- data.frame(
  Response = c("Vertical", "Vertical", "Temporal", "Temporal"),
  Predictor = c(
    "Total PAI", "Stratum PAI",
    "Total PAI", "Stratum PAI"),
  Beta = c(
    coef(m_structure_total)["pai_total"],
    coef(m_structure_pai)["pai"],
    coef(m_structure_total_t)["pai_total"],
    coef(m_structure_pai_t)["pai"]),
  row.names = NULL)

structure_effects$Percent_change <- 100 * expm1(structure_effects$Beta)

effects_print <- structure_effects |>
  mutate(
    Beta = round(Beta, 4),
    Percent_change = round(Percent_change, 2))
print(effects_print)

write.csv(
  effects_print,
  file.path(output, "06_geometry_PAI_effects.csv"),
  row.names = FALSE
)


#' *6.3 Sensitivity to nonlinear PAI relationships*

#' Whole-column thermal heterogeneity
m1_spline <- lm(
  log(vertical) ~ splines::ns(pai_total, df = 4),
  data = profile_v
)

m2_spline <- lm(
  log(temporal) ~ splines::ns(pai_total, df = 4),
  data = profile_t
)


#' Within-stratum vertical thermal heterogeneity

m3_spline <- lm(
  log(vertical) ~ splines::ns(pai_total, df = 4),
  data = strata_v
)

m4_spline <- lm(
  log(vertical) ~ splines::ns(pai, df = 4),
  data = strata_v
)


#' Within-stratum temporal thermal heterogeneity

m5_spline <- lm(
  log(temporal) ~ splines::ns(pai_total, df = 4),
  data = strata_t
)

m6_spline <- lm(
  log(temporal) ~ splines::ns(pai, df = 4),
  data = strata_t
)

#' Compare linear and nonlinear relationships

spline_models <- list(
  m1_spline, m2_spline,
  m3_spline, m4_spline,
  m5_spline, m6_spline
)

spline_table <- data.frame(
  Model = model_table$Model[1:6],
  Response = model_table$Response[1:6],
  Scale = model_table$Scale[1:6],
  Predictor = model_table$Predictor[1:6],
  
  Linear = model_table$Adjusted_R2[1:6],
  
  Nonlinear = sapply(
    spline_models, function(m) summary(m)$adj.r.squared
  )
)

spline_table$Difference_pp <- 100 * (
  spline_table$Nonlinear - spline_table$Linear
)

spline_print <- spline_table |>
  mutate(across(where(is.numeric), ~ round(.x, 4)))

print(spline_print)

write.csv(
  spline_print,
  file.path(output, "09_nonlinear_PAI.csv"),
  row.names = FALSE
)


#' [Save fitted models]

# Main regression models
saveRDS(main_models, file.path(output, "PAI_main_models.rds"),
        compress = FALSE)

# Stratum identity and interaction models
identity_models <- list(
  m_identity = m_identity,
  m_identity_t = m_identity_t,
  m7_interaction = m7_interaction,
  m8_interaction = m8_interaction,
  m9_interaction = m9_interaction,
  m10_interaction = m10_interaction
)

saveRDS(identity_models, file.path(output, "PAI_identity_models.rds"),
        compress = FALSE)

# Nonlinear PAI sensitivity models
saveRDS(spline_models, file.path(output, "PAI_spline_models.rds"),
        compress = FALSE)

# Geometry sensitivity models
geometry_sensitivity <- list(
  m_geometry_spline = m_geometry_spline,
  m_geometry_spline_t = m_geometry_spline_t,
  m_structure_spline = m_structure_spline,
  m_structure_spline_t = m_structure_spline_t,
  m_structure_total = m_structure_total,
  m_structure_total_t = m_structure_total_t,
  m_structure_pai = m_structure_pai,
  m_structure_pai_t = m_structure_pai_t
)

saveRDS(geometry_sensitivity,
        file.path(output, "PAI_geometry_models.rds"),
        compress = FALSE)

#' Save spatial coordinates corresponding to fitted models
profile_v_xy <- profile_v |> select(sample, cell, x, y)
profile_t_xy <- profile_t |> select(sample, cell, x, y)

strata_v_xy <- strata_v |> select(sample, cell, x, y, zone_id)
strata_t_xy <- strata_t |> select(sample, cell, x, y, zone_id)

saveRDS(profile_v_xy, file.path(output, "profile_v_xy.rds"))
saveRDS(profile_t_xy, file.path(output, "profile_t_xy.rds"))
saveRDS(strata_v_xy, file.path(output, "strata_v_xy.rds"))
saveRDS(strata_t_xy, file.path(output, "strata_t_xy.rds"))