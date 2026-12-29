#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew (*brittany.trew@fas.harvard.edu*)
#' Description: Create dataset to model the relationships between vegetation structure and vertical and temporal thermal heterogeneity.
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' [2. Helpers] ---------------------------------------------------------------
# Both annual stacks cover 2004-2024, with empty layers for missing years.
# Average the annual distances first, then take log10 in section 4.
read_distinctness <- function(file, template, cells) {
  cd <- rast(file)
  compareGeom(template, cd, stopOnError = TRUE)
  if (nlyr(cd) != 21L) stop("Expected 21 annual layers in ", file)
  
  vals <- values(cd, mat = TRUE)[cells, , drop = FALSE]
  vals[!is.finite(vals)] <- NA_real_
  data.frame(distinctness = rowMeans(vals, na.rm = TRUE),
             n_years_dist = rowSums(!is.na(vals)))
}

# Cell numbers refer to the masked PCA grid and restart at each site.
add_location <- function(rows, pca, canopy) {
  cells <- rows$cell
  stopifnot(all(cells >= 1 & cells <= ncell(pca)))
  xy <- xyFromCell(pca, cells)
  rows$x <- xy[, 1]
  rows$y <- xy[, 2]
  rows$chm <- canopy[cells]
  rows
}

warm.path <- file.path(out.data, "tmax_warming")
cd.path <- file.path(out.data, "climate_distinctness")

warming_profiles <- readRDS(file.path(warm.path, "warming_profiles.rds"))
warming_strata <- readRDS(file.path(warm.path, "warming_strata.rds"))
sites <- as.character(unlist(all.samples, use.names = FALSE))

#' [3. Match cells within sites] ------------------------------------------------
profile_rows <- list()
stratum_rows <- list()

for (i in seq_along(sites)) {
  site <- sites[i]
  message("Processing site ", i, " of ", length(sites), " - ", site)
  
  pca <- rast(file.path(out.data, "pca_clusters", paste0(site, "_pca_masked.tif")))
  chm <- rast(file.path(mclidar.out, "OdzalaCongo", site, "2021", "chm.tif"))
  compareGeom(pca, chm, stopOnError = TRUE)
  stopifnot(nlyr(pca) == 1L, nlyr(chm) == 1L, !is.lonlat(pca))
  canopy <- values(chm, mat = FALSE)
  
  #' Whole-column warming and distinctness
  p <- warming_profiles[warming_profiles$sample == site, , drop = FALSE]
  p <- add_location(p, pca, canopy)
  file <- file.path(cd.path, paste0(site, "_Mean_allyears.tif"))
  p <- dplyr::bind_cols(p, read_distinctness(file, pca, p$cell))
  profile_rows[[site]] <- p
  
  #' Within-stratum warming and distinctness
  s <- warming_strata[warming_strata$sample == site, , drop = FALSE]
  s <- add_location(s, pca, canopy)
  
  # Keep whole-column distinctness for optional comparisons at the same cells.
  # A missing whole-column value does not exclude a valid stratum.
  s$distinctness_total <- p$distinctness[match(s$cell, p$cell)]
  
  for (zone in unique(as.character(s$zone_id))) {
    rows <- s[s$zone_id == zone, , drop = FALSE]
    ft <- sub("^f", "", rows$forest_class[1])
    filename <- paste0("ft_", ft, "_Mean_allyears_",
                       rows$zone_start[1], "_", rows$zone_end[1], ".tif")
    file <- file.path(cd.path, site, filename)
    cd <- read_distinctness(file, pca, rows$cell)
    stratum_rows[[paste(site, zone)]] <- dplyr::bind_cols(rows, cd)
  }
}

cd_profiles <- dplyr::bind_rows(profile_rows)
cd_strata <- dplyr::bind_rows(stratum_rows)

# Retain the original thermal boundaries, including the ground layer.
cd_strata$thickness <- cd_strata$zone_end - cd_strata$zone_start
cd_strata$actual_thickness <- pmin(cd_strata$chm, cd_strata$zone_end) - cd_strata$zone_start
cd_strata$midpoint <- cd_strata$zone_start + cd_strata$actual_thickness / 2
cd_strata$valid_geometry <- is.finite(cd_strata$actual_thickness) & cd_strata$actual_thickness > 0
cd_strata$midpoint[!cd_strata$valid_geometry] <- NA_real_

#' [4. Prepare model datasets] ------------------------------------------------
#' Retain valid warming and climatic distinctness estimates
cd_profiles <- cd_profiles |>
  dplyr::filter(
    is.finite(warming),
    is.finite(distinctness),
    distinctness > 0
  )

cd_strata <- cd_strata |>
  dplyr::filter(
    is.finite(warming),
    is.finite(distinctness),
    distinctness > 0
  )

#' Log-transform climatic distinctness
cd_profiles$log_dist <- log10(cd_profiles$distinctness)
cd_strata$log_dist <- log10(cd_strata$distinctness)

#' Define categorical predictors
cd_profiles$sample <- factor(cd_profiles$sample)
cd_profiles$forest_class <- factor(cd_profiles$forest_class)

cd_strata$sample <- factor(cd_strata$sample)
cd_strata$forest_class <- factor(cd_strata$forest_class)
cd_strata$zone_id <- factor(cd_strata$zone_id)

cd_profiles <- cd_profiles |>
  dplyr::filter(
    sample != "MondoBai" | chm <= 29
  )
cd_strata <- cd_strata |>
  dplyr::filter(
    sample != "MondoBai" |
      zone_end <= 29 |
      chm <= 29
  )

#' [5. Check and save datasets] -----------------------------------------------

table(cd_profiles$sample)
table(cd_strata$sample, cd_strata$zone_id)

head(cd_profiles)
head(cd_strata)

saveRDS(cd_profiles, file.path(table_dir, "cd_profiles.rds"))
saveRDS(cd_strata, file.path(table_dir, "cd_strata.rds"))

