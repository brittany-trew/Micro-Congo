#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew (*brittany.trew@fas.harvard.edu*)
#' Description: Create dataset to model the relationships between vegetation structure and vertical and temporal thermal heterogeneity.
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' Helpers
#' ----------------------------------------------------------------------------
save_table <- function(data, name) {
  write.csv(data, file.path(tables, paste0(name, ".csv")), row.names = FALSE)
}

# Match files by the final part of the filename, e.g. f1_0to5.
stratum_files <- function(site, type) {
  folder <- file.path(out.data, site, "rasters")
  pattern <- paste0("^", type, "SDin[[:space:]]*DailyTmax_2004to2024_.*[.]tif$")
  files <- list.files(folder, pattern, full.names = TRUE, recursive = TRUE)
  zone <- sub(".*2004to2024_", "", basename(files))
  names(files) <- sub("[.]tif$", "", zone)
  if (!length(files) || anyDuplicated(names(files))) stop("Check ", type, " files for ", site)
  files
}

profile_rows <- list()
stratum_rows <- list()

for(i in seq_along(all.samples)){
  
  site <- all.samples[[i]]
  message("Processing site ", i, " of ", length(all.samples), ": ", site)
  
  folder <- file.path(mclidar.out, "OdzalaCongo", site, "2021")
  chm <- rast(file.path(folder, "chm.tif"))
  monthly <- rast(file.path(folder, "pai", "PAI_0.5m_to_canopy.tif"))
  tiles <- list.files(file.path(folder, "pad"), "[.]tif$", full.names = TRUE)
  pad <- processPAD(lapply(tiles, rast), chm)
  
  # Exclude the lowest 0.5 m to match the vertical extent
  # used to calculate whole-column PAI
  pad <- pad[[2:nlyr(pad)]]
  # Mean annual PAI from monthly vegetation layers
  pai_total <- mean(monthly)
  
  # Whole-column PAI integrated directly from LiDAR-derived PAD
  pad_total <- sum(pad) * dzd
  vegetation <- c(pai_total, pad_total, chm)
  names(vegetation) <- c("pai_total", "pad_total", "chm")
  
  #' Whole-column temperature SD
  vertical_file <- file.path(out.data, "plots", paste0("Fig3A_", site, ".tif"))
  temporal_file <- file.path(out.data, "plots", paste0("Fig3C_", site, ".tif"))
  
  profile_rows[[site]] <- read_pair(vegetation, vertical_file, temporal_file)
  
  #' Stratum temperature SD and corresponding PAI
  vertical_files <- stratum_files(site, "Vertical")
  temporal_files <- stratum_files(site, "Temporal")
  
  #stopifnot(setequal(names(vertical_files), names(temporal_files)))
  
  # Lower height boundary of each remaining PAD layer
  height <- seq(
    from = 0.5,
    by = dzd,
    length.out = nlyr(pad)
  )
  
  #' Calculate PAI within each forest stratum
  for (zone in names(vertical_files)) {
    
    # Extract height boundaries from the stratum name
    interval <- sub(".*_", "", zone)
    bounds <- as.numeric(strsplit(interval, "to")[[1]])
    
    zone.start <- bounds[1]
    zone.end <- bounds[2]
    
    # Select PAD layers within the stratum
    layers <- which(height >= zone.start & height < zone.end)
    
    # Integrate PAD to calculate stratum-specific PAI
    pai <- sum(pad[[layers]]) * dzd
    names(pai) <- "pai"
    
    #' Extract vegetation and temperature values for each cell
    rows <- read_pair(
      c(vegetation, pai),
      vertical_files[[zone]],
      temporal_files[[zone]]
    )
    
    # Skip strata with no temperature data
    if (nrow(rows) == 0) next
    
    # Add site and stratum information
    rows$sample <- site
    rows$zone_id <- zone
    rows$zone_start <- zone.start
    rows$zone_end <- zone.end
    
    # Store results
    stratum_rows[[paste(site, zone)]] <- rows
    
  } # End stratum loop
  
} # End site loop

#' Combine whole-column observations across sites
profiles <- dplyr::bind_rows(profile_rows, .id = "sample")
#' Combine stratum observations across sites
strata <- dplyr::bind_rows(stratum_rows)

table(profiles$sample)
table(strata$sample, strata$zone_id)
head(profiles)
head(strata)

#' Remove observations with missing vegetation data
profiles <- profiles |>
  dplyr::filter(
    is.finite(pai_total),
    is.finite(pad_total)
  )

strata <- strata |>
  dplyr::filter(
    is.finite(pai_total),
    is.finite(pad_total),
    is.finite(pai)
  )

#' Whole-column thermal heterogeneity
profile_v <- profiles |> dplyr::filter(vertical > 0)
profile_t <- profiles |> dplyr::filter(temporal > 0)

#' Within-stratum thermal heterogeneity
strata_v <- strata |> dplyr::filter(vertical > 0)
strata_t <- strata |> dplyr::filter(temporal > 0)

#' Define categorical predictors
profiles$sample <- factor(profiles$sample)
strata$sample <- factor(strata$sample)
strata$zone_id <- factor(strata$zone_id)

strata$forest_class <- sub("_.*", "", strata$zone_id)

saveRDS(profiles, file.path(table_dir, "profiles.rds"))
saveRDS(strata, file.path(table_dir, "strata.rds"))

