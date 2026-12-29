#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew (*brittany.trew@fas.harvard.edu*)
#' Description: Derive warming rates in daily maximum temperatures.
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

outpath <- paste0(out.data, "tmax_warming/")
dir.create(outpath, recursive = TRUE, showWarnings = FALSE)

strata.path <- paste0(out.data, "/strata/")
pca.path <- paste0(out.data, "pca_clusters/")

yr.seq <- 2004:2024

# Read a height file and align its layers to all 21 years
#' Read annual Tmax and align layers to the study period
read_tmax <- function(file, template, years) {
  
  r <- rast(file)
  layer_years <- as.integer(sub("^X", "", names(r)))
  
  r[!is.finite(r)] <- NA
  
  #' Add empty layers for missing years
  empty <- template * NA_real_
  
  aligned <- lapply(years, function(yr) {
    idx <- match(yr, layer_years)
    if (is.na(idx)) empty else r[[idx]]
  })
  
  aligned <- rast(aligned)
  names(aligned) <- as.character(years)
  
  return(aligned)
}

get_heights <- function(files) {
  as.numeric(sub(".*_([0-9.]+)\\.tif$", "\\1", files))
}

#' Sort files by numerical height
sort_heights <- function(files) {
  files[order(get_heights(files))]
}

profile_list <- list()
strata_list <- list()

for (a in seq_along(all.samples)) {
  
  sample.name <- all.samples[[a]]
  message("Processing: ", sample.name)
  
  inpath <- paste0(out.data, sample.name, "/yearlyTemps/")
  pca <- rast(paste0(pca.path, sample.name, "_pca_masked.tif"))
  
  forest.types <- sort(unique(as.numeric(values(pca, na.rm = TRUE))))
  
  #' Read annual Tmax rasters in ascending height order
  all.tmax <- sort_heights(list.files(
    inpath,
    pattern = "^yearlyMean_tmax_[0-9.]+\\.tif$",
    full.names = TRUE
  ))
  
  heights <- get_heights(all.tmax)
  
  #' Align all heights to the same annual time series
  height_stacks <- lapply(
    all.tmax,
    read_tmax,
    template = pca,
    years = yr.seq
  )
  
  #' --------------------------------------------------------------------------
  #' [Whole-column warming]
  
  tmax.r <- rast(height_stacks)
  tmax.r <- mask(tmax.r, pca)
  
  profile_mean <- mean_tmax(tmax.r, yr.seq)
  profile_df <- calc_warming(profile_mean, yr.seq)
  
  profile_df$sample <- sample.name
  profile_df$forest_class <- paste0(
    "f", values(pca, mat = FALSE)[profile_df$cell]
  )
  
  profile_list[[sample.name]] <- profile_df
  
  rm(tmax.r, profile_mean)
  gc()
  
  #' --------------------------------------------------------------------------
  #' [Within-stratum warming]
  
  df_new <- list()
  
  for (ft in forest.types) {
    
    message("Forest type: ", ft)
    
    ft.mask <- ifel(pca == ft, 1, NA)
    
    zones <- readRDS(
      paste0(strata.path, "StrataZones_ft_", ft, ".RDS")
    )
    
    for (z in seq_len(nrow(zones))) {
      
      zone.start <- zones$zone_start[z]
      zone.end <- zones$zone_end[z]
      
      message("Zone: ", zone.start, " to ", zone.end, " m")
      
      #' Identify modelled heights within each stratum
      h_idx <- which(
        heights >= zone.start &
          heights < zone.end
      )
      
      if (length(h_idx) == 0L) next
      
      #' Extract and mask temperatures to forest structural class
      tmax.r <- rast(height_stacks[h_idx])
      tmax.r <- mask(tmax.r, ft.mask)
      
      #' Calculate annual mean Tmax and warming rate
      zone_mean <- mean_tmax(tmax.r, yr.seq)
      zone_df <- calc_warming(zone_mean, yr.seq)
      
      if (nrow(zone_df) == 0L) next
      
      #' Add stratum attributes
      zone_df$sample <- sample.name
      zone_df$forest_class <- paste0("f", ft)
      zone_df$zone_start <- zone.start
      zone_df$zone_end <- zone.end
      zone_df$zone_id <- paste0("f", ft, "_", zone.start, "to", zone.end)
      
      df_new[[length(df_new) + 1L]] <- zone_df
      
      rm(tmax.r, zone_mean)
      gc()
    }
  }
  
  strata_list[[sample.name]] <- dplyr::bind_rows(df_new)
  
  rm(height_stacks)
  gc()
}

warming_profiles <- bind_rows(profile_list)
warming_strata <- bind_rows(strata_list)

saveRDS(warming_profiles, file.path(outpath, "warming_profiles.rds"))
saveRDS(warming_strata, file.path(outpath, "warming_strata.rds"))