#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew (*brittany.trew@fas.harvard.edu*)
#' Description: Derive climate distinctness metrics
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

load_scaled <- function(files, scale_pars) {
  r <- rast(files)
  names(r) <- sub("^X", "", names(r))
  r[!is.finite(r)] <- NA
  r <- (r - scale_pars$mean) / scale_pars$sd
  return(r)
}

get_heights <- function(files) {
  as.numeric(sub(".*_([0-9.]+)\\.tif$", "\\1", files))
}

#' *Directory set-up*
inpath_all <- volumes3
all.scales <- readRDS(paste0(out.data,"climate_distinctness/scaling.RDS"))
strata.path <- paste0(out.data,"/strata/")

#' [Main code]
yr.seq <- seq(2004, 2024, 1)

for(a in 1:length(all.samples)){
  sample.name <- all.samples[[a]]
  inpath <- paste0(out.data, sample.name, "/yearlyTemps/")
  
  #' Load climate variables in ascending height order
  tmin.files <- sort_heights(list.files(
    inpath, pattern = "_tmin_", full.names = TRUE))
  
  tmean.files <- sort_heights(list.files(
    inpath, pattern = "SD_tmean_", full.names = TRUE))
  
  q90.files <- sort_heights(list.files(
    inpath, pattern = "q90_tmax_", full.names = TRUE))
  
  DR.files <- sort_heights(list.files(
    inpath, pattern = "DiurnalRange_", full.names = TRUE))
  
  heights <- get_heights(tmin.files)
  
  tmin.mean <- load_scaled(tmin.files, all.scales$tmin)
  tmean.sd  <- load_scaled(tmean.files, all.scales$tmeanSD)
  q90.tmax  <- load_scaled(q90.files, all.scales$q90tmax)
  DR.mean   <- load_scaled(DR.files, all.scales$meanDR)
  
  distinct_mean <- rast()
  distinct_sd <- rast()
  for(i in 1:length(yr.seq)){
    yr <- yr.seq[i]
    #' if any years are missing:
    if (any(c(
      !as.character(yr) %in% names(tmin.mean),
      !as.character(yr) %in% names(tmean.sd),
      !as.character(yr) %in% names(q90.tmax),
      !as.character(yr) %in% names(DR.mean)
    ))) {
      message("Adding empty year: ", sample.name, " ", yr)
      
      empty_year <- tmin.mean[[1]] * NA_real_
      distinct_mean <- c(distinct_mean, empty_year)
      distinct_sd   <- c(distinct_sd, empty_year)
      
      next
    }
    
    idx <- which(names(tmin.mean) == yr)
    tmin.r <- tmin.mean[[idx]]  
    
    idx <- which(names(tmean.sd) == yr)
    tmeanSD.r <- tmean.sd[[idx]]  
    
    idx <- which(names(q90.tmax) == yr)
    q90max.r <- q90.tmax[[idx]]  
    
    idx <- which(names(DR.mean) == yr)
    DR.r <- DR.mean[[idx]]  
    
    n.h <- nlyr(tmin.r)  # number of heights
    
    clim_stack <- c(
      tmin.r,
      q90max.r,
      DR.r,
      tmeanSD.r
    )
    
    clim_distinct <- app(clim_stack, clim_dist)
    
    names(clim_distinct) <- c("mean_climate_distinctness", "sd_climate_distinctness")
    
    distinct_mean <- c(distinct_mean,clim_distinct[[1]])
    distinct_sd <- c(distinct_sd,clim_distinct[[2]])
  }
  
  plot(distinct_mean)
  
  #' Mask
  template <- rast(paste0(plot.path,"Fig3A_",sample.name,".tif"))
  distinct_mean <- mask(distinct_mean,template)
  distinct_sd <- mask(distinct_sd,template)
  
  writeRaster(distinct_mean, 
              paste0(out.data,"climate_distinctness/",sample.name,"_Mean_allyears.tif"), 
              overwrite = T)
  
  writeRaster(distinct_sd, 
              paste0(out.data,"climate_distinctness/",sample.name,"_SD_allyears.tif"), 
              overwrite = T)
  
  dmean <- mean(distinct_mean, na.rm = T)
  plot(dmean)
  writeRaster(dmean, 
              paste0(out.data,"climate_distinctness/",sample.name,"_Mean.tif"), 
              overwrite = T)
  
  
  #' By forest layers:
  pca.path <- paste0(out.data,"pca_clusters/")
  pca <- rast(paste0(pca.path, sample.name, "_pca_masked.tif"))

  forest.types <- sort(unique(as.numeric(values(pca, na.rm = TRUE))))
  
  outpath <- paste0(out.data,"climate_distinctness/",sample.name,"/")
  dir.create(outpath,showWarnings = F)
  
  #' Loop through forest structural classes
  for(ft in forest.types){
    
    message("Forest type: ", ft)
    ft.mask <- ifel(pca == ft, 1, NA)
    tmin.ft    <- mask(tmin.mean, ft.mask)
    tmeanSD.ft <- mask(tmean.sd, ft.mask)
    q90max.ft  <- mask(q90.tmax, ft.mask)
    DR.ft      <- mask(DR.mean, ft.mask)
    
    zones <- readRDS(
      paste0(strata.path, "StrataZones_ft_", ft, ".RDS")
    )
    
    #' Loop through vegetation-derived strata
    for(z in seq_len(nrow(zones))){
      
      zone.start <- zones$zone_start[z]
      zone.end   <- zones$zone_end[z]
      
      message("Zone: ", zone.start, " to ", zone.end, " m")
      
      #' Identify modelled heights within the stratum
      h_idx <- which(
        heights >= zone.start &
          heights < zone.end
      )
      
      #' Require at least two modelled heights
      if(length(h_idx) < 2) next
      
      distinct_mean <- list()
      distinct_sd <- list()
      
      #' Calculate climatic distinctness separately for each year
      for(i in seq_along(yr.seq)){
        
        yr <- yr.seq[i]
        
        #' Identify annual layers for each climate variable
        idx_min  <- which(names(tmin.mean) == yr)
        idx_max  <- which(names(q90.tmax) == yr)
        idx_dr   <- which(names(DR.mean) == yr)
        idx_mean <- which(names(tmean.sd) == yr)
        
        #' Retain empty layers for missing years
        if(any(lengths(list(idx_min, idx_max, idx_dr, idx_mean)) == 0)){
          
          message("Adding empty year: ", sample.name, " ", yr)
          
          empty_year <- tmin.mean[[1]] * NA_real_
          
          distinct_mean[[i]] <- empty_year
          distinct_sd[[i]] <- empty_year
          
          next
        }
        
        #' Check that all modelled heights are represented
        stopifnot(
          length(idx_min) == length(heights),
          length(idx_max) == length(heights),
          length(idx_dr) == length(heights),
          length(idx_mean) == length(heights)
        )
        
        #' Extract climate variables at heights within the stratum
        tmin.sub    <- tmin.ft[[idx_min[h_idx]]]
        q90max.sub  <- q90max.ft[[idx_max[h_idx]]]
        DR.sub      <- DR.ft[[idx_dr[h_idx]]]
        tmeanSD.sub <- tmeanSD.ft[[idx_mean[h_idx]]]
        
        #' Combine standardised climate variables
        clim_stack <- c(
          tmin.sub,
          q90max.sub,
          DR.sub,
          tmeanSD.sub
        )
        
        #' Calculate pairwise climatic distinctness
        clim_distinct <- app(clim_stack, clim_dist)
        distinct_mean[[i]] <- clim_distinct[[1]]
        distinct_sd[[i]] <- clim_distinct[[2]]
      }
      
      #' Combine annual rasters
      distinct_mean <- rast(distinct_mean)
      distinct_sd <- rast(distinct_sd)
      
      names(distinct_mean) <- as.character(yr.seq)
      names(distinct_sd) <- as.character(yr.seq)

      #' Save annual climatic distinctness
      writeRaster(
        distinct_mean,
        paste0(outpath, "ft_", ft, "_Mean_allyears_",
               zone.start, "_", zone.end, ".tif"),
        overwrite = TRUE
      )
      
      writeRaster(
        distinct_sd,
        paste0(outpath, "ft_", ft, "_SD_allyears_",
               zone.start, "_", zone.end, ".tif"),
        overwrite = TRUE
      )
      
      gc()
    }
    rm(tmin.ft, tmeanSD.ft, q90max.ft, DR.ft, ft.mask)
    gc()
  }
} # End site loop
