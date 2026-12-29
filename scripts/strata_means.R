#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew (*brittany.trew@fas.harvard.edu*)
#' Description: Summary metrics for strata layers.
#' 
#' # Setup ---------------------------------------------------------------------
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' Take the mean overall.
dir.create(tempdir(), recursive = TRUE, showWarnings = FALSE)
terraOptions(tempdir = tempdir())

for(i in 1:length(all.samples)){
  
  sample.name <- all.samples[[i]]
  rpath <- paste0(out.data,sample.name,"/rasters")
  dir.create(rpath)
  
  pca.path <- paste0(out.data,"pca_clusters/")
  pca <- rast(paste0(pca.path, sample.name, "_pca_C4.tif"))
  
  template <- rast(paste0(plot.path,"Fig3A_",sample.name,".tif"))
  pca <- mask(pca,template)
  
  writeRaster(pca, paste0(pca.path, sample.name, "_pca_masked.tif"),
              overwrite = T)
  
  spath <- paste0(out.data, "strata/")
  for(f in 1:4){
    ft <- f
    strata <- readRDS(paste0(spath,"StrataZones_ft_",ft,".RDS"))
    
    inpath <- paste0(volumes3,sample.name,"/strataSummary/")
    
    for(z in 1:nrow(strata)){
      
      z1 <- strata[z,] # isolate strata z.
      
      # if (file.exists(paste0(rpath, 
      #                        "/VerticalSDinDailyTmax_2004to2024_f",f,"_",
      #                        z1$zone_start,"to",
      #                        z1$zone_end,".tif"))){
      #   message("Skipping existing file. ")
      #   next
      # }
      
      #' SD of all years.
      sd_all  <- rast(list.files(
        inpath, 
        pattern = paste0("^verticalSD__f",f,"_s",z,".*.tif$"),  
        full.names = TRUE))
      sd_all <- mask(sd_all,pca)
      sd_all[pca != ft] <- NA
      
      #' Take the overall mean
      mean_sd <- app(sd_all, mean, na.rm = TRUE)
      plot(mean_sd)
      
      writeRaster(
        mean_sd,
        paste0(paste0(
          rpath, 
          "/VerticalSDinDailyTmax_2004to2024_f",f,"_",z1$zone_start,"to",z1$zone_end,".tif")),
        overwrite = TRUE)
    }
  }
  
  #' Temporal means.
  for(f in 1:4){
    ft <- f
    strata <- readRDS(paste0(spath,"StrataZones_ft_",ft,".RDS"))
    
    inpath <- paste0(out.data,sample.name,"/verticalSummary/")
    for(z in 1:nrow(strata)){
      
      z1 <- strata[z,]
        
      # if (file.exists(paste0(rpath, 
      #                        "/TemporalSDinDailyTmax_2004to2024_f",f,"_",
      #                        z1$zone_start,"to",
      #                        z1$zone_end,".tif"))){
      #   message("Skipping existing file. ")
      #   next
      # }
      
      files <- list.files(
        inpath,
        pattern = "^temporalSD_[0-9.]+m\\.tif$",
        full.names = TRUE
      )
      
      heights <- as.numeric(
        sub("^temporalSD_([0-9.]+)m\\.tif$", "\\1", basename(files))
      )
      keep <- heights >= z1$zone_start & heights < z1$zone_end
      zone_files <- files[keep]
      zone_heights <- heights[keep]
      # Sort numerically by height
      zone_files <- zone_files[order(zone_heights)]
      
      r <- terra::rast(zone_files)
      r <- mask(r,pca)
      r[pca != ft] <- NA
      mean_tsd <- app(r, mean, na.rm = TRUE)
      
      writeRaster(
        mean_tsd,
        paste0(paste0(rpath, "/TemporalSDinDailyTmax_2004to2024_f",f,"_",z1$zone_start,"to",z1$zone_end,".tif")),
        overwrite = TRUE)
      
    } # end strata loop
  } # end time loop
} # end site loop



