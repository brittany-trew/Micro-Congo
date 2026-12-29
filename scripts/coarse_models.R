#' Coarse models.
scripts.path <- "scripts/"
source(paste0(scripts.path,"imbalanga/microParameters.R")) # loads worker functions

# -------------------------------
# Cluster batch command
# -------------------------------
array_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
offset <- as.numeric(Sys.getenv("ARRAY_OFFSET", "0"))
d <- array_id + offset

## Microclimf Models ----
#' Extract daily min, mean, max.
compute.daily <- function(tme, model_sub){
  
  udays <- unique(as.Date(tme))
  ndays <- length(udays)
  
  daily.min <- array(NA, dim = c(dim(model_sub)[c(1:2)], ndays))
  daily.max <- array(NA, dim = dim(daily.min))
  daily.mean <- array(NA, dim = dim(daily.min))
  
  # Loop over days and compute summaries
  for (i in seq_along(udays)) {
    day_indices <- which(as.Date(tme) == udays[i])
    daily_slice <- model_sub[,,day_indices]
    daily_slice[daily_slice==-Inf] <- 0
    
    daily.min[,,i] <- apply(daily_slice, c(1, 2), min, na.rm = TRUE)
    daily.max[,,i] <- apply(daily_slice, c(1, 2), max, na.rm = TRUE)
    daily.mean[,,i] <- apply(daily_slice, c(1, 2), mean, na.rm = TRUE)
  }
  daily.list <- list(
    dailyMin = daily.min, 
    dailyMax = daily.max, 
    dailyMean = daily.mean,
    day = udays)
  return(daily.list)
}

tile.path <- paste0(head.path, "tiles/")
era5_out  <- paste0(head.path, "/era5/")

all.tiles <- list.files(tile.path, pattern = "tile_\\d+\\.tif$", full.names = TRUE)

# Heights (0.2, then 1 m intervals
pai.layers <- list.files(
  paste0(head.path,"/pai"), 
  pattern = "to_canopy.tif")
n.h <- length(pai.layers)

# Maximum available PAI height
max_pai_height <- n.h * 0.5

# Model at 0.2 m, then every 1 m
model.heights <- c(
  0.2,
  seq(1, max_pai_height, by = 1)
)

n_heights <- length(model.heights)

hm <- model.heights[d]
yr.seq <- seq(2024,2004,-1)

for(a in 1:length(yr.seq)){
  
  yr <- yr.seq[a]
  print(yr)
  
  start_time <- lubridate::ymd_h(paste0(yr, "-01-01 00"))
  end_time   <- lubridate::ymd_h(paste0(yr, "-12-31 23"))
  tme <- seq(from = start_time, to = end_time, by = "1 hour")
  
  for(i in 1:length(all.tiles)){
    
    if(i == 18 | i== 21) next
    upscaler::show_progress_bar(index = i)
    
    tile <- all.tiles[[i]]
    num <- sprintf("%02d", as.numeric(sub(".*tile_(\\d+)\\.tif$", "\\1", basename(tile))))
    print(num)
    
    #' ESA landcover
    lc <- rast(paste0(head.path, "/WorldCover2020_",sample.name,".tif"))
    lc <- project(lc,defined_proj, method = "near")
    tree_mask <- lc ==10
    bare_ground_mask <- lc == 50 | lc == 60
    grass_mask <- lc == 30
    lc[bare_ground_mask == 1] <- 16  # Bare ground
    lc[tree_mask == 1]        <- 2  # Evergreen broadleaf
    lc[grass_mask == 1]       <- 10  # short grassland
    
    
    #' MODIS LAI
    MODISpath <- paste0(head.path,"MODIS_LAI/")
    files <- list.files(paste0(MODISpath), full.names = T)
    r.list <- lapply(files, rast) 
    r.stk <- rast(r.list)
    r.stk <- scale_modis_lai(r.stk) # Scale raw MODIS leaf area index data. 
    r.array <- as.array(r.stk)
    nyr <- length(r.list) # number of years
    nmons <- nlyr(r.stk) # number of months included
    #' Convert to MODIS LAI to PAI.
    pai_m <- model_PAI(r.array, nyr, nmons)
    pai_modis <- rast(pai_m$pai_MODIS, crs = terra::crs(r.stk), ext = ext(r.stk))
    modis <- terra::resample(pai_modis, lc)
    
    #' resample DEM
    dem <- rast(paste0(head.path, "/dem.tif"))
    dem <- terra::resample(dem,modis)
    
    #' resample CHM
    chm <- rast(paste0(head.path, "/chm.tif"))
    chm <- terra::resample(chm,modis)
    
    #' resample reflectance
    refl.g  <- rast(paste0(head.path, "/reflectance/groundR.tif"))
    refl.c  <- rast(paste0(head.path, "/reflectance/leafR.tif"))
    refl.g <- terra::resample(refl.g,modis)
    refl.c <- terra::resample(refl.c,modis)
    
    #' resample soilc
    soiltype<- rast(paste0(head.path, "/soiltype.tif"))
    soiltype <- terra::resample(soiltype,modis, method = "near")
    
    
    all.params <- list(
      pai = modis,
      ground.r = refl.g,
      canopy.r = refl.c,
      soil.type = soiltype,
      canopy.height = chm,
      dem = dem,
      landuse = lc
    )
    
    soil.m <- c(soiltype = all.params$soil.type, groundr = all.params$ground.r)
    soil.m$soiltype <- .modalReplace(soil.m$soiltype)
    all.params$landuse <- .modalReplace(all.params$landuse)
    
    tile.temp <- rast(tile)
    tile.params <- lapply(all.params, function(x) crop(x, tile.temp))
    soil.m <- lapply(soil.m, function(x) crop(x, tile.temp))
    
    veggie <- microclimf::vegpfromhab(
      habitats = tile.params$landuse, 
      hgts = tile.params$canopy.height,
      pai = .is(tile.params$pai),
      clump0 = TRUE
    )
    
    clim.file <- paste0(era5_out, yr, "/", "ERA5_tile_", num, ".RDS")
    print(clim.file)
    climdata <- readRDS(clim.file)
    
    #' Add floor to radiation values (can't be < 0)
    swr <- terra::unwrap(climdata$swdown)
    swr[swr<0] <- 0
    climdata$swdown <- terra::wrap(swr)
    
    dfr <- terra::unwrap(climdata$difrad)
    dfr[dfr<0] <- 0
    climdata$difrad <- terra::wrap(dfr)
    
    # -------------------------------
    # Run point and array models
    # -------------------------------
    mm <- microclimf:::runpointmodela(
      climarrayr = climdata, tme = tme,
      reqhgt = hm, dtm = tile.params$dem, vegp = veggie,
      soilc  = soil.m, zref = 2, windhgt = 2
    )
    
    micromodel <- microclimf:::runmicro(
      micropoint = mm, reqhgt = hm, vegp = veggie, soilc  = soil.m,
      dtm = tile.params$dem, 
      dtmc = terra::unwrap(climdata$temp)[[1]]
    )
    rm(mm)
    dailyTz <- compute.daily(tme[-length(tme)], model_sub = micromodel$Tz)
    
    # -------------------------------
    # Save outputs
    # -------------------------------
    out.path <- paste0(head.path, "coarse_models/")
    dir.create(out.path, showWarnings = FALSE)
    out.path <- paste0(out.path, yr, "/")
    dir.create(out.path, showWarnings = FALSE)
    
    saveRDS(dailyTz,   paste0(out.path, "microDaily_tile_", num, "_" ,hm, "m.RDS"))
    
    print("model saved.")
    
  }
}




## Process model outputs ----
#' Helpers
merge.tiles.day <- function(files, tile.path, chm){
  #' Available tile rasters
  tile.files <- list.files(
    tile.path,
    pattern = "tile_\\d+\\.tif$",
    full.names = TRUE
  )
  
  tile.ids <- as.integer(
    sub(".*tile_(\\d+)\\.tif$", "\\1", basename(tile.files))
  )
  
  m.list <- list()
  max.list <- list()
  min.list <- list()
  
  for(i in 1:length(files)){
    
    micro <- readRDS(files[[i]])
    
    #' Extract tile number from model output
    num <- as.integer(
      sub("^.*tile_(\\d+)_.*\\.RDS$", "\\1", basename(files[[i]]))
    )
    
    #' Match to corresponding tile raster
    tile.file <- tile.files[match(num, tile.ids)]
    
    tile <- rast(tile.file)
    template <- crop(pai, tile)
    
    mmean <- rast(micro$dailyMean, crs = crs(template), ext = ext(template))
    m.list[[i]] <- mmean
    
    mmax <- rast(micro$dailyMax, crs = crs(template), ext = ext(template))
    max.list[[i]] <- mmax
    
    mmn <- rast(micro$dailyMin, crs = crs(template), ext = ext(template))
    min.list[[i]] <- mmn
  }
  
  gc()
  m.list <- fix.gridcells(list.r = m.list, template = pai)
  valid.list <- Filter(Negate(is.null), m.list)
  mean.mos <- do.call(mosaic, c(m.list, fun = mean))
  
  gc()
  max.list <- fix.gridcells(list.r = max.list, template = chm)
  valid.list <- Filter(Negate(is.null), max.list)
  max.mos <- do.call(mosaic, c(valid.list, fun = max))
  
  gc()
  min.list <- fix.gridcells(list.r = min.list, template = chm)
  valid.list <- Filter(Negate(is.null), min.list)
  min.mos <- do.call(mosaic, c(valid.list, fun = min))
  
  gc()
  
  return(list(
    mean = mean.mos,
    max = max.mos,
    min = min.mos
  ))
}
fix.gridcells <- function(list.r, template) {
  
  lapply(list.r, function(r) {
    
    #' Ensure CRS matches
    if(!same.crs(r, template)){
      r <- terra::project(r, template)
    }
    
    #' Align grid
    r <- terra::resample(r, template)
    
    return(r)
  })
}

for(i in 1:length(yr.seq)){
  
  yr <- yr.seq[i]
  #' Set up
  model.path <- paste0(head.path,"coarse_models/", yr, "/")
  chm <- rast(paste0(head.path, "/chm.tif"))
  
  #' Find whatever daily tile files are available
  daily <- list.files(
    model.path,
    pattern = paste0("microDaily_.*",hm,"m.RDS$"),
    full.names = TRUE
  )
  
  #' Nothing exists for this year, so move on
  if(length(daily) == 0){
    print(paste0("No files found for ", height, " ", yr, ". Skipping."))
    next()
  }
  
  print(paste0(
    "Merging ", length(daily),
    " tiles for ", yr
  ))
  
  #' Merge available tiles
  daily.r <- merge.tiles.day(
    files = daily,
    tile.path = tile.path,
    chm = chm
  )
  
  #' Set temperatures to NA where model height exceeds the canopy
  below_height_mask <- chm < hm
  daily.r <- lapply(daily.r,
                    function(r) {
                      mask(r,
                           below_height_mask,
                           maskvalues = 1,
                           updatevalue = NA)})
  #' Output folder
  outpath <- paste0(head.path,"coarse_results/")
  dir.create(outpath, showWarnings = FALSE)
  
  #' Save daily statistics
  writeRaster(
    daily.r$mean,
    paste0(outpath,"DailyMean_",yr,"_",hm,"m",".tif"),
    overwrite = TRUE
  )
  
  writeRaster(
    daily.r$max,
    paste0(outpath,"DailyMax_",yr,"_",hm,"m",".tif"),
    overwrite = TRUE
  )
  
  writeRaster(
    daily.r$min,
    paste0(outpath,"DailyMin_",yr,"_",hm,"m",".tif"),
    overwrite = TRUE
  )
  
  rm(daily.r)
  gc()
  
}




