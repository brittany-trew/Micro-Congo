#' Coarse models.
scripts.path <- "scripts/"
source(paste0(scripts.path, "imbalanga/microParameters.R")) # loads worker functions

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
    daily_slice[daily_slice == -Inf] <- 0
    
    daily.min[,,i] <- apply(daily_slice, c(1, 2), min, na.rm = TRUE)
    daily.max[,,i] <- apply(daily_slice, c(1, 2), max, na.rm = TRUE)
    daily.mean[,,i] <- apply(daily_slice, c(1, 2), mean, na.rm = TRUE)
  }
  
  daily.list <- list(
    dailyMin = daily.min,
    dailyMax = daily.max,
    dailyMean = daily.mean,
    day = udays
  )
  
  return(daily.list)
}

tile.path <- paste0(head.path, "tiles/")
era5_out <- paste0(head.path, "/era5/")

all.tiles <- list.files(
  tile.path,
  pattern = "tile_\\d+\\.tif$",
  full.names = TRUE
)

# Heights (0.2, then 1 m intervals)
pai.layers <- list.files(
  paste0(head.path, "/pai"),
  pattern = "to_canopy.tif"
)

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
yr.seq <- seq(2024, 2004, -1)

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
  
  for(i in seq_along(files)){
    
    micro <- readRDS(files[[i]])
    
    #' Extract tile number from model output
    num <- as.integer(
      sub("^.*tile_(\\d+)_.*\\.RDS$", "\\1", basename(files[[i]]))
    )
    
    #' Match to corresponding tile raster
    tile.idx <- match(num, tile.ids)
    
    if(is.na(tile.idx)){
      stop(
        "No matching tile raster for: ",
        basename(files[[i]]),
        " (tile ID ", num, ")"
      )
    }
    
    tile.file <- tile.files[[tile.idx]]
    
    tile <- rast(tile.file)
    template <- crop(chm, tile)
    
    mmean <- rast(
      micro$dailyMean,
      crs = crs(template),
      ext = ext(template)
    )
    m.list[[i]] <- mmean
    
    mmax <- rast(
      micro$dailyMax,
      crs = crs(template),
      ext = ext(template)
    )
    max.list[[i]] <- mmax
    
    mmn <- rast(
      micro$dailyMin,
      crs = crs(template),
      ext = ext(template)
    )
    min.list[[i]] <- mmn
  }
  
  gc()
  
  m.list <- fix.gridcells(list.r = m.list, template = chm)
  valid.list <- Filter(Negate(is.null), m.list)
  mean.mos <- do.call(mosaic, c(valid.list, fun = mean))
  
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

for(i in seq_along(yr.seq)){
  
  yr <- yr.seq[i]
  
  #' Set up
  model.path <- paste0(head.path, "coarse_models/", yr, "/")
  chm <- rast(paste0(head.path, "/chm.tif"))
  
  #' Find whatever daily tile files are available
  daily <- list.files(
    model.path,
    pattern = paste0(
      "^microDaily_tile_[0-9]+_",
      hm,
      "m\\.RDS$"
    ),
    full.names = TRUE
  )
  print(head(daily))
  #' Nothing exists for this year, so move on
  if(length(daily) == 0){
    print(paste0("No files found for ", hm, "m ", yr, ". Skipping."))
    next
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
  print(summary(daily.r))
  #' Set temperatures to NA where model height exceeds the canopy
  below_height_mask <- chm < hm
  
  daily.r <- lapply(
    daily.r,
    function(r){
      mask(
        r,
        below_height_mask,
        maskvalues = 1,
        updatevalue = NA
      )
    }
  )
  print(summary(daily.r))
  #' Output folder
  outpath <- paste0(head.path, "coarse_results/")
  dir.create(outpath, showWarnings = FALSE)
  
  #' Save daily statistics
  writeRaster(
    daily.r$mean,
    paste0(outpath, "DailyMean_", yr, "_", hm, "m.tif"),
    overwrite = TRUE
  )
  
  writeRaster(
    daily.r$max,
    paste0(outpath, "DailyMax_", yr, "_", hm, "m.tif"),
    overwrite = TRUE
  )
  
  writeRaster(
    daily.r$min,
    paste0(outpath, "DailyMin_", yr, "_", hm, "m.tif"),
    overwrite = TRUE
  )
  
  rm(daily.r)
  gc()
}





