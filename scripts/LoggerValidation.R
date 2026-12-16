#' Logger Analyses.
scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

## Specific Helper (edited from original) ----
era5_process2 <- function(req, pathin, r, tme, out = "grid", lat = NA, long = NA, resampleout = TRUE) {
  if (class(req) == "logical") {
    files<-list.files(pathin)
    n<-length(files)
  } else {
    n<-length(req)
    files <- ""
    for (i in 1:n) files[i]<-req[[i]]$target
  }
  # Get raster template for nc file
  nc<-paste0(pathin,files[1])
  # Grid process
  climdata<-.extract_clima(nc, r, resampleout)
  if (n > 1) {
    for (i in 2:n) {
      nc<-paste0(pathin,files[i])
      climone<-.extract_clima(nc, r, resampleout)
      for (j in 1:9)  climdata[[j]]<-c(climdata[[j]], climone[[j]])
    }
  }
  tc<-climdata[[1]]
  tmenc<-as.POSIXlt(time(tc),tz="UTC")
  if (length(tmenc) > length(tme)) {
    s<-which(tmenc >= tme[1] & tmenc <= tme[length(tme)])
    for (i in 1:9) {
      ro<-climdata[[i]]
      ro<-ro[[s]]
      climdata[[i]]<-ro
    }
  }
  if (out == "point") {
    xy <- terra::vect(
      data.frame(x = long, y = lat),
      geom = c("x", "y"),
      crs = "EPSG:4326"
    )
    
    # Convert to the climate raster's coordinate system
    xy <- terra::project(xy, terra::crs(climdata[[1]]))
    m<-matrix(0,ncol=10,nrow=length(tme))
    for (i in 1:9) {
      v<-as.numeric(extract(climdata[[i]],xy))
      m[,i+1]<-v[-1]
    }
    climdata<-data.frame(m)
    names(climdata)<-c("obs_time","temp","relhum","pres","swdown","difrad","lwdown","windspeed","winddir","precip")
    climdata$obs_time<-tme
  } else {
    for (i in 1:9)  climdata[[i]]<-wrap(climdata[[i]])
  }
  return(climdata)
}


## Logger Data Processing ----
log.dat <- paste0(in.data,"Loggers/")

files <- list.files(log.dat, pattern = "0.csv", full.names = T)

log.records <- read.csv(paste0(in.data,"logger_records.csv"),header = T)
filtered.records <- vect(paste0(in.data,"shapefiles/loggers_Imbalanga.shp"))
imb_logs <- unique(filtered.records$ID)
log.records <- log.records %>%
  dplyr::filter(ID %in% imb_logs)
colnames(log.records) <- c("Serial","Site","Deploy_Date","Height","lat","long")

unique(log.records$Height)

file_ids <- sub("^data_([0-9]+)_.*$", "\\1", basename(files))
files <- files[file_ids %in% as.character(imb_logs)]

logger.list <- list()
for(i in seq_along(files)) {
  
  log.dat <- read.csv(files[[i]], sep = ";", header = FALSE)
  ID <- as.numeric(unlist(strsplit(files[[i]], "_"))[[2]])
  print(ID)
  ind.record <- dplyr::filter(log.records, Serial == ID)
  
  if(nrow(ind.record) == 0) next
  
  if(ind.record$Height > 0) {
    log.dat <- log.dat[, c(2, 4)]
  } else if(ind.record$Height == 0) {
    log.dat <- log.dat[, c(2, 6)]
  }
  
  colnames(log.dat) <- c("DateTime", "TMS")
  
  log.dat <- log.dat %>%
    dplyr::mutate(
      DateTime = lubridate::parse_date_time(DateTime, orders = "Y.m.d H:M"),
      TMS = as.numeric(TMS)
    ) %>%
    dplyr::filter(DateTime >= lubridate::dmy(ind.record$Deploy_Date)) %>%   # after June 30
    dplyr::arrange(DateTime)
  
  print(paste0("Height: ",ind.record$Height,". "))
  print(head(log.dat))
  
  logger.list[[as.character(ID)]] <- log.dat %>%
    dplyr::mutate(
      Serial.Number = ID,
      Site.ID = ind.record$Site,
      Height = ind.record$Height,
      Lat = ind.record$lat,
      Lon = ind.record$lon
    )
}


## Climate data download ----
r <- terra::aggregate(lc,100, fun = "modal")

start_time <- ymd_h(paste0(yr, "-01-01 00"))
end_time   <- ymd_h(paste0(yr, "-07-10 23"))
tme <- seq(from = start_time, to = end_time, by = "1 hour")

era5_yr <- paste0(era5_temp,yr,"/")
dir.create(era5_yr, showWarnings = F)

file_prefix <- paste0("era5_",yr)
req <- era5_download(r, tme, credentials = creds, file_prefix, pathout = era5_yr)
req[[1]]$target <- sub("\\.zip$", ".nc", req[[1]]$target)

#' Remove surplus folders and files (wish this junk didn't appear!).
all.files <- list.files(era5_yr, full.names = TRUE)
nc_files <- list.files(era5_yr, pattern = "\\.nc$", full.names = TRUE)
to_remove <- setdiff(all.files, nc_files)
is_dir <- file.info(to_remove)$isdir
dirs_to_remove <- to_remove[is_dir]
files_to_remove <- to_remove[!is_dir]
if (length(files_to_remove) > 0) file.remove(files_to_remove)
if (length(dirs_to_remove) > 0) unlink(dirs_to_remove, recursive = TRUE)



## Run microclimate model for each logger. ----
outpath <- paste0(out.data,"logger_models/")
dir.create(outpath)

for(i in 1:length(logger.list)){
  
  #' Grab microclimate model drivers.
  lc      <- rast(paste0(head.path, "/landcover.tif"))
  dem     <- rast(paste0(head.path, "/dem.tif"))
  chm     <- rast(paste0(head.path, "/chm.tif"))
  refl.g  <- rast(paste0(head.path, "/reflectance/groundR.tif"))
  refl.c  <- rast(paste0(head.path, "/reflectance/leafR.tif"))
  soiltype<- rast(paste0(head.path, "/soiltype.tif"))
  
  upscaler::show_progress_bar()
  
  log <- logger.list[[i]]
  print(log$Serial.Number[1])
  
  #' Define logger params
  hm <- log$Height[1]
  x <- log$Lat[[1]]
  y <- log$Lon[[1]]
  yr <- 2026
  
  era5climdata <- era5_process2(req = NA, 
                                pathin = era5_yr, 
                                r, tme, 
                                out = 'point',
                                lat = x,
                                long = y)
  
  #' Height-dependent PAI
  
  pai     <- rast(paste0(head.path, "/pai/PAI_", hm,".0m", "_to_canopy.tif"))
  pai[is.na(pai)] <- 0
  
  pai_0m  <- rast(paste0(head.path, "/pai/PAI_0.0m_to_canopy.tif"))
  pai_0m[is.na(pai_0m)] <- 0
  
  pai <- terra::resample(pai, chm)
  pai_0m <- terra::resample(pai_0m, chm)
  lc <- terra::resample(lc, chm, method = "near")
  soiltype <- terra::resample(soiltype, chm, method = "near")
  refl.g <- terra::resample(refl.g, chm)
  refl.c <- terra::resample(refl.c, chm)
  dem <- terra::resample(dem, chm)
  
  all.params <- list(
    pai = pai,
    pai_0m = pai_0m,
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
  
  veg <- microclimf::vegpfromhab(
    habitats = all.params$landuse, 
    hgts = all.params$canopy.height,
    pai = .is(all.params$pai_0m),
    clump0 = TRUE,
    lat = log$Lat,
    long = log$Lon
  )
  pointm <- tryCatch(
    runpointmodel(
      weather = era5climdata,
      reqhgt = hm,
      dtm = all.params$dem,
      vegp = veg,
      soilc = soil.m
    ),
    error = function(e) {
      message("Skipping: ", conditionMessage(e))
      return(NULL)
    }
  )
  
  if (is.null(pointm)) next
  
  head(pointm$weather)
  saveRDS(pointm, paste0(outpath,"model_",log$Serial.Number[1],".RDS"))
}



## Comparing Accuracy ----
comparison_list <- vector("list", length(logger.list))

for (i in seq_along(logger.list)) {
  
  log <- logger.list[[i]]
  if (nrow(log) == 0) next
  
  serial <- log$Serial.Number[1]
  model_file <- paste0(outpath, "model_", serial, ".RDS")
  
  # Skip loggers without modelled data
  if (!file.exists(model_file)) {
    message("Skipping logger ", serial, ": no model file")
    next
  }
  
  model.dat <- readRDS(model_file)
  
  # Calculate hourly logger means
  log_hourly <- log %>%
    dplyr::mutate(DateTime = floor_date(DateTime, unit = "hour")) %>%
    dplyr::group_by(DateTime) %>%
    dplyr::summarise(
      TMS = if (all(!is.finite(TMS))) {
        NA_real_
      } else {
        mean(TMS[is.finite(TMS)])
      },
      .groups = "drop"
    ) %>%
    dplyr::filter(DateTime >= start_time, DateTime <= end_time)
  
  # Calculate daily logger temperatures using complete days
  log_daily <- log_hourly %>%
    dplyr::mutate(Date = as.Date(DateTime, tz = "UTC")) %>%
    dplyr::group_by(Date) %>%
    dplyr::filter(n() == 24, all(is.finite(TMS))) %>%
    dplyr::summarise(
      observed_mean = mean(TMS),
      observed_max = max(TMS),
      .groups = "drop"
    )
  
  # Calculate daily modelled temperatures using complete days
  model_daily <- tibble(
    DateTime = model.dat$weather$obs_time,
    temp = model.dat$weather$temp
  ) %>%
    dplyr::filter(DateTime >= start_time, DateTime <= end_time) %>%
    dplyr::mutate(Date = as.Date(DateTime, tz = "UTC")) %>%
    dplyr::group_by(Date) %>%
    dplyr::filter(
      n() == 24,
      n_distinct(DateTime) == 24,
      all(is.finite(temp))
    ) %>%
    dplyr::summarise(
      modelled_mean = mean(temp),
      modelled_max = max(temp),
      .groups = "drop"
    )
  
  # Match logger and modelled data by date
  matched <- inner_join(log_daily, model_daily, by = "Date")
  
  if (nrow(matched) == 0) {
    message("Skipping logger ", serial, ": no matching complete days")
    next
  }
  
  coords <- log.records %>%
    dplyr::filter(Serial == serial) %>%
    dplyr::distinct(lat, long)
  
  comparison_list[[i]] <- matched %>%
    dplyr::mutate(
      Serial.Number = serial,
      Height = log$Height[1],
      lon = coords$long[1],
      lat = coords$lat[1],
      .before = 1
    )
}

# Combine daily comparisons across all loggers
comparison_daily <- bind_rows(comparison_list)

if (nrow(comparison_daily) == 0) {
  stop("No matching complete days found for any logger.")
}

# Calculate accuracy separately for each height
accuracy_by_height <- comparison_daily %>%
  dplyr::group_by(Height) %>%
  dplyr::summarise(
    n_loggers = n_distinct(Serial.Number),
    n_logger_days = n(),
    
    RMSE_mean = sqrt(mean((modelled_mean - observed_mean)^2)),
    bias_mean = mean(modelled_mean - observed_mean),
    MAE_mean = mean(abs(modelled_mean - observed_mean)),
    
    RMSE_max = sqrt(mean((modelled_max - observed_max)^2)),
    bias_max = mean(modelled_max - observed_max),
    MAE_max = mean(abs(modelled_max - observed_max)),
    
    .groups = "drop"
  )

r2_by_height <- comparison_daily %>%
  dplyr::group_by(Height) %>%
  dplyr::summarise(
    R2_mean = cor(observed_mean, modelled_mean)^2,
    R2_max = cor(observed_max, modelled_max)^2,
    .groups = "drop"
  )

accuracy_by_height <- accuracy_by_height %>%
  left_join(r2_by_height, by = "Height")

print(accuracy_by_height, width = Inf)

comparison_daily %>%
  dplyr::group_by(Height, Serial.Number) %>%
  dplyr::summarise(
    R2_mean = cor(observed_mean, modelled_mean)^2,
    R2_max = cor(observed_max, modelled_max)^2,
    .groups = "drop"
  ) %>%
  print(n = Inf)

#' Save results
print(accuracy_by_height)
write.csv(accuracy_by_height, paste0(out.data,"tables/logger_validation.csv"))

#; Plot daily maxima, coloured by height
heights <- sort(unique(comparison_daily$Height))
height_cols <- setNames(
  colorRampPalette(colour.p)(length(heights)), # swap to option3 if preferred
  as.character(heights)
)


## Daily Max Comparisons ----
# Shared limits across all panels
axis_limits <- range(
  comparison_daily$observed_max,
  comparison_daily$modelled_max,
  na.rm = TRUE
)

plots <- lapply(heights, function(h) {
  
  plot_data <- comparison_daily %>%
    dplyr::filter(Height == h)
  
  ggplot(plot_data, aes(x = observed_max, y = modelled_max)) +
    geom_abline(
      intercept = 0, slope = 1,
      linetype = "dashed", colour = "grey20"
    ) +
    geom_point(colour = "#333333", alpha = 0.6, size = 0.6) +
    coord_equal(xlim = axis_limits, ylim = axis_limits) +
    labs(
      title = paste(h, "m"),
      x = "Observed daily maximum (°C)",
      y = "Modelled daily maximum (°C)"
    ) +
    theme_classic(base_size = 12)
})

pltmax <- wrap_plots(plots, ncol = 3)
pltmax

ggsave(filename = paste0(
  out.data, "plots/logger_validation_tmax.png"),
  plot = pltmax,
  width = 8,
  height = 6,
  units = "in",
  dpi = 400
)



## Daily Mean Comparisons ----
# Shared limits across all panels
axis_limits <- range(
  comparison_daily$observed_mean,
  comparison_daily$modelled_mean,
  na.rm = TRUE
)

plots <- lapply(heights, function(h) {
  
  plot_data <- comparison_daily %>%
    dplyr::filter(Height == h)
  
  ggplot(plot_data, aes(x = observed_mean, y = modelled_mean)) +
    geom_abline(
      intercept = 0, slope = 1,
      linetype = "dashed", colour = "grey20"
    ) +
    geom_point(colour = "#333333", alpha = 0.6, size = 0.6) +
    coord_equal(xlim = axis_limits, ylim = axis_limits) +
    labs(
      title = paste(h, "m"),
      x = "Observed daily mean (°C)",
      y = "Modelled daily mean (°C)"
    ) +
    theme_classic(base_size = 12)
})

pltmn <- wrap_plots(plots, ncol = 3)
pltmn

ggsave(filename = paste0(
  out.data, "plots/logger_validation_tmean.png"),
  plot = pltmn,
  width = 8,
  height = 6,
  units = "in",
  dpi = 400
)




## Timeseries Plots ----

# Prepare data ------------------------------------------------------------
heights <- sort(unique(comparison_daily$Height))

height_cols <- setNames(
  colorRampPalette(unname(colour.p))(length(heights)),
  as.character(heights)
)

# Convert observed/modelled values into a single temperature column
plot_long <- comparison_daily %>%
  pivot_longer(
    cols = c(
      observed_max, modelled_max,
      observed_mean, modelled_mean
    ),
    names_to = c("Source", "Metric"),
    names_pattern = "(observed|modelled)_(max|mean)",
    values_to = "Temperature"
  ) %>%
  mutate(
    Height = factor(Height, levels = heights),
    Source = factor(
      Source,
      levels = c("observed", "modelled"),
      labels = c("Observed", "Modelled")
    )
  ) %>%
  # Average any replicate loggers at the same location, height and date
  group_by(lon, lat, Date, Height, Source, Metric) %>%
  summarise(
    Temperature = if (all(is.na(Temperature))) {
      NA_real_
    } else {
      mean(Temperature, na.rm = TRUE)
    },
    .groups = "drop"
  )

sites <- plot_long %>%
  distinct(lon, lat) %>%
  arrange(lon, lat)

make_site_wrap <- function(site_lon, site_lat, metric = "max") {
  
  site_data <- plot_long %>%
    dplyr::filter(
      lon == site_lon,
      lat == site_lat,
      Metric == metric
    )
  
  site_heights <- sort(unique(as.numeric(as.character(site_data$Height))))
  metric_label <- if (metric == "max") "maximum" else "mean"
  
  # Shared temperature scale across heights within this site
  y_limits <- range(site_data$Temperature, na.rm = TRUE)
  
  panels <- lapply(site_heights, function(h) {
    
    dat <- site_data %>%
      dplyr::filter(Height == as.character(h))
    
    ggplot(
      dat,
      aes(x = Date, y = Temperature, alpha = Source, group = Source)
    ) +
      geom_line(
        colour = height_cols[[as.character(h)]],
        linewidth = 0.6,
        linetype = "solid",
      ) +
      scale_alpha_manual(
        name = NULL,
        values = c("Observed" = 1, "Modelled" = 0.5)
      )+
      scale_x_date(
        date_breaks = "2 months",
        date_labels = "%b",
        expand = expansion(mult = c(0.01, 0.02))
      ) +
      coord_cartesian(ylim = y_limits) +
      labs(
        title = paste0(h, " m"),
        x = NULL,
        y = paste0("Daily ", metric_label, " (°C)")      
        ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(face = "bold", size = 13),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()
      )
  })
  
  wrap_plots(panels, ncol = 2, guides = "collect") +
    plot_annotation(
      title = paste("Daily", metric_label, "temperature"),
      subtitle = sprintf(
        "Longitude %.5f  |  Latitude %.5f",
        site_lon, site_lat
      ),
      theme = theme(
        plot.title = element_text(face = "bold", size = 16),
        plot.subtitle = element_text(colour = "grey40")
      )
    )
}

# Create and save one wrap per site, for each metric -----------------------
plot_dir <- file.path(out.data, "plots", "validation")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

plots_max  <- vector("list", nrow(sites))
plots_mean <- vector("list", nrow(sites))

for (i in seq_len(nrow(sites))) {
  
  plots_max[[i]] <- make_site_wrap(
    sites$lon[i], sites$lat[i], "max"
  )
  
  plots_mean[[i]] <- make_site_wrap(
    sites$lon[i], sites$lat[i], "mean"
  )
  
  site_tag <- sprintf(
    "lon_%.6f_lat_%.6f",
    sites$lon[i], sites$lat[i]
  )
  
  n_heights <- plot_long %>%
    dplyr::filter(
      lon == sites$lon[i],
      lat == sites$lat[i]
    ) %>%
    dplyr::summarise(n = n_distinct(Height)) %>%
    pull(n)
  
  plot_height <- 2.3 * ceiling(n_heights / 2) + 1
  
  ggsave(
    file.path(plot_dir, paste0(site_tag, "_tmax.png")),
    plot = plots_max[[i]],
    width = 11, height = plot_height, units = "in", dpi = 400
  )
  
  ggsave(
    file.path(plot_dir, paste0(site_tag, "_tmean.png")),
    plot = plots_mean[[i]],
    width = 11, height = plot_height, units = "in", dpi = 400
  )
}

# View the first site's wraps
plots_max[[1]]
plots_mean[[1]]



## SD of forest column using Loggers ----
# Observed daily maximum per height
height_max <- comparison_daily %>%
  dplyr::group_by(lon, lat, Date, Height) %>%
  dplyr::summarise(
    Tmax = mean(observed_max, na.rm = TRUE),
    .groups = "drop"
  )

# Daily SD across heights at each site
daily_sd <- height_max %>%
  dplyr::group_by(lon, lat, Date) %>%
  dplyr::summarise(
    n_heights = sum(is.finite(Tmax)),
    sd_tmax = sd(Tmax[is.finite(Tmax)]),
    .groups = "drop"
  )

# Average daily SD across days
mean_daily_sd <- daily_sd %>%
  dplyr::filter(is.finite(sd_tmax)) %>%
  dplyr::group_by(lon, lat) %>%
  dplyr::summarise(
    n_days = dplyr::n(),
    mean_sd_tmax = mean(sd_tmax),
    .groups = "drop"
  )

mean_daily_sd


