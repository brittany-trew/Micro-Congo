

#' Create SpatRaster object using a template
#' @import terra
.rast <- function(m,tem) {
  r<-rast(m)
  ext(r)<-ext(tem)
  terra::crs(r)<-terra::crs(tem)
  r
}


# fills NA values in a SpatRaster
.fillna<-function(ri,msk,zerotoNA=TRUE) {
  if (zerotoNA) ri[ri==0]<-NA
  mx<-min(dim(ri)[1:2])
  if (mx > 2) {
    r2<-.rastna(ri,2,msk)
    ri[is.na(ri)]<-r2[is.na(ri)]
  }
  if (mx > 4) {
    r2<-.rastna(ri,4,msk)
    ri[is.na(ri)]<-r2[is.na(ri)]
  }
  if (mx > 8) {
    r2<-.rastna(ri,8,msk)
    ri[is.na(ri)]<-r2[is.na(ri)]
  }
  if (mx > 16) {
    r2<-.rastna(ri,16,msk)
    ri[is.na(ri)]<-r2[is.na(ri)]
  }
  mm<-mean(as.vector(ri),na.rm=TRUE)
  ri[is.na(ri)]<-mm
  ri<-mask(ri,msk)
  return(ri)
}

#' Sorts out NAs in a raster dataset due to coarsening
.rastna<-function(r,af,msk) {
  r<-mask(r,msk)
  rc<-resample(aggregate(r,af,"mean",na.rm=TRUE),r)
  m<-.is(r)
  mc<-.is(rc)
  s<-which(is.na(m))
  m[s]<-mc[s]
  ro<-.rast(m,r)
  return(ro)
}

.is <- function(r) {
  if (class(r)[1] == "PackedSpatRaster") r<-rast(r)
  if (class(r)[1] != "matrix") {
    if (dim(r)[3] > 1) {
      y<-as.array(r)
    } else y<-as.matrix(r,wide=TRUE)
  } else y<-r
  y
}


.latslonsfromr <- function(r) {
  lats<-.latsfromr(r)
  lons<-.lonsfromr(r)
  xy<-data.frame(x=as.vector(lons),y=as.vector(lats))
  xy <- sf::st_as_sf(xy, coords = c('x', 'y'), crs = terra::crs(r))
  ll <- sf::st_transform(xy, 4326)
  ll <- data.frame(lat = sf::st_coordinates(ll)[,2],
                   long = sf::st_coordinates(ll)[,1])
  lons<-array(ll$long,dim=dim(lons))
  lats<-array(ll$lat,dim=dim(lats))
  return(list(lats=lats,lons=lons))
}

#' Latitudes from SpatRaster object
.latsfromr <- function(r) {
  e <- ext(r)
  lts <- rep(seq(e$ymax - res(r)[2] / 2, e$ymin + res(r)[2] / 2, length.out = dim(r)[1]), dim(r)[2])
  lts <- array(lts, dim = dim(r)[1:2])
  lts
}
#' Longitudes from SpatRaster object
.lonsfromr <- function(r) {
  e <- ext(r)
  lns <- rep(seq(e$xmin + res(r)[1] / 2, e$xmax - res(r)[1] / 2, length.out = dim(r)[2]), dim(r)[1])
  lns <- lns[order(lns)]
  lns <- array(lns, dim = dim(r)[1:2])
  lns
}


.rast <- function(m,tem) {
  r<-rast(m)
  ext(r)<-ext(tem)
  terra::crs(r)<-terra::crs(tem)
  r
}

#' sharpens a coarse resolution raster using a fine-resolution categorical raster
.sharpen <- function(coarse, fine, msk = TRUE) {
  if (msk) {
    mskc <- resample(fine, coarse)
    coarse <- mask(coarse, mskc)
  }
  # Produce table of categorical fine scale variable
  ufine <- unique(as.vector(fine))
  ufine <- ufine[is.na(ufine) == FALSE]
  # Calculate the mean value of coarse for each unique value of fine
  mcoarse <- 0
  for (i in 1:length(ufine)) {
    # Calculate fraction of each fine type in each coarse grid cell
    ftype <- fine
    ftype[ftype != ufine[i]] <-0
    ftype[ftype == ufine[i]] <-1
    cfrac <- resample(ftype, coarse)
    # multiply coarse by fraction and sum
    mucoarse <- cfrac * coarse
    fsum <- sum(as.vector(mucoarse), na.rm=TRUE)
    # Sum the fractions across cells
    csum <- sum(as.vector(cfrac), na.rm=TRUE)
    # Calculate the mean coarse for each fine type
    mcoarse[i] <- fsum / csum
  }
  mx <- (max(mcoarse) / mean(mcoarse)) * 3
  # Calculate a fine-scale dataset of expected values of coarse
  finem <- as.matrix(fine, wide = TRUE)
  evals <- finem * 0
  for (i in 1:length(ufine)) {
    s <- which(finem == ufine[i])
    evals[s] <- mcoarse[i]
  }
  evals <- .rast(evals, fine)
  # Calculate multiplier by dividing actual by expected (coarse scale)
  mu <- coarse / resample(evals, coarse)
  mskc <- mskc * 0 +1
  mskc[is.na(mskc)] <- 1
  mu <- .fillna(mu, mskc)
  mu <- resample(mu, fine)
  mu[mu > mx] <- mx
  sharpened <- mu * evals
  return(sharpened)
}



.modalReplace <- function(r) {
  vals <- values(r)
  valid_vals <- vals[!is.na(vals) & vals != 0]
  
  if (length(valid_vals) == 0) return(r)
  
  # Calculate mode manually
  tbl <- table(valid_vals)
  mval <- as.numeric(names(tbl)[which.max(tbl)])
  
  r[r == 0] <- mval
  return(r)
}


.clusterInfl <- function(cp){
  c.heights <- .findInflec(cp)$z
  c.max <- round(max(sapply(cp, function(df) max(df$z, na.rm = TRUE))),1)
  return(list(gheights = c.heights, gmax = c.max))
}


# Function to fill a single layer using CHM
.fillNas <- function(layer, chm.low) {
  df <- as.data.frame(c(layer, chm.low), na.rm = TRUE)
  colnames(df) <- c("micro", "chm")
  df <- df[is.finite(df$micro) & is.finite(df$chm), ]
  
  # Guard against empty or sparse data
  if (nrow(df) < 10) return(layer)
  
  # Try-catch in case lm() still fails (e.g., due to zero variance)
  tryCatch({
    mod <- lm(micro ~ chm, data = df)
    predicted <- terra::predict(chm.low, mod)
    filled <- layer
    na.idx <- is.na(values(layer))
    values(filled)[na.idx] <- values(predicted)[na.idx]
    return(filled)
  }, error = function(e) {
    warning("Skipping layer due to lm() failure: ", conditionMessage(e))
    return(layer)
  })
}

