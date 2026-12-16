collapse_vertical <- function(files, chm) {
  r.lst <- lapply(files, load_masked, chm = chm)
  r.stk <- rast(r.lst)
  
  r.stk[r.stk < 0] <- NA
  
  n_days <- nlyr(r.lst[[1]])
  index  <- rep(seq_len(n_days), times = length(r.lst))
  
  colmax <- tapp(
    r.stk, index,
    fun = max,
    na.rm = TRUE
  )
  
  colmin <- tapp(
    r.stk, index,
    fun = min,
    na.rm = TRUE
  )
  
  colsd <- tapp(
    r.stk, index,
    fun = sd,
    na.rm = TRUE
  )
  
  col95 <- tapp(
    r.stk,
    index,
    fun = function(x, ...) {
      quantile(
        x,
        probs = 0.95,
        na.rm = TRUE,
        names = FALSE
      )
    }
  )
  
  gc()
  
  return(list(
    colmax = colmax,
    colmin = colmin,
    colsd  = colsd,
    col95  = col95
  ))
}

