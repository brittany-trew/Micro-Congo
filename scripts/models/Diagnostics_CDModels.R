#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Author: Brittany Trew
#' Description: Residuals, influence and spline sensitivity for warming models.

source("scripts/parameters.R")
if (!exists("table.path")) table.path <- table_dir
output <- file.path(table.path, "CD_models")
main_models <- readRDS(file.path(output, "CD_main_models.rds"))
stopifnot(all(paste0("M", 1:8) %in% names(main_models)))
seed <- 123L

save_diagnostics <- TRUE
#' [Residual diagnostics for main regression models]

diagnostic_dir <- file.path(output, "diagnostics")
dir.create(diagnostic_dir, showWarnings = FALSE)

set.seed(seed)

if (save_diagnostics) {
  
  for (i in names(main_models)) {
    
    message("Checking model ", i)
    
    m <- main_models[[i]]
    
    # Sample observations for visualisation only
    idx <- sample.int(nobs(m), min(10000L, nobs(m)))
    
    fitted_values <- fitted(m)[idx]
    h <- hatvalues(m)
    leverage <- h[idx]
    residuals_std <- residuals(m)[idx] / (sigma(m) * sqrt(1 - leverage))
    
    png(
      file.path(diagnostic_dir, paste0(i, "_diagnostics.png")),
      width = 2000, height = 1800, res = 180
    )
    
    tryCatch({
    par(mfrow = c(2, 2))
    
    # Residuals vs fitted
    plot(fitted_values, residuals_std,
         pch = 16, cex = 0.4, col = "#33333330",
         xlab = "Fitted values",
         ylab = "Standardised residuals",
         main = "Residuals vs fitted")
    
    abline(h = 0, lty = 2)
    if (!i %in% c("M3", "M4")) lines(lowess(fitted_values, residuals_std),
          col = "#852e47", lwd = 2)
    
    # Normal Q-Q
    qqnorm(residuals_std,
           pch = 16, cex = 0.4, col = "#33333350",
           main = "Normal Q-Q")
    
    qqline(residuals_std, col = "#852e47", lwd = 2)
    
    # Scale-location
    plot(fitted_values, sqrt(abs(residuals_std)),
         pch = 16, cex = 0.4, col = "#33333330",
         xlab = "Fitted values",
         ylab = "√|Standardised residuals|",
         main = "Scale-location")
    
    if (!i %in% c("M3", "M4")) lines(lowess(fitted_values, sqrt(abs(residuals_std))),
          col = "#852e47", lwd = 2)
    
    # Residuals vs leverage
    plot(leverage, residuals_std,
         pch = 16, cex = 0.4, col = "#33333330",
         xlab = "Leverage",
         ylab = "Standardised residuals",
         main = "Residuals vs leverage")
    
    abline(h = 0, lty = 2)
    
    }, finally = dev.off())
  }
}

# Full-data influence for unweighted lm fits. Calculate leverage once per fit.
influence_table <- do.call(rbind, lapply(names(main_models), function(id) {
  m <- main_models[[id]]
  h <- hatvalues(m)
  cook <- (residuals(m) / sigma(m))^2 * h / (m$rank * (1 - h)^2)
  data.frame(Model = id, N = nobs(m), Max_Cooks_D = max(cook, na.rm = TRUE),
             Max_leverage = max(h))
}))
print(influence_table)
write.csv(influence_table, file.path(output, "07_CD_influence.csv"), row.names = FALSE)

# Compare the two unadjusted trends using identical rows and log10 predictors.
# The spline is a sensitivity check only. Warming remains in degrees C per decade.
spline_table <- do.call(rbind, lapply(c("M1", "M2"), function(id) {
  fit <- main_models[[id]]
  alt <- lm(warming ~ splines::ns(log_dist, df = 4), data = fit$model,
            na.action = na.fail, model = FALSE)
  linear <- summary(fit)$adj.r.squared
  nonlinear <- summary(alt)$adj.r.squared
  data.frame(Model = id, N = nobs(fit), Linear = linear, Nonlinear = nonlinear,
             Difference_pp = 100 * (nonlinear - linear))}))
spline_print <- round(spline_table[, 3:5], 4)
spline_print <- cbind(spline_table[, 1:2], spline_print)
print(spline_print)
write.csv(spline_table, file.path(output, "08_CD_splines.csv"), row.names = FALSE)
