#' Manuscript: Vertical microclimate diversity shapes thermal refugia in Congolese rainforests.
#' Date: August 2026
#' Author: Brittany Trew
#' Description: Model diagnostics

scripts.path <- "scripts/"
source(paste0(scripts.path, "parameters.R"))

#' [Residual diagnostics for main regression models]

diagnostic_dir <- file.path(output, "diagnostics")
dir.create(diagnostic_dir, showWarnings = FALSE)

set.seed(seed)

if (save_diagnostics) {
  
  for (i in names(main_models)) {
    
    message("Checking model ", i)
    
    m <- main_models[[i]]
    
    # Sample observations for visualisation only
    idx <- sample(seq_len(nobs(m)), 10000)
    
    fitted_values <- fitted(m)[idx]
    residuals_std <- rstandard(m)[idx]
    leverage <- hatvalues(m)[idx]
    
    png(
      file.path(diagnostic_dir, paste0(i, "_diagnostics.png")),
      width = 2000, height = 1800, res = 180
    )
    
    par(mfrow = c(2, 2))
    
    # Residuals vs fitted
    plot(fitted_values, residuals_std,
         pch = 16, cex = 0.4, col = "#33333330",
         xlab = "Fitted values",
         ylab = "Standardised residuals",
         main = "Residuals vs fitted")
    
    abline(h = 0, lty = 2)
    lines(lowess(fitted_values, residuals_std),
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
    
    lines(lowess(fitted_values, sqrt(abs(residuals_std))),
          col = "#852e47", lwd = 2)
    
    # Residuals vs leverage
    plot(leverage, residuals_std,
         pch = 16, cex = 0.4, col = "#33333330",
         xlab = "Leverage",
         ylab = "Standardised residuals",
         main = "Residuals vs leverage")
    
    abline(h = 0, lty = 2)
    
    dev.off()
  }
}


#' [Influence diagnostics]

influence_table <- data.frame(
  Model = names(main_models),
  
  N = sapply(main_models, nobs),
  
  Max_Cooks_D = sapply(main_models, function(m) {
    max(cooks.distance(m), na.rm = TRUE)
  }),
  
  Max_leverage = sapply(main_models, function(m) {
    max(hatvalues(m), na.rm = TRUE)
  }),
  
  row.names = NULL
)

print(influence_table)

write.csv(
  influence_table,
  file.path(output, "08_influence_diagnostics.csv"),
  row.names = FALSE
)