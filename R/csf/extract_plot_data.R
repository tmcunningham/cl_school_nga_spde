source("R/csf/config.R")

library(sf)
library(dplyr)


# Compare model data ------------------------------------------------------

spec_effs <- c("oos_spec", "cl_spec", "haz_spec")

effect_labels <- c(
  oos_spec = "OOS",
  cl_spec = "CL",
  haz_spec = "HW"
)

PLOT_DATA_DIR <- file.path(WORK_DIR, "plot_data")
dir.create(PLOT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)

extract_model_means <- function(path, keep_grid = FALSE) {
  
  pred <- readRDS(path)
  
  reference_surface <- pred[[spec_effs[1]]]
  
  if (inherits(reference_surface, "Spatial")) {
    reference_surface <- st_as_sf(reference_surface)
  }
  
  grid <- NULL
  
  if (keep_grid) {
    xy <- st_coordinates(reference_surface)
    
    grid <- data.frame(
      x = xy[, 1],
      y = xy[, 2]
    )
  }
  
  means <- setNames(
    lapply(spec_effs, function(effect) pred[[effect]]$mean),
    spec_effs
  )
  
  rm(pred, reference_surface)
  gc()
  
  list(grid = grid, means = means)
}

# Load Model 1 and retain the common prediction grid
x <- extract_model_means(
  file.path(PRED_DIR, "spat_pred.rds"),
  keep_grid = TRUE
)

prediction_grid <- x$grid
spat_means <- x$means

rm(x)
gc()

# Load Model 2
x <- extract_model_means(
  file.path(PRED_DIR, "covar_pred.rds")
)

covar_means <- x$means

rm(x)
gc()

# Load Model 3
x <- extract_model_means(
  file.path(PRED_DIR, "svc_pred.rds")
)

svc_means <- x$means

rm(x)
gc()

# Spatial correlations
model_correlations <- bind_rows(
  lapply(spec_effs, function(effect) {
    
    data.frame(
      outcome = unname(effect_labels[effect]),
      comparison = c(
        "Models 1 and 2",
        "Models 1 and 3",
        "Models 2 and 3"
      ),
      correlation = c(
        cor(
          spat_means[[effect]],
          covar_means[[effect]],
          use = "complete.obs"
        ),
        cor(
          spat_means[[effect]],
          svc_means[[effect]],
          use = "complete.obs"
        ),
        cor(
          covar_means[[effect]],
          svc_means[[effect]],
          use = "complete.obs"
        )
      )
    )
  })
)

subtract_surfaces <- function(model_2, model_1) {
  
  as.data.frame(
    setNames(
      Map(function(x, y) x - y, model_2, model_1),
      spec_effs
    )
  )
}

# Difference surfaces, without repeatedly storing coordinates
model_differences <- list(
  "Model 2 - Model 1" = subtract_surfaces(covar_means, spat_means),
  "Model 3 - Model 1" = subtract_surfaces(svc_means, spat_means),
  "Model 3 - Model 2" = subtract_surfaces(svc_means, covar_means)
)

comparison_data <- list(
  grid = prediction_grid,
  correlations = model_correlations,
  differences = model_differences
)

saveRDS(
  comparison_data,
  file.path(PLOT_DATA_DIR, "model_comparison_data.rds"),
  compress = "gzip"
)



# Extract other plot data -------------------------------------------------

summary_columns <- c(
  "mean",
  "sd",
  "q0.025",
  "q0.5",
  "q0.975"
)

compact_prediction <- function(input_file, output_file, quantities) {
  
  pred <- readRDS(input_file)
  
  quantities <- intersect(quantities, names(pred))
  
  reference_surface <- pred[[quantities[1]]]
  
  if (inherits(reference_surface, "Spatial")) {
    reference_surface <- st_as_sf(reference_surface)
  }
  
  xy <- st_coordinates(reference_surface)
  
  grid <- data.frame(
    x = xy[, 1],
    y = xy[, 2]
  )
  
  surfaces <- setNames(
    lapply(quantities, function(quantity) {
      
      surface <- pred[[quantity]]
      
      if (inherits(surface, "Spatial")) {
        surface <- st_as_sf(surface)
      }
      
      if (inherits(surface, "sf")) {
        surface <- st_drop_geometry(surface)
      }
      
      surface[
        intersect(summary_columns, names(surface))
      ]
    }),
    quantities
  )
  
  compact <- list(
    grid = grid,
    surfaces = surfaces
  )
  
  saveRDS(compact, output_file, compress = "gzip")
  
  rm(pred, compact, surfaces, reference_surface)
  gc()
}

model_quantities <- c(
  "lwq_spat",
  "oos_spec",
  "cl_spec",
  "haz_spec",
  "oos_spat",
  "cl_spat",
  "haz_spat",
  "prob_oos_spec_gt0",
  "prob_cl_spec_gt0",
  "prob_haz_spec_gt0",
  "pred_lwq_no_clust",
  "pred_oos_no_clust",
  "pred_cl_no_clust",
  "pred_haz_no_clust"
)

compact_prediction(
  file.path(PRED_DIR, "spat_pred.rds"),
  file.path(PLOT_DATA_DIR, "spat_plot_data.rds"),
  model_quantities
)

compact_prediction(
  file.path(PRED_DIR, "covar_pred.rds"),
  file.path(PLOT_DATA_DIR, "covar_plot_data.rds"),
  model_quantities
)

compact_prediction(
  file.path(PRED_DIR, "svc_pred.rds"),
  file.path(PLOT_DATA_DIR, "svc_plot_data.rds"),
  model_quantities
)

# SVC effects
svc_coef_effs <- c(
  "oos_svc_pop_dens",
  "oos_svc_schools",
  "oos_svc_cropland",
  "cl_svc_pop_dens",
  "cl_svc_schools",
  "cl_svc_cropland",
  "haz_svc_pop_dens",
  "haz_svc_schools",
  "haz_svc_cropland"
)

svc_prob_effs <- paste0(
  "prob_",
  gsub("_svc", "", svc_coef_effs),
  "_gt0"
)

compact_prediction(
  file.path(PRED_DIR, "svc_coef_pred.rds"),
  file.path(PLOT_DATA_DIR, "svc_coef_plot_data.rds"),
  c(svc_coef_effs, svc_prob_effs)
)