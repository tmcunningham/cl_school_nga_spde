source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

# Read in fit and pred grid
svc_clust_fit <- readRDS(file.path(FIT_DIR, "svc_fit.rds"))
svc_pred_sf <- readRDS(file.path(DERIVED_DIR, "prediction_grid_5km.rds"))

svc_clust_coef_pred <- predict(svc_clust_fit, svc_pred_sf,
                               ~list(oos_svc_pop_dens = oos_svc_pop_dens_eval(geometry),
                                     oos_svc_schools = oos_svc_schools_eval(geometry),
                                     oos_svc_cropland = oos_svc_cropland_eval(geometry),
                                     
                                     cl_svc_pop_dens = cl_svc_pop_dens_eval(geometry),
                                     cl_svc_schools = cl_svc_schools_eval(geometry),
                                     cl_svc_cropland = cl_svc_cropland_eval(geometry),
                                     
                                     haz_svc_pop_dens = haz_svc_pop_dens_eval(geometry),
                                     haz_svc_schools = haz_svc_schools_eval(geometry),
                                     haz_svc_cropland = haz_svc_cropland_eval(geometry))) 

# Save prediction
saveRDS(svc_clust_coef_pred, file.path(PRED_DIR, "svc_coef_pred.rds"))