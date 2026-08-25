source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

# Read in fit and pred grid
svc_clust_fit <- readRDS(file.path(FIT_DIR, "svc_fit.rds"))
pred_sf <- readRDS(file.path(DERIVED_DIR, "prediction_grid_1km.rds"))

# Predict on raster
svc_clust_pred <- predict(svc_clust_fit, pred_sf, 
                          ~list(
                            lwq_spat = lwq_spat,
                            
                            oos_spec = oos_spec,
                            cl_spec = cl_spec,
                            haz_spec = haz_spec,
                            
                            prob_oos_spec_gt0 = as.numeric(oos_spec > 0),
                            prob_cl_spec_gt0 = as.numeric(cl_spec > 0),
                            prob_haz_spec_gt0 = as.numeric(haz_spec > 0),
                            
                            oos_spat = lwq_spat + oos_spec,
                            cl_spat = lwq_spat + cl_spec,
                            haz_spat = lwq_spat + haz_spec,
                            
                            pred_lwq_no_clust = plogis(lwq_spat),
                            pred_oos_no_clust = plogis(lwq_spat + oos_spec + oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland),
                            pred_cl_no_clust = plogis(lwq_spat + cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland),
                            pred_haz_no_clust = plogis(lwq_spat + haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland),
                            
                            pred_lwq = plogis(lwq_clust + lwq_spat),
                            pred_oos = plogis(oos_clust + lwq_spat + oos_spec + oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland),
                            pred_cl = plogis(cl_clust + lwq_spat + cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland),
                            pred_haz = plogis(haz_clust + lwq_spat + haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland),
                            
                            excess_oos = oos_spec + oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland,
                            excess_cl = cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland,
                            excess_haz = haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland,
                            
                            prob_excess_oos_gt0 = as.numeric(oos_spec +oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland > 0),
                            prob_excess_cl_gt0 = as.numeric(cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland > 0),
                            prob_excess_haz_gt0 = as.numeric(haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland > 0)
                          ),
                          n.samples = N_PRED_SAMPLES,
                          num.threads = INLA_THREADS)

# Save prediction
saveRDS(svc_clust_pred, file.path(PRED_DIR, "svc_pred.rds"))