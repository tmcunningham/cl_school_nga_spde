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
                            logit_lwq = lwq_clust + lwq_spat,
                            logit_oos = oos_clust + lwq_spat + oos_spec + oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland,
                            logit_cl = cl_clust + lwq_spat + cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland,
                            logit_haz = haz_clust + lwq_spat + haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland,
                            
                            pred_lwq = exp(lwq_clust + lwq_spat)/(1+exp(lwq_clust + lwq_spat)),
                            pred_oos = exp(oos_clust + lwq_spat + oos_spec + oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland)/(1+exp(oos_clust + lwq_spat + oos_spec + oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland)),
                            pred_cl = exp(cl_clust + lwq_spat + cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland) / (1+exp(cl_clust + lwq_spat + cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland)),
                            pred_haz = exp(haz_clust + lwq_spat + haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland) / (1+exp(haz_clust + lwq_spat + haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland)),
                            
                            lwq_spat = lwq_spat,
                            oos_spat = lwq_spat + oos_spec,
                            cl_spat = lwq_spat + cl_spec,
                            haz_spat = lwq_spat + haz_spec,
                            
                            oos_spec = oos_spec,
                            cl_spec = cl_spec,
                            haz_spec = haz_spec
                          ),
                          n.samples = N_PRED_SAMPLES,
                          seed = PRED_SEED,
                          num.threads = INLA_THREADS)

# Save prediction
saveRDS(svc_clust_pred, file.path(PRED_DIR, "svc_pred.rds"))