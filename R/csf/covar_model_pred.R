source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

# Read in fit and pred grid
covar_clust_fit <- readRDS(file.path(FIT_DIR, "covar_fit.rds"))
pred_sf <- readRDS(file.path(DERIVED_DIR, "prediction_grid_1km.rds"))

# Predict covar model
covar_clust_pred <- predict(covar_clust_fit, pred_sf, 
                            ~list(
                              logit_lwq = lwq_clust + lwq_spat,
                              logit_oos = oos_clust + lwq_spat + oos_spec + oos_pop_dens + oos_schools + oos_cropland,
                              logit_cl = cl_clust + lwq_spat + cl_spec + cl_pop_dens + cl_schools + cl_cropland,
                              logit_haz = haz_clust + lwq_spat + haz_spec + haz_pop_dens + haz_schools + haz_cropland,
                              pred_lwq = exp(lwq_clust + lwq_spat)/(1+exp(lwq_clust + lwq_spat)),
                              pred_oos = exp(oos_clust + lwq_spat + oos_spec + oos_pop_dens + oos_schools + oos_cropland)/(1+exp(oos_clust + lwq_spat + oos_spec + oos_pop_dens + oos_schools + oos_cropland)),
                              pred_cl = exp(cl_clust + lwq_spat + cl_spec + cl_pop_dens + cl_schools + cl_cropland) / (1+exp(cl_clust + lwq_spat + cl_spec + cl_pop_dens + cl_schools + cl_cropland)),
                              pred_haz = exp(haz_clust + lwq_spat + haz_spec + haz_pop_dens + haz_schools + haz_cropland) / (1+exp(haz_clust + lwq_spat + haz_spec + haz_pop_dens + haz_schools + haz_cropland)),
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
saveRDS(covar_clust_pred, file.path(PRED_DIR, "covar_pred.rds"))