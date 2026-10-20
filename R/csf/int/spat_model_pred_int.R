source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

# Read in fit and pred grid
spat_clust_fit <- readRDS(file.path(FIT_DIR, "spat_fit_int.rds"))
pred_sf <- readRDS(file.path(DERIVED_DIR, "prediction_grid_1km.rds"))

# Predict empty model
spat_clust_pred <- predict(spat_clust_fit, pred_sf,
                           ~list(
                             lwq_only = lwq_spat,
                             
                             oos_only = oos_spec,
                             cl_only  = cl_spec,
                             haz_only = haz_spec,
                             
                             oos_spec = oos_intercept - lwq_intercept + oos_spec,
                             cl_spec  = cl_intercept - lwq_intercept + cl_spec,
                             haz_spec = haz_intercept - lwq_intercept + haz_spec,
                             
                             prob_oos_spec_gt0 = as.numeric(oos_intercept - lwq_intercept + oos_spec > 0),
                             prob_cl_spec_gt0  = as.numeric(cl_intercept - lwq_intercept + cl_spec > 0),
                             prob_haz_spec_gt0 = as.numeric(haz_intercept - lwq_intercept + haz_spec > 0),
                             
                             oos_spat = oos_intercept + lwq_spat + oos_spec,
                             cl_spat  = cl_intercept + lwq_spat + cl_spec,
                             haz_spat = haz_intercept + lwq_spat + haz_spec,
                             
                             pred_lwq_no_clust = plogis(lwq_intercept + lwq_spat),
                             pred_oos_no_clust = plogis(oos_intercept + lwq_spat + oos_spec),
                             pred_cl_no_clust = plogis(cl_intercept + lwq_spat + cl_spec),
                             pred_haz_no_clust = plogis(haz_intercept + lwq_spat + haz_spec),
                             
                             pred_lwq = plogis(lwq_intercept + lwq_clust + lwq_spat),
                             pred_oos = plogis(oos_intercept + oos_clust + lwq_spat + oos_spec),
                             pred_cl = plogis(cl_intercept + cl_clust + lwq_spat + cl_spec),
                             pred_haz = plogis(haz_intercept + haz_clust + lwq_spat + haz_spec)
                           ),
                           n.samples = N_PRED_SAMPLES,
                           num.threads = INLA_THREADS)

# Save prediction
saveRDS(spat_clust_pred, file = file.path(PRED_DIR, "spat_pred_int.rds"))