source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

# Read in fit and pred grid
spat_clust_fit <- readRDS(file.path(FIT_DIR, "spat_fit.rds"))
pred_sf <- readRDS(file.path(DERIVED_DIR, "prediction_grid_1km.rds"))

# Predict empty model
spat_clust_pred <- predict(spat_clust_fit, pred_sf,
                           ~list(
                             lwq_spat = lwq_spat,
                             
                             oos_spec = oos_spec,
                             cl_spec  = cl_spec,
                             haz_spec = haz_spec,
                             
                             prob_oos_spec_gt0 = as.numeric(oos_spec > 0),
                             prob_cl_spec_gt0  = as.numeric(cl_spec > 0),
                             prob_haz_spec_gt0 = as.numeric(haz_spec > 0),
                             
                             oos_spat = lwq_spat + oos_spec,
                             cl_spat  = lwq_spat + cl_spec,
                             haz_spat = lwq_spat + haz_spec,
                             
                             pred_lwq_no_clust = plogis(lwq_spat),
                             pred_oos_no_clust = plogis(lwq_spat + oos_spec),
                             pred_cl_no_clust = plogis(lwq_spat + cl_spec),
                             pred_haz_no_clust = plogis(lwq_spat + haz_spec),
                             
                             pred_lwq = plogis(lwq_clust + lwq_spat),
                             pred_oos = plogis(oos_clust + lwq_spat + oos_spec),
                             pred_cl = plogis(cl_clust + lwq_spat + cl_spec),
                             pred_haz = plogis(haz_clust + lwq_spat + haz_spec)
                           ),
                           n.samples = N_PRED_SAMPLES,
                           seed = PRED_SEED,
                           num.threads = INLA_THREADS)

# Save prediction
saveRDS(spat_clust_pred, file = file.path(PRED_DIR, "spat_pred.rds"))