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
                             logit_lwq = lwq_clust + lwq_spat,
                             logit_oos = oos_clust + lwq_spat + oos_spec,
                             logit_cl = cl_clust + lwq_spat + cl_spec,
                             logit_haz = haz_clust + lwq_spat + haz_spec,
                             pred_lwq = exp(lwq_clust + lwq_spat) / (1 + exp(lwq_clust + lwq_spat)),
                             pred_oos = exp(oos_clust + lwq_spat + oos_spec) / (1 + exp(oos_clust + lwq_spat + oos_spec)),
                             pred_cl = exp(cl_clust + lwq_spat + cl_spec) / (1 + exp(cl_clust + lwq_spat + cl_spec)),
                             pred_haz = exp(haz_clust + lwq_spat + haz_spec) / (1 + exp(haz_clust + lwq_spat + haz_spec)),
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
saveRDS(spat_clust_pred, file = file.path(PRED_DIR, "spat_pred.rds"))