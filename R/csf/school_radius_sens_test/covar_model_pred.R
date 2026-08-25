source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

school_radius <- as.integer(Sys.getenv("SCHOOL_RADIUS"))
fit_filename <- paste0("covar_fit_school_radius_", school_radius, "km.rds")
pred_sf_filename <- paste0("prediction_grid_1km_school_radius_", school_radius, "km.rds")

# Read in fit and pred grid
covar_clust_fit <- readRDS(file.path(FIT_DIR, "school_radius_sens_test", fit_filename))
pred_sf <- readRDS(file.path(DERIVED_DIR, "school_radius_sens_test", pred_sf_filename))

# Predict covar model
covar_clust_pred <- predict(covar_clust_fit, pred_sf, 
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
                              pred_oos_no_clust = plogis(lwq_spat + oos_spec + oos_pop_dens + oos_schools + oos_cropland),
                              pred_cl_no_clust = plogis(lwq_spat + cl_spec + cl_pop_dens + cl_schools + cl_cropland),
                              pred_haz_no_clust = plogis(lwq_spat + haz_spec + haz_pop_dens + haz_schools + haz_cropland),
                              
                              pred_lwq = plogis(lwq_clust + lwq_spat),
                              pred_oos = plogis(oos_clust + lwq_spat + oos_spec + oos_pop_dens + oos_schools + oos_cropland),
                              pred_cl = plogis(cl_clust + lwq_spat + cl_spec + cl_pop_dens + cl_schools + cl_cropland),
                              pred_haz = plogis(haz_clust + lwq_spat + haz_spec + haz_pop_dens + haz_schools + haz_cropland),
                              
                              excess_oos = oos_spec + oos_pop_dens + oos_schools + oos_cropland,  
                              excess_cl = cl_spec + cl_pop_dens + cl_schools + cl_cropland,
                              excess_haz = haz_spec + haz_pop_dens + haz_schools + haz_cropland,
                              
                              prob_excess_oos_gt0 = as.numeric(oos_spec + oos_pop_dens + oos_schools + oos_cropland > 0),
                              prob_excess_cl_gt0 = as.numeric(cl_spec + cl_pop_dens + cl_schools + cl_cropland > 0),
                              prob_excess_haz_gt0 = as.numeric(haz_spec + haz_pop_dens + haz_schools + haz_cropland > 0),
                              
                              school_contribution_oos = oos_schools,
                              school_contribution_cl  = cl_schools,
                              school_contribution_haz = haz_schools
                            ),
                            n.samples = N_PRED_SAMPLES,
                            num.threads = INLA_THREADS)

# Save prediction
pred_filename <- paste0("covar_pred_school_radius_", school_radius, "km.rds")
saveRDS(covar_clust_pred, file.path(PRED_DIR, "school_radius_sens_test", pred_filename))