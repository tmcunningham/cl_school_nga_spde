source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

school_radius <- as.integer(Sys.getenv("SCHOOL_RADIUS"))
model_data_filename <- paste0("model_data_school_radius_", school_radius, "km.rds")

# Read in covars and mesh
covar_sf <- readRDS(file.path(DERIVED_DIR, "school_radius_sens_test", model_data_filename))
mesh <- readRDS(file.path(DERIVED_DIR, "school_radius_sens_test", "mesh.rds"))

# Run model setup which builds SPDE model and specifies components
source("R/csf/model_setup.R")

# Set formulae
covar_fmla.lwq <- lowest_wq ~ lwq_clust + lwq_spat
covar_fmla.oos <- out_of_school ~ oos_clust + lwq_spat + oos_spec + oos_pop_dens + oos_schools + oos_cropland
covar_fmla.cl <- cl ~ cl_clust + lwq_spat + cl_spec + cl_pop_dens + cl_schools + cl_cropland
covar_fmla.haz <- haz_work ~ haz_clust + lwq_spat + haz_spec + haz_pop_dens + haz_schools + haz_cropland

# Create likelihoods
covar_lik_lwq <- like(family = "binomial",
                      formula = covar_fmla.lwq,
                      Ntrials = covar_sf$total,
                      data = covar_sf
)

covar_lik_oos <- like(family = "binomial",
                      formula = covar_fmla.oos,
                      Ntrials = covar_sf$total,
                      data = covar_sf
)

covar_lik_cl <- like(family = "binomial",
                     formula = covar_fmla.cl,
                     Ntrials = covar_sf$total,
                     data = covar_sf
)

covar_lik_haz <- like(family = "binomial",
                      formula = covar_fmla.haz,
                      Ntrials = covar_sf$total,
                      data = covar_sf
)

# Set number of threads
INLA::inla.setOption(num.threads = INLA_THREADS)

# Fit model with covariates
covar_clust_fit <- bru(cmp, covar_lik_lwq, covar_lik_oos, covar_lik_cl, covar_lik_haz,
                       options = list(
                         control.compute = list(waic = TRUE, cpo = TRUE, dic = TRUE, mlik = TRUE),
                         control.inla = list(
                           int.strategy = "eb"
                         ),
                         verbose = TRUE,
                         bru_verbose = 1#, bru_init = covar_clust_fit1
                       )
)

# Save model
fit_filename <- paste0("covar_fit_school_radius_", school_radius, "km.rds")
saveRDS(covar_clust_fit, file = file.path(FIT_DIR, "school_radius_sens_test", fit_filename))