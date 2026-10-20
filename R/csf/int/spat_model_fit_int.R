source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

# Read in covars and mesh
covar_sf <- readRDS(file.path(DERIVED_DIR, "model_data.rds"))
mesh <- readRDS(file.path(DERIVED_DIR, "mesh.rds"))

# Run model setup which builds SPDE model and specifies components
source("R/csf/int/model_setup_int.R")

# Set formulae
spat_fmla.lwq <- lowest_wq ~ lwq_intercept + lwq_clust + lwq_spat
spat_fmla.oos <- out_of_school ~ oos_intercept + oos_clust + lwq_spat + oos_spec
spat_fmla.cl <- cl ~ cl_intercept + cl_clust + lwq_spat + cl_spec
spat_fmla.haz <- haz_work ~ haz_intercept + haz_clust + lwq_spat + haz_spec

# Create likelihoods
spat_lik_lwq <- like(family = "binomial",
                     formula = spat_fmla.lwq,
                     Ntrials = covar_sf$total,
                     data = covar_sf
)

spat_lik_oos <- like(family = "binomial",
                     formula = spat_fmla.oos,
                     Ntrials = covar_sf$total,
                     data = covar_sf
)

spat_lik_cl <- like(family = "binomial",
                    formula = spat_fmla.cl,
                    Ntrials = covar_sf$total,
                    data = covar_sf
)

spat_lik_haz <- like(family = "binomial",
                     formula = spat_fmla.haz,
                     Ntrials = covar_sf$total,
                     data = covar_sf
)

# Set number of threads
INLA::inla.setOption(num.threads = INLA_THREADS)

# Fit model
spat_clust_fit <- bru(cmp, spat_lik_lwq, spat_lik_oos, spat_lik_cl, spat_lik_haz,
                      options = list(
                        control.compute = list(waic = TRUE, cpo = TRUE, dic = TRUE, mlik = TRUE),
                        control.inla = list(
                          int.strategy = "eb"
                        ),
                        verbose = TRUE,
                        bru_verbose = 1#, bru_initial = spat_cpo
                      )
)

# Save fit
saveRDS(spat_clust_fit, file = file.path(FIT_DIR, "spat_fit_int.rds"))