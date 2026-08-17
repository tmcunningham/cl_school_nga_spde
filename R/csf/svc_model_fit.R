source("R/csf/config.R")

library(INLA)
library(inlabru)
library(sf)

# Read in covars and mesh
covar_sf <- readRDS(file.path(DERIVED_DIR, "model_data.rds"))
mesh <- readRDS(file.path(DERIVED_DIR, "mesh.rds"))

# Run model setup which builds SPDE model and specifies components
source("R/csf/model_setup.R")

# Formulas and likelihoods
svc_fmla.lwq <- lowest_wq ~ lwq_clust + lwq_spat
svc_fmla.oos <- out_of_school ~ oos_clust + lwq_spat + oos_spec + oos_svc_pop_dens + oos_svc_schools + oos_svc_cropland
svc_fmla.cl <- cl ~ cl_clust + lwq_spat + cl_spec + cl_svc_pop_dens + cl_svc_schools + cl_svc_cropland
svc_fmla.haz <- haz_work ~ haz_clust + lwq_spat + haz_spec + haz_svc_pop_dens + haz_svc_schools + haz_svc_cropland

svc_lik_lwq <- like(family = "binomial",
                    formula = svc_fmla.lwq,
                    Ntrials = covar_sf$total,
                    data = covar_sf
)

svc_lik_oos <- like(family = "binomial",
                    formula = svc_fmla.oos,
                    Ntrials = covar_sf$total,
                    data = covar_sf
)

svc_lik_cl <- like(family = "binomial",
                   formula = svc_fmla.cl,
                   Ntrials = covar_sf$total,
                   data = covar_sf
)

svc_lik_haz <- like(family = "binomial",
                    formula = svc_fmla.haz,
                    Ntrials = covar_sf$total,
                    data = covar_sf
)

# Set number of threads
INLA::inla.setOption(num.threads = INLA_THREADS)

# Fit SVC model
svc_clust_fit <- bru(cmp, svc_lik_lwq, svc_lik_oos, svc_lik_cl, svc_lik_haz,
                     options = list(
                       control.compute = list(waic = TRUE, cpo = TRUE, dic = TRUE, mlik = TRUE),
                       control.inla = list(
                         int.strategy = "eb"
                       ),
                       verbose = TRUE,
                       bru_verbose = 1#, bru_int = svc_clust_fit
                     ))

saveRDS(svc_clust_fit, file = file.path(FIT_DIR, "svc_fit.rds"))