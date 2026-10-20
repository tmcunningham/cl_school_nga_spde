# Build SPDE model
# Set priors for range (t0, prob that range is less than t0)
# And sigma (s0, prob that sd is greater than s0)
spde_model <- inla.spde2.pcmatern(mesh = mesh, 
                                  alpha = 2, 
                                  prior.range = c(1000, 0.5),
                                  prior.sigma = c(10, 0.01))

# Cluster precision prior
pc_prec <- list(prior = "pcprec", param = c(1, 0.1))

# Specify all components
cmp <- ~ -1 +
  lwq_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  oos_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  cl_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  haz_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  lwq_spat(geometry, model = spde_model, constr = TRUE) +
  oos_spec(geometry, model = spde_model, constr = TRUE) +
  cl_spec(geometry, model = spde_model, constr = TRUE) + 
  haz_spec(geometry, model = spde_model, constr = TRUE) +
  oos_pop_dens(pop_dens, model = "linear") +
  cl_pop_dens(pop_dens, model = "linear") +
  haz_pop_dens(pop_dens, model = "linear") +
  oos_schools(schools_per_pop, model = "linear") +
  cl_schools(schools_per_pop, model = "linear") +
  haz_schools(schools_per_pop, model = "linear") +
  oos_cropland(cropland_prop, model = "linear") +
  cl_cropland(cropland_prop, model = "linear") +
  haz_cropland(cropland_prop, model = "linear") +
  oos_svc_pop_dens(geometry, weights = pop_dens, model = spde_model) +
  cl_svc_pop_dens(geometry, weights = pop_dens, model = spde_model) +
  haz_svc_pop_dens(geometry, weights = pop_dens, model = spde_model) +
  oos_svc_schools(geometry, weights = schools_per_pop, model = spde_model) +
  cl_svc_schools(geometry, weights = schools_per_pop, model = spde_model) +
  haz_svc_schools(geometry, weights = schools_per_pop, model = spde_model) +
  oos_svc_cropland(geometry, weights = cropland_prop, model = spde_model) +
  cl_svc_cropland(geometry, weights = cropland_prop, model = spde_model) +
  haz_svc_cropland(geometry, weights = cropland_prop, model = spde_model) +
  lwq_intercept(1, model = "linear") +
  oos_intercept(1, model = "linear") +
  cl_intercept(1, model = "linear") +
  haz_intercept(1, model = "linear")