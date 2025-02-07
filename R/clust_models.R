library(haven) # For reading SPSS
library(dplyr) # For wrangling
library(INLA) # For modelling
library(inlabru)
library(sf) # for spatial manipulation
library(ggplot2) # For plotting
library(terra) # For dealing with raster
library(stars)

# Define CRS based on https://epsg.io/32632 but with units set to be km
epsg32632km <- "+proj=utm +zone=33 +datum=WGS84 +units=km +no_defs +type=crs"


# Read in HH data
hh_mics6 <- read_spss("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hh.sav")

# Read in household members data
hl_mics6 <- read_spss("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hl.sav")

# Read in data for 5-17 YOs
fs_mics6 <- read_sav("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/fs.sav")

# Read in centroid co-ords and convert to sf
mics6_sf <- read_sav("data/mics/Nigeria MICS6 2021 spatial data/Anonymised_cluster_geocodes.sav") %>% 
  st_as_sf(coords = c("Longitude", "Latitude"),
           crs = "WGS84")

# Read in Nigeria boundary data and project to CRS
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_transform(epsg32632km) %>%
  st_geometry() %>% 
  st_union() %>% 
  nngeo::st_remove_holes()

nga_bbox <- st_bbox(nga_boundary)

# Create new binary variables for economic CL, HH chores CL and total CL (either)
# Based on UNICEF classification
# ONLY look at those 14 and younger
mics6_cl <- fs_mics6 %>% 
  filter(CB3 <= 14) %>% 
  mutate(hh_chores_hours = rowSums(select(.,CL8, CL10, CL13), na.rm = T), # Tot HH chores hours
         # Set hours as 0 for children who do no work
         ec_work_hours = as.numeric(ifelse(CL1A == 2 & CL1B == 2 & CL1C == 2 &
                                             CL1X == 2, 
                                           0, CL3)),
         # Children who work above UNICEF threshold
         ec_cl = (CB3 <= 11 & ec_work_hours >= 1) |
           (CB3 <= 14 & ec_work_hours >= 14),
         # Children who do more housework than UNICEF threshold
         hh_cl = hh_chores_hours >= 21,
         # Work and HH chores combined
         total_cl = ec_cl | hh_cl,
         school = case_when(CB4 == 2 ~ "Never",
                            CB7 == 2 ~ "Not current year",
                            CB7 == 1 ~ "Attended this year"),
         current_school = school == "Attended this year",
         out_of_school = !current_school,
         haz_work = case_when(CL4 == 1 | CL5 == 1 | CL6A == 1 | CL6B == 1 | CL6C == 1 | 
                                CL6D == 1 | CL6E == 1 | CL6X == 1 ~ TRUE,
                              CL4 == 9 | CL5 == 9 | CL6A == 9 | CL6B == 9 | CL6C == 9 | 
                                CL6D == 9 | CL6E == 9 | CL6X == 9 ~ NA,
                              TRUE ~ FALSE)) 

# Join other modules to CL data
mics6_children <- mics6_cl %>%
  left_join(hh_mics6, by = c("HH1", "HH2"), suffix = c("",".duplicate")) %>% 
  select(-ends_with(".duplicate")) %>% 
  left_join(hl_mics6, by = c("HH1", "HH2", "LN" = "HL1"), suffix = c("",".duplicate")) %>% 
  select(-ends_with(".duplicate"))


# Join child data to sf and drop NAs in outcomes
mics6_children_sf <- mics6_sf %>%
  right_join(filter(mics6_children, windex5 != 0, !is.na(total_cl), !is.na(out_of_school), !is.na(haz_work)), 
             by = "HH1", multiple = "all")

# Sf object with aggregated cluster level CL and school attendance
# Transform CRS to be flat - need to get distance measure in e.g. metres
agg_sf <- mics6_children_sf %>% 
  group_by(clust = as.integer(HH1),
           urb = as_factor(HH6)) %>% 
  summarise(total = n(),
            cl = sum(total_cl),
            haz_work = sum(haz_work),
            out_of_school = sum(out_of_school),
            lowest_wq = sum(as_factor(windex5) == "Poorest")) %>% 
  st_transform(crs = epsg32632km)


agg_sf_urban <- agg_sf %>%
  filter(urb == "URBAN") %>% 
  st_buffer(2)

agg_sf_rural <- agg_sf %>%
  filter(urb == "RURAL") %>% 
  st_buffer(5)

agg_sf_buffer <- bind_rows(agg_sf_urban, agg_sf_rural)


# Covariates --------------------------------------------------------------

spat_covars_r <- rast("output/data/spatial_covariate_1km_raster.tif") %>% 
  project(epsg32632km) %>% 
  scale()

# Take average of covariates over displaced buffer radius
buffer_mean_covars_df <- extract(spat_covars_r, 
                                 agg_sf_buffer, 
                                 fun = mean, bind = T, weights = T, na.rm = T) %>% 
  as.data.frame() %>% 
  select(clust, pop_dens, school_pop, num_schools_within_2km, schools_per_pop, cropland_prop)

# Join covar averages
covar_sf <- left_join(agg_sf, buffer_mean_covars_df, by = "clust")


# Aggregated covariate raster for quicker computation
#spat_covars_r <- aggregate(spat_covars_r, 5)

# Spatial DF for prediction
pred_df <- as(raster::stack(spat_covars_r), "SpatialPointsDataFrame")

# Create new clust values for prediction
pred_df$clust <- as.integer(1:nrow(pred_df) + max(agg_sf$clust))

# Model setup -------------------------------------------------------------------

# Extract coordinates
coords <- st_coordinates(agg_sf)

# Create mesh
# Finer mesh for actual results
mesh <- inla.mesh.2d(loc = coords,
                     boundary = nga_boundary,
                     max.edge = c(50,75),
                     cutoff = 10,
                     max.n = c(48000, 16000),
                     crs = epsg32632km)

# Coarser mesh for quicker computation
# mesh <- inla.mesh.2d(loc = coords,
#                      boundary = nga_boundary,
#                      max.edge = c(.2,.7),
#                      cutoff = .2)

# Build SPDE model
# Set priors for range (t0, prob that range is less than t0)
# And sigma (s0, prob that sd is greater than s0)
spde_model <- inla.spde2.pcmatern(mesh = mesh, 
                                  alpha = 2, 
                                  prior.range = c(1000, 0.5),
                                  prior.sigma = c(10, 0.01))

# Cluster precision prior
pc_prec <- list(prior = "pcprec", param = c(1, 0.1))


# Specify all model components
# cmp <- ~ -1 +
#   lwq_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
#   oos_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
#   cl_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
#   haz_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
#   lwq_spat(geometry, model = spde_model) +
#   oos_spec(geometry, model = spde_model) +
#   cl_spec(geometry, model = spde_model) + 
#   haz_spec(geometry, model = spde_model) +
#   oos_log_pop_dens(log_pop_dens, model = "linear") +
#   cl_log_pop_dens(log_pop_dens, model = "linear") +
#   haz_log_pop_dens(log_pop_dens, model = "linear") +
#   oos_schools(log_schools_per_pop, model = "linear") +
#   cl_schools(log_schools_per_pop, model = "linear") +
#   haz_schools(log_schools_per_pop, model = "linear") +
#   oos_cropland(cropland_prop, model = "linear") +
#   cl_cropland(cropland_prop, model = "linear") +
#   haz_cropland(cropland_prop, model = "linear") +
#   oos_svc_log_pop_dens(geometry, weights = log_pop_dens, model = spde_model) +
#   cl_svc_log_pop_dens(geometry, weights = log_pop_dens, model = spde_model) +
#   haz_svc_log_pop_dens(geometry, weights = log_pop_dens, model = spde_model) +
#   oos_svc_schools(geometry, weights = log_schools_per_pop, model = spde_model) +
#   cl_svc_schools(geometry, weights = log_schools_per_pop, model = spde_model) +
#   haz_svc_schools(geometry, weights = log_schools_per_pop, model = spde_model) +
#   oos_svc_cropland(geometry, weights = cropland_prop, model = spde_model) +
#   cl_svc_cropland(geometry, weights = cropland_prop, model = spde_model) +
#   haz_svc_cropland(geometry, weights = cropland_prop, model = spde_model)

cmp <- ~ -1 +
  lwq_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  oos_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  cl_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  haz_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
  lwq_spat(geometry, model = spde_model) +
  oos_spec(geometry, model = spde_model) +
  cl_spec(geometry, model = spde_model) + 
  haz_spec(geometry, model = spde_model) +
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
  haz_svc_cropland(geometry, weights = cropland_prop, model = spde_model)


# Empty spatial model -----------------------------------------------------

# Set formulae
spat_fmla.lwq <- lowest_wq ~ lwq_clust + lwq_spat
spat_fmla.oos <- out_of_school ~ oos_clust + lwq_spat + oos_spec
spat_fmla.cl <- cl ~ cl_clust + lwq_spat + cl_spec
spat_fmla.haz <- haz_work ~ haz_clust + lwq_spat + haz_spec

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
saveRDS(spat_clust_fit, file = "output/models/final_models/spat_fit.rds")


# Predict empty model
spat_clust_pred <- predict(spat_clust_fit, pred_df,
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
                     ))

# Save prediction
saveRDS(spat_clust_pred, file = "output/models/final_models/spat_pred.rds")

# Model with covars -------------------------------------------------------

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
saveRDS(covar_clust_fit, file = "output/models/final_models/covar_fit.rds")

# Predict covar model
covar_clust_pred <- predict(covar_clust_fit, pred_df, 
                      ~list(
                        logit_lwq = lwq_clust + lwq_spat,
                        logit_oos = oos_clust + lwq_spat + oos_spec + oos_pop_dens + oos_schools,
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
                      num.threads = "4:1")

# Save prediction
saveRDS(covar_clust_pred, "output/models/final_models/covar_pred.rds")


# SVC covar model ---------------------------------------------------------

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

saveRDS(svc_clust_fit, file = "output/models/final_models/svc_fit.rds")


# Predict on raster
svc_clust_pred <- predict(svc_clust_fit, pred_df, 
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
                    num.threads = "4:1")

# Save prediction
saveRDS(svc_clust_pred, "output/models/final_models/svc_pred.rds")

# Predict SVC coeffs at a 5km grid resolution
svc_pred_df <- fm_pixels(mesh, mask = nga_boundary,
                         dims = round(c(nga_bbox$xmax - nga_bbox$xmin, nga_bbox$ymax - nga_bbox$ymin)/5))


svc_clust_coef_pred <- predict(svc_clust_fit, svc_pred_df,
                         ~list(oos_svc_pop_dens = oos_svc_pop_dens_eval(geometry),
                               oos_svc_schools = oos_svc_schools_eval(geometry),
                               oos_svc_cropland = oos_svc_cropland_eval(geometry),
                               
                               cl_svc_pop_dens = cl_svc_pop_dens_eval(geometry),
                               cl_svc_schools = cl_svc_schools_eval(geometry),
                               cl_svc_cropland = cl_svc_cropland_eval(geometry),
                               
                               haz_svc_pop_dens = haz_svc_pop_dens_eval(geometry),
                               haz_svc_schools = haz_svc_schools_eval(geometry),
                               haz_svc_cropland = haz_svc_cropland_eval(geometry))) 

# Save prediction
saveRDS(svc_clust_coef_pred, "output/models/final_models/svc_coef_pred.rds")




# Model with individual covars --------------------------------------------

covars <- c("sex", "age", "hh_size", "mother_ed", "hh_head_relig")

ed_levels <- c("None", "Primary", "Junior secondary", "Senior secondary",
               "Higher/tertiary")

# Remove NAs and clean variables
mics6_children_model_sf <- mics6_children_sf %>% 
  filter(!is.na(out_of_school), !is.na(total_cl), !is.na(haz_work), windex5 != 0) %>% 
  mutate(clust = as.integer(HH1),
         out_of_school = as.numeric(out_of_school),
         cl = as.numeric(total_cl),
         haz_work = as.numeric(haz_work),
         total_cl = as.numeric(total_cl),
         lowest_wq = windex5 == 1,
         sex = as_factor(HL4),
         age = case_when(HL6 == 98 | HL6 == 99 ~ NA, 
                         TRUE ~ as.numeric(HL6)),
         hh_size = as.numeric(HH48),
         mother_ed = forcats::fct_collapse(factor(as_factor(melevel), levels = ed_levels), 
                                           primary_secondary = c("Primary", "Junior secondary", "Senior secondary")),
         hh_head_relig = as.factor(case_when(HC1A == 1 ~ "Christianity",
                                             HC1A == 2 ~ "Islam",
                                             HC1A == 9 ~ NA,
                                             TRUE ~ "Other"))) %>% 
  select(clust, lowest_wq, out_of_school, cl, haz_work, all_of(covars)) %>% 
  # Atm just filtering out missing covars - may want to change this
  filter(!is.na(mother_ed), !is.na(hh_head_relig)) %>% 
  fastDummies::dummy_cols(remove_selected_columns = T) %>% 
  janitor::clean_names() %>% 
  as.data.frame() %>% 
  mutate(across(c("age", "hh_size"), scale)) %>% 
  st_as_sf()

# Remove reference categories and other columns not used for fixed effects
ref_levels <- c("sex_male", "mother_ed_none",
                "hh_head_relig_christianity", "clust", "out_of_school", "cl", "haz_work",
                "geometry", "lowest_wq")
covar_levels <- setdiff(names(mics6_children_model_sf),ref_levels)

# Extract coordinates
coords <- unique(st_coordinates(mics6_children_model_sf))

# Create mesh
# Finer mesh for actual results
# mesh <- inla.mesh.2d(loc = coords,
#                      boundary = nga_boundary,
#                      max.edge = c(.1,5),
#                      cutoff = .05)

#Coarser mesh for quicker computation
mesh <- inla.mesh.2d(loc = coords,
                     boundary = nga_boundary,
                     max.edge = c(.2,.7),
                     cutoff = .2)

# Build SPDE model
spde_model <- inla.spde2.matern(mesh = mesh, alpha = 2, constr = TRUE)
spde_model$mesh$crs <- 4326

# Specify all model components
cmp <- formula( paste0(
  "~ -1 + 
  lwq_spat(geometry, model = spde_model) +
  oos_spec(geometry, model = spde_model) +
  cl_spec(geometry, model = spde_model) + 
  haz_spec(geometry, model = spde_model) +
  lwq_cluster(clust, model = 'iid') +
  oos_cluster(clust, model = 'iid') +
  cl_cluster(clust, model = 'iid') +
  haz_cluster(clust, model = 'iid') +
  oos_fixed(~", paste0(covar_levels, collapse = " + "), ", model = 'fixed') +
  cl_fixed(~", paste0(covar_levels, collapse = " + "), ", model = 'fixed') +
  haz_fixed(~", paste0(covar_levels, collapse = " + "), ", model = 'fixed')"))



# Set formulae
ind_fmla.lwq <- lowest_wq ~ lwq_cluster + lwq_spat
ind_fmla.oos <- paste0("out_of_school ~ lwq_spat + oos_spec + oos_cluster + oos_fixed")
ind_fmla.cl <- paste0("cl ~ lwq_spat + cl_spec + cl_cluster + cl_fixed")
ind_fmla.haz <- paste0("haz_work ~ lwq_spat + haz_spec + haz_cluster + haz_fixed")

# Create likelihoods
ind_lik_lwq <- like(family = "binomial",
                    formula = formula(ind_fmla.lwq),
                    Ntrials = agg_sf$total,
                    data = agg_sf
)

ind_lik_oos <- like(family = "binomial",
                    formula = formula(ind_fmla.oos),
                    Ntrials = 1,
                    data = mics6_children_model_sf
)

ind_lik_cl <- like(family = "binomial",
                   formula = formula(ind_fmla.cl),
                   Ntrials = 1,
                   data = mics6_children_model_sf
)

ind_lik_haz <- like(family = "binomial",
                    formula = formula(ind_fmla.haz),
                    Ntrials = 1,
                    data = mics6_children_model_sf
)

# Fit model with individual-level covariates
ind_fit <- bru(cmp, ind_lik_lwq, ind_lik_oos, ind_lik_cl, ind_lik_haz,
               options = list(
                 control.compute = list(waic = TRUE, cpo = FALSE),
                 control.inla = list(
                   int.strategy = "eb"
                 ),
                 verbose = TRUE,
                 bru_verbose = 1
               ))
saveRDS(ind_fit, "output/models/lwq_ind_fit.rds")

# Predict ind model
ind_pred <- predict(ind_fit, as(raster::raster(spat_covars_r), "SpatialPointsDataFrame"), 
                    ~list(
                      lwq_spat = lwq_spat,
                      oos_spat = lwq_spat + oos_spec,
                      cl_spat = lwq_spat + cl_spec,
                      haz_spat = lwq_spat + haz_spec,
                      oos_spec = oos_spec,
                      cl_spec = cl_spec,
                      haz_spec = haz_spec
                    ),
                    num.threads = "4:1")

saveRDS(ind_pred, "output/models/lwq_ind_pred.rds")




t_cmp <- formula( paste0(
  "~ -1 +
  lwq_spat(geometry, model = spde_model) +
  oos_spec(geometry, model = spde_model) +
  cl_spec(geometry, model = spde_model) + 
  haz_spec(geometry, model = spde_model) +
  lwq_cluster(clust, model = 'iid') +
  oos_cluster(clust, model = 'iid') +
  cl_cluster(clust, model = 'iid') +
  haz_cluster(clust, model = 'iid') +",
  paste0(
    do.call(paste0, expand.grid(c("oos", "cl", "haz"), "_", covar_levels)),
    "(mics6_children_model_sf$", 
    rep(covar_levels, each =3), 
    ", model = 'linear')",
    collapse = "+")
)
)


# Set formulae
t_ind_fmla.lwq <- lowest_wq ~ lwq_cluster + lwq_spat
t_ind_fmla.oos <- paste0("out_of_school ~  lwq_spat + oos_spec + oos_cluster + ", paste0("oos_", covar_levels, collapse = " + "))
t_ind_fmla.cl <- paste0("cl ~ lwq_spat + cl_spec + cl_cluster + ", paste0("cl_", covar_levels, collapse = " + "))
t_ind_fmla.haz <- paste0("haz_work ~ lwq_spat + haz_spec + haz_cluster + ", paste0("haz_", covar_levels, collapse = " + "))

# Create likelihoods
t_ind_lik_lwq <- like(family = "binomial",
                      formula = formula(t_ind_fmla.lwq),
                      Ntrials = agg_sf$total,
                      data = agg_sf
)

t_ind_lik_oos <- like(family = "logistic",
                      formula = formula(t_ind_fmla.oos),
                      data = mics6_children_model_sf
)

t_ind_lik_cl <- like(family = "logistic",
                     formula = formula(t_ind_fmla.cl),
                     data = mics6_children_model_sf
)

t_ind_lik_haz <- like(family = "logistic",
                      formula = formula(t_ind_fmla.haz),
                      data = mics6_children_model_sf
)

# Fit model with individual-level covariates
t_ind_fit <- bru(t_cmp, t_ind_lik_lwq, t_ind_lik_oos, t_ind_lik_cl, t_ind_lik_haz,
                 options = list(
                   control.compute = list(waic = TRUE, cpo = FALSE),
                   control.inla = list(
                     int.strategy = "eb"
                   ),
                   verbose = TRUE,
                   bru_verbose = 1
                 ))



saveRDS(t_ind_fit, "output/models/t_ind_fit.rds")







