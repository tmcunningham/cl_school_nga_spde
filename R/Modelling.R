library(haven) # For reading SPSS
library(dplyr) # For wrangling
library(INLA) # For modelling
library(sf) # for spatial manipulation
library(ggplot2) # For plotting
library(stars) # For dealing with raster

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

# Read in Nigeria boundary data
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_union() %>% 
  st_geometry() 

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


# Non-spatial model -------------------------------------------------------

ed_levels <- c("None", "Primary", "Junior secondary", "Senior secondary",
               "Higher/tertiary")

# Remove NAs and clean variables
mics6_children_non_spat <- mics6_children %>% 
  filter(!is.na(total_cl)) %>% 
  mutate(total_cl = as.numeric(total_cl),
         sex = as_factor(HL4),
         age = case_when(HL6 == 98 | HL6 == 99 ~ NA, 
                         TRUE ~ as.numeric(HL6)),
         wscore_clean = as.numeric(wscore),
         hh_size = as.numeric(HH48),
         melevel_clean = case_when(melevel != 9 ~ as_factor(melevel),
                                   HL12 == 2 | HL13 == 2 ~ "Biological mother not in the household") %>% 
           factor(levels = c("Biological mother not in the household", ed_levels)),
         felevel_clean = factor(case_when(felevel != 9 ~ as_factor(felevel),
                                          felevel == 9 ~NA),
                                levels = c("Biological father not in the household", ed_levels)),
         hh_head_relig = case_when(HC1A == 1 ~ "Christianity",
                                   HC1A == 2 ~ "Islam",
                                   HC1A == 9 ~ NA,
                                   TRUE ~ "Other"))

# Set fixed model indep vars
fixed_vars <- c("sex", 
                "age",
                "wscore_clean",
                "hh_size",
                "melevel_clean",
                "felevel_clean",
                "hh_head_relig")

fmla <- formula(paste("total_cl ~ 1 +",
                      paste(fixed_vars,collapse = " + "),
                      " + f(HH1)"))

# Select only relevant vars
mics6_model_data <- mics6_children_non_spat %>% 
  select(all_of(c("total_cl","HH1",fixed_vars)))

m <- inla(fmla,
          data = mics6_model_data,
          family = "binomial",
          Ntrials = 1,
          control.compute = list(dic = TRUE, 
                                 return.marginals.predictor = TRUE))

summary(m)

mics6_sf %>%
  right_join(m$summary.random$HH1, by = c("HH1" = "ID")) %>% 
  ggplot() +
  geom_sf(aes(colour = mean)) +
  scale_colour_viridis_c()




# Spatial univariate model -----------------------------------------------------------

# Join child data to sf, filter out NAs in response
mics6_children_sf <- mics6_sf %>%
  right_join(filter(mics6_children, !is.na(total_cl)), 
             by = "HH1", multiple = "all")

# Sf object with aggregated cluster level CL and school attendance
agg_sf <- mics6_children_sf %>% 
  group_by(HH1) %>% 
  summarise(total = n(),
            cl = sum(total_cl),
            school = sum(current_school))

# Extract coordinates
coords <- st_coordinates(agg_sf)

# Get domain of Nigeria boundary
nga_domain <- nga_boundary %>% 
  as("Spatial") %>% 
  inla.sp2segment()

# Create mesh
mesh <- inla.mesh.2d(loc = coords,
                     boundary = nga_domain,
                     max.edge = c(.5,2),
                     cutoff = .2)

plot(mesh)
points(coords, col = "red", cex = .5)

# Number of vertices
nv <- mesh$n

# Build SPDE model
spde <- inla.spde2.matern(mesh = mesh, alpha = 2, constr = TRUE)

# Create index
index <- inla.spde.make.index("s", spde$n.spde)

# Build projector matrix
A <- inla.spde.make.A(mesh = mesh, loc = coords)

# Stack elements
stack <- inla.stack(tag = "est", 
                    data = list(y = agg_sf$cl, numtrials = agg_sf$total),
                    A = list(1, A),
                    effects = list(data.frame(b0 = rep(1, 1755)), s = index))

# Model formula
fmla <- y ~ 0 + b0 + f(s, model = spde)

# Fit model
m <- inla(fmla, family = "binomial", Ntrials = numtrials,
          control.family = list(link = "logit"),
          data = inla.stack.data(stack),
          control.predictor = list(compute = TRUE, link = 1, A = inla.stack.A(stack)))

# Prediction ---------------------------------------------------------

library(raster)

r <- raster::raster(extent(as(st_union(nga_boundary), "Spatial")), 
                    nrows = 72, ncols = 94)

dp <- raster::rasterToPoints(r)
coop <- dp[, c("x", "y")]
Ap <- inla.spde.make.A(mesh = mesh, loc = coop)

#stack for prediction stk.p
stack_pred <- inla.stack(tag = "pred",
                         data = list(y = NA, numtrials = NA),
                         A = list(1, Ap),
                         effects = list(data.frame(b0 = rep(1,72*94)), s = index))

#stk.full has stk.e and stk.p
stack_full <- inla.stack(stack, stack_pred)

# Fit model
m_pred <- inla(fmla, family = "binomial", Ntrials = numtrials,
               control.family = list(link = "logit"),
               data = inla.stack.data(stack_full),
               control.predictor = list(compute = TRUE, link = 1, A = inla.stack.A(stack_full)))

pred_index <- inla.stack.index(stack = stack_full, tag = "pred")$data

prev_mean <- m_pred$summary.fitted.values[pred_index, "mean"]
prev_ll <- m_pred$summary.fitted.values[pred_index, "0.025quant"]
prev_ul <- m_pred$summary.fitted.values[pred_index, "0.975quant"]

# Turn into raster
r_prev_mean <- rasterize(x = coop, y = r, field = prev_mean, fun = mean)
r_prev_mean_crop <- crop(r_prev_mean, as(nga_boundary, "Spatial"))
r_prev_mean_mask <- mask(r_prev_mean_crop, as(nga_boundary, "Spatial"))
prev_mean_df <- as.data.frame(r_mask, xy = TRUE) %>% 
  na.omit()

r_prev_ll <- rasterize(x = coop, y = r, field = prev_ll, fun = mean)
r_prev_ll_crop <- crop(r_prev_ll, as(nga_boundary, "Spatial"))
r_prev_ll_mask <- mask(r_prev_ll_crop, as(nga_boundary, "Spatial"))
prev_ll_df <- as.data.frame(r_prev_ll_mask, xy = TRUE) %>% 
  na.omit()

r_prev_ul <- rasterize(x = coop, y = r, field = prev_ul, fun = mean)
r_prev_ul_crop <- crop(r_prev_ul, as(nga_boundary, "Spatial"))
r_prev_ul_mask <- mask(r_prev_ul_crop, as(nga_boundary, "Spatial"))
prev_ul_df <- as.data.frame(r_prev_ul_mask, xy = TRUE) %>% 
  na.omit()

ggplot(agg_sf) +
  geom_sf(aes(colour = cl/total), alpha = .7) +
  geom_sf(data = nga_boundary, fill = NA) +
  labs(colour = "Child labour\nprevalence") +
  scale_color_viridis_c() +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank())

ggsave("cluster_cl.png")


ggplot(prev_mean_df) +
  geom_tile(aes(x = x, y = y, fill = layer), alpha = .9) +
  geom_sf(data = nga_boundary, fill = NA) +
  scale_fill_viridis_c() +
  labs(fill = "Mean\nchild labour\nprevalence\nprediction") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank())

ggsave("cl_basic_pred.png")

ggplot(prev_ll_df) +
  geom_tile(aes(x = x, y = y, fill = layer), alpha = .9) +
  geom_sf(data = nga_boundary, fill = NA) +
  scale_fill_viridis_c()

ggplot(prev_ul_df) +
  geom_tile(aes(x = x, y = y, fill = layer), alpha = .9) +
  geom_sf(data = nga_boundary, fill = NA) +
  scale_fill_viridis_c()



# Bivariate model ---------------------------------------------------------

# Join child data to sf, filter NAs in responses
mics6_children_sf <- mics6_sf %>%
  right_join(filter(mics6_children, !is.na(total_cl), !is.na(school)), 
             by = "HH1", multiple = "all")

# Sf object with aggregated cluster level CL and school attendance
agg_sf <- mics6_children_sf %>% 
  group_by(HH1) %>% 
  summarise(total = n(),
            cl = sum(total_cl),
            school = sum(current_school))

# Extract coordinates
coords <- st_coordinates(agg_sf)

# Get domain of Nigeria boundary
nga_domain <- nga_boundary %>% 
  as("Spatial") %>% 
  inla.sp2segment()

# Create mesh
mesh <- inla.mesh.2d(loc = coords,
                     boundary = nga_domain,
                     max.edge = c(.5,2),
                     cutoff = .2)

plot(mesh)
points(coords, col = "red", cex = .5)

# Number of vertices
nv <- mesh$n

# Build SPDE model
spde <- inla.spde2.matern(mesh = mesh, alpha = 2, constr = TRUE)

# Create index
index <- inla.spde.make.index("s", spde$n.spde)

# Build projector matrix
A <- inla.spde.make.A(mesh = mesh, loc = coords)

# Build stack for child labour
stack_cl <- inla.stack(
  tag = "cl_est",
  data = list(y = cbind(agg_sf$cl, NA), numtrials = agg_sf$total),
  A = list(1, A),
  effects = list(data.frame(intercept_cl = rep(1, nrow(agg_sf))),
                 spatial_cl = index$s)
)

# Build stack for school attendance
# Includes additional spatial effect which is a copy of the school effect
stack_school <- inla.stack(
  tag = "school_est",
  data = list(y = cbind(NA, agg_sf$school), numtrials = agg_sf$total),
  A = list(1, A, A),
  effects = list(data.frame(intercept_school = rep(1, nrow(agg_sf))),
                 spatial_school = index$s, base_copy_school = 1:nv)
)

# Generate grid for prediction
cell_size <- 0.1

pred_grid <- st_make_grid(nga_boundary, cellsize = cell_size, what = "centers") %>% 
  st_intersection(nga_boundary) %>% 
  st_sf() %>%
  mutate(id = 1:nrow(.))

pred_grid_coords <- st_coordinates(pred_grid)

# Create matrix for prediction data based on grid
A_pr <- inla.spde.make.A(mesh = mesh, loc = pred_grid_coords)

# Check to see if matrix is valid (i.e. if all points inside boundary)
# sum(rowSums(A_pr) == 0)

# Create y for prediction
y_pr <- matrix(NA, nrow = nrow(pred_grid_coords), ncol = 2)
numtrials_pr <- rep(NA, nrow(pred_grid_coords))

# Build stack for predicting CL
stack_cl_pr <- inla.stack(
  tag = "cl_pred",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(1, A_pr),
  effects = list(data.frame(intercept_cl = rep(1, nrow(pred_grid_coords))),
                 spatial_cl = index$s)
)

# Build stack for predicting school attendance
stack_school_pr <- inla.stack(
  tag = "school_pred",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(1, A_pr, A_pr),
  effects = list(data.frame(intercept_school = rep(1, nrow(pred_grid_coords))),
                 spatial_school = index$s, base_copy_school = 1:nv)
)

# Build stack for shared spatial effect
stack_shared <- inla.stack(
  tag = "shared",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(A_pr),
  effects = list(spatial_cl = index$s)
)

# Build stack for specific school attendance spatial effect
stack_school_spec <- inla.stack(
  tag = "school_specific",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(A_pr),
  effects = list(spatial_school = index$s)
)

# Join all stacks together
stack_full <- inla.stack(
  stack_cl, stack_school,
  stack_cl_pr, stack_school_pr,
  stack_shared, stack_school_spec
)

# Define the formula
fmla <- y ~ -1 + intercept_school + intercept_cl + 
  f(spatial_cl, model = spde) + 
  f(spatial_school, model = spde) + 
  f(base_copy_school, copy = "spatial_cl", fixed = TRUE)

# Run the model
res <- inla(
  formula = fmla,
  data = inla.stack.data(stack_full, spde = spde),
  family = rep("binomial", 2), 
  Ntrials = rep(numtrials, 2),
  control.family = list(list(link = "logit"), list(link = "logit")),
  control.predictor = list(A = inla.stack.A(stack_full), compute = TRUE),
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, mlik = TRUE, po =TRUE)
)

results_grid <- as.data.frame(pred_grid_coords)

# Predictions for CL
cl_idx <- inla.stack.index(stack_full, "cl_pred")$data
pred_grid$cl_pred <- res$summary.fitted.values[cl_idx, "mean"]

# Predictions for school attendance
school_idx <- inla.stack.index(stack_full, "school_pred")$data
pred_grid$school_pred <- res$summary.fitted.values[school_idx, "mean"]

# Map of shared spatial effect
shared_idx <- inla.stack.index(stack_full, "shared")$data
pred_grid$shared <- res$summary.fitted.values[shared_idx, "mean"]

# Map of school-specific spatial effect
spec_idx <- inla.stack.index(stack_full, "school_specific")$data
pred_grid$school_specific <- res$summary.fitted.values[spec_idx, "mean"]

# Convert to raster
rast_template <- st_as_stars(nga_boundary, dx = cell_size, dy = cell_size)

pred_raster <- st_rasterize(pred_grid, template = rast_template)

pred_raster[rast_template == 0] <- NA

ggplot() +
  geom_stars(data = pred_raster, aes(fill = shared)) +
  scale_fill_continuous(na.value = "transparent")

ggplot() +
  geom_stars(data = pred_raster, aes(fill = school_specific)) +
  scale_fill_continuous(na.value = "transparent")



# Three variable model ---------------------------------------------------------

# Join child data to sf and drop NAs in outcomes
mics6_children_sf <- mics6_sf %>%
  right_join(filter(mics6_children, !is.na(total_cl), !is.na(out_of_school), !is.na(haz_work)), 
             by = "HH1", multiple = "all")

# Sf object with aggregated cluster level CL and school attendance
agg_sf <- mics6_children_sf %>% 
  group_by(HH1) %>% 
  summarise(total = n(),
            cl = sum(total_cl),
            haz_work = sum(haz_work),
            out_of_school = sum(out_of_school))

as.data.frame(agg_sf) %>% 
  select(cl, haz_work, out_of_school) %>% 
  mutate(out_of_school = out_of_school) %>% 
  GGally::ggpairs(lower = list(continuous = GGally::wrap("points", alpha = 0.05)))


# Extract coordinates
coords <- st_coordinates(agg_sf)

# Get domain of Nigeria boundary
nga_domain <- nga_boundary %>% 
  as("Spatial") %>% 
  inla.sp2segment()

# Create mesh
# Fine mesh
mesh <- inla.mesh.2d(loc = coords,
                     boundary = nga_domain,
                     max.edge = c(.1,5),
                     cutoff = .01)

# Coarse mesh
# mesh <- inla.mesh.2d(loc = coords,
#                      boundary = nga_domain,
#                      max.edge = c(.5,2),
#                      cutoff = .2)

plot(mesh)
points(coords, col = "red", cex = .5)

# Number of vertices
nv <- mesh$n

# Build SPDE model
spde <- inla.spde2.matern(mesh = mesh, alpha = 2, constr = TRUE)

# Create index
index <- inla.spde.make.index("s", spde$n.spde)

# Build projector matrix
A <- inla.spde.make.A(mesh = mesh, loc = coords)

# Build stack for out of school
stack_school <- inla.stack(
  tag = "school_est",
  data = list(y = cbind(agg_sf$out_of_school, NA, NA), numtrials = agg_sf$total),
  A = list(1, A),
  effects = list(data.frame(intercept_school = rep(1, nrow(agg_sf))),
                 spatial_school = index$s)
)

# Build stack for child labour
# Includes additional spatial effect which is a copy of the out of school effect
stack_cl <- inla.stack(
  tag = "cl_est",
  data = list(y = cbind(NA, agg_sf$cl, NA), numtrials = agg_sf$total),
  A = list(1, A, A),
  effects = list(data.frame(intercept_cl = rep(1, nrow(agg_sf))),
                 spatial_cl = index$s, spatial_cl_school = 1:nv)
)

# Build stack for hazardous work
# Includes two additional spatial effects shared with other vars
stack_haz <- inla.stack(
  tag = "haz_est",
  data = list(y = cbind(NA, NA, agg_sf$haz_work), numtrials = agg_sf$total),
  A = list(1, A, A, A),
  effects = list(data.frame(intercept_haz = rep(1, nrow(agg_sf))),
                 spatial_haz = index$s, spatial_haz_cl_school = 1:nv, 
                 spatial_haz_cl = 1:nv)
)


# Generate grid for prediction
cell_size <- 0.1

pred_grid <- st_make_grid(nga_boundary, cellsize = cell_size, what = "centers") %>% 
  st_intersection(nga_boundary) %>% 
  st_sf() %>%
  mutate(id = 1:nrow(.))

pred_grid_coords <- st_coordinates(pred_grid)

# Create matrix for prediction data based on grid
A_pr <- inla.spde.make.A(mesh = mesh, loc = pred_grid_coords)

# Check to see if matrix is valid (i.e. if all points inside boundary)
# sum(rowSums(A_pr) == 0)

# Create y for prediction
y_pr <- matrix(NA, nrow = nrow(pred_grid_coords), ncol = 3)
numtrials_pr <- rep(NA, nrow(pred_grid_coords))

# Build stack for predicting school attendance
stack_school_pr <- inla.stack(
  tag = "school_pred",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(1, A_pr),
  effects = list(data.frame(intercept_school = rep(1, nrow(pred_grid_coords))),
                 spatial_school = index$s)
)

# Build stack for predicting CL
stack_cl_pr <- inla.stack(
  tag = "cl_pred",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(1, A_pr, A_pr),
  effects = list(data.frame(intercept_cl = rep(1, nrow(pred_grid_coords))),
                 spatial_cl = index$s, spatial_cl_school = 1:nv)
)

# Build stack for predicting hazardous work
stack_haz_pr <- inla.stack(
  tag = "haz_pred",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(1, A_pr, A_pr, A_pr),
  effects = list(data.frame(intercept_haz = rep(1, nrow(pred_grid_coords))),
                 spatial_haz = index$s, spatial_haz_cl_school = 1:nv,
                 spatial_haz_cl = 1:nv)
)

# Build stack for shared spatial effect
stack_shared <- inla.stack(
  tag = "shared",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(A_pr),
  effects = list(spatial_school = index$s)
)

# Build stack for shared spatial effect between CL and hazardous work
stack_shared_cl_haz <- inla.stack(
  tag = "shared_cl_haz",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(A_pr),
  effects = list(spatial_cl = index$s)
)

# Build stack for specific hazardous work spatial effect
stack_haz_spec <- inla.stack(
  tag = "haz_specific",
  data = list(y = y_pr, numtrials = numtrials_pr),
  A = list(A_pr),
  effects = list(spatial_haz = index$s)
)

# Join all stacks together
stack_full <- inla.stack(
  stack_school, stack_cl, stack_haz,
  stack_school_pr, stack_cl_pr, stack_haz_pr,
  stack_shared, stack_shared_cl_haz, stack_haz_spec
)

# Define the formula
fmla <- y ~ -1 + intercept_school + intercept_cl + intercept_haz +
  f(spatial_school, model = spde) + 
  f(spatial_cl, model = spde) + 
  f(spatial_haz, model = spde) + 
  f(spatial_cl_school, copy = "spatial_school", fixed = TRUE) + 
  f(spatial_haz_cl, copy = "spatial_cl", fixed = TRUE) + 
  f(spatial_haz_cl_school, copy = "spatial_school", fixed = TRUE)


# Run the model
res <- inla(
  formula = fmla,
  data = inla.stack.data(stack_full, spde = spde),
  family = rep("binomial", 3), 
  Ntrials = rep(numtrials, 3),
  control.family = list(list(link = "logit"), list(link = "logit"), list(link = "logit")),
  control.predictor = list(A = inla.stack.A(stack_full), compute = TRUE),
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, mlik = TRUE, po =TRUE)
)

results_grid <- as.data.frame(pred_grid_coords)

# Predictions for out of school
school_idx <- inla.stack.index(stack_full, "school_pred")$data
pred_grid$school_pred_logit <- res$summary.fitted.values[school_idx, "mean"]
pred_grid$school_pred_sd <- res$summary.fitted.values[school_idx, "sd"]

# Predictions for CL
cl_idx <- inla.stack.index(stack_full, "cl_pred")$data
pred_grid$cl_pred_logit <- res$summary.fitted.values[cl_idx, "mean"]
pred_grid$cl_pred_sd <- res$summary.fitted.values[cl_idx, "sd"]

# Predictions for hazardous work
haz_idx <- inla.stack.index(stack_full, "haz_pred")$data
pred_grid$haz_pred_logit <- res$summary.fitted.values[haz_idx, "mean"]
pred_grid$haz_pred_sd <- res$summary.fitted.values[haz_idx, "sd"]

# Map of shared spatial effect
shared_idx <- inla.stack.index(stack_full, "shared")$data
pred_grid$shared <- res$summary.fitted.values[shared_idx, "mean"]

# Map of shared CL/hazardous work spatial effect
shared_cl_haz_idx <- inla.stack.index(stack_full, "shared_cl_haz")$data
pred_grid$shared_cl_haz <- res$summary.fitted.values[shared_cl_haz_idx, "mean"]

# Map of hazardous work-specific spatial effect
haz_spec_idx <- inla.stack.index(stack_full, "haz_specific")$data
pred_grid$haz_specific <- res$summary.fitted.values[haz_spec_idx, "mean"]

# Convert to raster
rast_template <- st_as_stars(nga_boundary, dx = cell_size, dy = cell_size)

pred_raster <- st_rasterize(pred_grid, template = rast_template)

pred_raster[rast_template == 0] <- NA

# Plot spatial effects
shared_spat_plot <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = shared)) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(fill = "Shared\nspatial\neffect") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

cl_haz_spat_plot <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = shared_cl_haz)) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(fill = "CL and haz\nspatial\neffect") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

haz_spat_plot <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = haz_specific)) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(fill = "Haz specific\nspatial\neffect") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

spat_eff_plots <- gridExtra::grid.arrange(shared_spat_plot, cl_haz_spat_plot, haz_spat_plot, nrow = 1)

ggsave("output/plots/model_results/trivariate_model/spatial_effects.png", spat_eff_plots, width = 250, units = "mm", height = 70)


# Plot predictions
oos_pred <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = exp(school_pred_logit)/(1+exp(school_pred_logit)))) +
  scale_fill_viridis_c(na.value = "transparent", limits = c(0, 1)) +
  labs(fill = "Predicted\nOOS risk") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

ggsave("output/plots/model_results/trivariate_model/out_of_school_pred.png", oos_pred)

cl_pred <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = exp(cl_pred_logit)/(1+exp(cl_pred_logit)))) +
  scale_fill_viridis_c(na.value = "transparent", limits = c(0, 1)) +
  labs(fill = "Predicted\nCL risk") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

ggsave("output/plots/model_results/trivariate_model/child_labour_pred.png", cl_pred)

haz_pred <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = exp(haz_pred_logit)/(1+exp(haz_pred_logit)))) +
  scale_fill_viridis_c(na.value = "transparent", limits = c(0, 1)) +
  labs(fill = "Predicted\nhazardous\nwork risk") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

ggsave("output/plots/trivariate_model/hazardous_work_pred.png", haz_pred)

mean_pred_plots <- gridExtra::grid.arrange(oos_pred, cl_pred, haz_pred, nrow = 1)

ggsave("output/plots/trivariate_model/mean_all_preds.png", mean_pred_plots, width = 250, units = "mm", height = 70)

# Plot prediction SDs
oos_pred_sd <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = school_pred_sd)) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(fill = "Predicted\nOOS risk\nSD") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

cl_pred_sd <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = cl_pred_sd)) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(fill = "Predicted\nCL risk\nSD") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

haz_pred_sd <- ggplot() +
  geom_stars(data = pred_raster, aes(fill = haz_pred_sd)) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(fill = "Predicted\nhazardous\nwork risk\nSD") +
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

sd_pred_plots <- gridExtra::grid.arrange(oos_pred_sd, cl_pred_sd, haz_pred_sd, nrow = 1)

ggsave("output/plots/trivariate_model/sd_all_preds.png", sd_pred_plots, width = 250, units = "mm", height = 70)


# Spatial covariates model ------------------------------------------------

# Join child data to sf and drop NAs in outcomes
mics6_children_sf <- mics6_sf %>%
  right_join(filter(mics6_children, !is.na(total_cl), !is.na(out_of_school), !is.na(haz_work)), 
             by = "HH1", multiple = "all")

# Sf object with aggregated cluster level CL and school attendance
agg_sf <- mics6_children_sf %>% 
  group_by(HH1) %>% 
  summarise(total = n(),
            cl = sum(total_cl),
            haz_work = sum(haz_work),
            out_of_school = sum(out_of_school))

# Read in WorldPop population density 2020 raster
wp_pd_r <- read_stars("data/worldpop_nga/nga_pd_2020_1km.tif") %>% 
  setNames("pop_dens")

ggplot() +
  geom_stars(data = wp_pd_r, aes(fill = pop_dens)) +
  geom_sf(data = agg_sf) +
  geom_sf(data = nga_boundary, fill = NA)

# Spatial join pd data with MICS  
agg_sf_pd <- wp_pd_r %>% 
  st_join(agg_sf, what = "inner")

ggplot() +
  geom_sf(data = agg_sf_pd, aes(color = log(pop_dens))) +
  scale_color_viridis_c()

ggplot(agg_sf_pd) +
  geom_point(aes(x = log(pop_dens), y = out_of_school / total))

agg_sf_schools <- rast_schools %>% 
  st_join(agg_sf, what = "inner")

agg_sf_schools %>% 
  as.data.frame() %>% 
  ggplot(aes(x = log(schools_per_pop), y = out_of_school/total)) +
  geom_point()



