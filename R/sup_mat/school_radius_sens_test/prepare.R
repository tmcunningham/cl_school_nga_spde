source("R/csf/config.R")

library(haven) # For reading SPSS
library(dplyr) # For wrangling
library(INLA) # For modelling
library(sf) # for spatial manipulation
library(terra) # For dealing with raster
library(inlabru)

DERIVED_DIR <- "output/data/csf/school_radius_sens_test"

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
  st_transform(CRS_MODEL) %>%
  st_geometry() %>% 
  st_union() %>% 
  nngeo::st_remove_holes()

nga_bbox <- st_bbox(nga_boundary)

# Read in Nigeria zones boundaries (for plotting)
nga_gpz_all <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries2.shp") %>%
  st_transform(CRS_MODEL)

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
# Transform CRS to be flat - need to get distance measure in e.g. km
agg_sf <- mics6_children_sf %>% 
  group_by(clust = as.integer(HH1),
           urb = as_factor(HH6)) %>% 
  summarise(total = n(),
            cl = sum(total_cl),
            haz_work = sum(haz_work),
            out_of_school = sum(out_of_school),
            lowest_wq = sum(as_factor(windex5) == "Poorest")) %>% 
  st_transform(crs = CRS_MODEL)

# Covariates --------------------------------------------------------------

agg_sf_urban <- agg_sf %>%
  filter(urb == "URBAN") %>% 
  st_buffer(2)

agg_sf_rural <- agg_sf %>%
  filter(urb == "RURAL") %>% 
  st_buffer(5)

agg_sf_buffer <- bind_rows(agg_sf_urban, agg_sf_rural)

for (r in c(1, 4, 8)){
  covar_filename <- paste0("output/data/spatial_covariate_1km_raster_school_radius_", r, "km.tif")
  
  spat_covars_r <- rast(covar_filename) %>% 
    project(CRS_MODEL) %>% 
    scale()
  
  # Take average of covariates over displaced buffer radius
  buffer_mean_covars_df <- extract(spat_covars_r, 
                                   agg_sf_buffer, 
                                   fun = mean, bind = T, weights = T, na.rm = T) %>% 
    as.data.frame() %>% 
    select(clust, pop_dens, school_pop, num_schools_within_r, schools_per_pop, cropland_prop)
  
  # Join covar averages
  covar_sf <- left_join(agg_sf, buffer_mean_covars_df, by = "clust")
  
  model_data_filename <- paste0("model_data_school_radius_", r, "km.rds")
  
  saveRDS(covar_sf, file.path(DERIVED_DIR, model_data_filename))
  
  # Spatial DF for prediction
  pred_df <- as(raster::stack(spat_covars_r), "SpatialPointsDataFrame")
  
  # Create new clust values for prediction
  pred_df$clust <- as.integer(1:nrow(pred_df) + max(agg_sf$clust))
  
  # Convert to sf
  pred_sf <- st_as_sf(pred_df)
  
  pred_sf_filename <- paste0("prediction_grid_1km_school_radius_", r, "km.rds")
  
  saveRDS(pred_sf, file.path(DERIVED_DIR, pred_sf_filename))
  
  
}


# Mesh --------------------------------------------------------------------

# Extract coordinates
coords <- st_coordinates(agg_sf)

# Create mesh
# Finer mesh for actual results
mesh <- inla.mesh.2d(loc = coords,
                     boundary = nga_boundary,
                     max.edge = c(50,75),
                     cutoff = 10,
                     max.n = c(48000, 16000),
                     crs = CRS_MODEL)

# Predict SVC coeffs at a 5km grid resolution
svc_pred_sf <- fm_pixels(mesh, mask = nga_boundary,
                         dims = round(c(nga_bbox$xmax - nga_bbox$xmin, nga_bbox$ymax - nga_bbox$ymin)/5))

# Save R objects for use in models
saveRDS(mesh, file.path(DERIVED_DIR, "mesh.rds"))
saveRDS(nga_boundary, file.path(DERIVED_DIR, "nigeria_boundary.rds"))
saveRDS(svc_pred_sf, file.path(DERIVED_DIR, "prediction_grid_5km.rds"))
saveRDS(nga_gpz_all, file.path(DERIVED_DIR, "nigeria_gpz.rds"))
