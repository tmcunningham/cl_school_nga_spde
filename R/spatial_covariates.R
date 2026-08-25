library(sf)
library(stars)
library(dplyr)
library(ggplot2)
library(spatstat)
library(units)
library(terra)

# Define CRS based on https://epsg.io/32632 but with units set to be km
epsg32632km <- "+proj=utm +zone=32 +datum=WGS84 +units=km +no_defs +type=crs"

# Read in Nigeria boundary data
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_union() %>% 
  st_geometry()

# Population density ------------------------------------------------------

# Read in WorldPop population density 2020 raster
wp_pop_dens <- rast("data/worldpop_nga/nga_pd_2020_1km.tif") %>% 
  setNames("pop_dens")

# School locations --------------------------------------------------------

# Read in school location data
school_loc_sf <- read.csv("output/data/gigamaps_schools/all_nga_school_locations.csv") %>% 
  st_as_sf(coords = c("longitude", "latitude"),
           crs = 4326)

# Create buffer and translate it (quicker than creating buffer of all points)
# Need to project onto flat CRS
school_loc_proj <- st_transform(school_loc_sf, epsg32632km)

school_pts <- st_coordinates(school_loc_proj)

circle <- st_buffer(st_point(cbind(0,0)), 2)

buffers_list <- replicate(nrow(school_pts), circle, simplify = FALSE)

for (i in seq_len(nrow(school_pts))) {
  buffers_list[[i]] <- buffers_list[[i]] + school_pts[i, ]
}

school_buffers <- st_sfc(buffers_list, crs = epsg32632km) %>% 
  st_transform(4326)

st_write(school_buffers, "output/data/schools_2km_buffer.gpkg", append = F)

# Read in primary and secondary age population data
school_pop_r <- (rast("data/worldpop_nga/NGA_SAP_1km_2020/NGA_F_M_PRIMARY_2020_1km.tif") +
                   rast("data/worldpop_nga/NGA_SAP_1km_2020/NGA_F_M_SECONDARY_2020_1km.tif")) %>% 
  setNames("school_pop")

# Count number of buffers overlapping with each raster cell
school_pop_r$num_schools_within_2km <- rasterize(as(school_buffers, "SpatVector"), school_pop_r, fun = "count", background = 0)

school_pop_r$num_schools_within_2km[is.na(school_pop_r$school_pop)] <- NA

school_pop_r$schools_per_pop <- school_pop_r$num_schools_within_2km / school_pop_r$school_pop

writeRaster(school_pop_r, "output/data/schools_within_2km_1km_raster.tif", overwrite = T)

school_pop_r <- rast("output/data/schools_within_2km_1km_raster.tif")

# Land cover --------------------------------------------------------------

# Read in and combine rasters from GLAD - https://storage.googleapis.com/earthenginepartners-hansen/GLCLU_2019/download.html
# https://doi.org/10.1088/1748-9326/ac46ec
glad_lc <- mosaic(rast("data/glad_lulc2019/10N_000E.tif"), rast("data/glad_lulc2019/20N_000E.tif"),
                  rast("data/glad_lulc2019/10N_010E.tif"), rast("data/glad_lulc2019/20N_010E.tif"))
set.names(glad_lc, "lc_2019")
varnames(glad_lc) <- "lc_2019"
writeRaster(glad_lc, "output/data/nga_GLAD_lulc_100m_raster.tif", overwrite = T)

# Create raster of % of cropland in each 1km square
glad_lc$cropland <- glad_lc == 252
cropland_1km <- resample(glad_lc$cropland, wp_pop_dens, method = "average", threads = T)
cropland_1km[is.na(wp_pop_dens$pop_dens)] <- NA
set.names(cropland_1km, "cropland_prop")
writeRaster(cropland_1km, "output/data/nga_GLAD_cropland_1km_raster.tif", overwrite = T)

# Combine covars ----------------------------------------------------------

# Combine spatial covariates
spat_covars_r <- c(wp_pop_dens, school_pop_r, cropland_1km)

writeRaster(spat_covars_r, "output/data/spatial_covariate_1km_raster.tif", overwrite = T)


# Alternative school radius -----------------------------------------------

for (r in c(1, 4, 8)) {
  circle <- st_buffer(st_point(cbind(0,0)), r)
  
  buffers_list <- replicate(nrow(school_pts), circle, simplify = FALSE)
  
  for (i in seq_len(nrow(school_pts))) {
    buffers_list[[i]] <- buffers_list[[i]] + school_pts[i, ]
  }
  
  school_buffers <- st_sfc(buffers_list, crs = epsg32632km) %>% 
    st_transform(4326)
  
  buffers_filename <- paste0("output/data/schools_", r, "km_buffer.gpkg")
  
  st_write(school_buffers, buffers_filename, append = F)
  
  # Count number of buffers overlapping with each raster cell
  school_pop_r$num_schools_within_r <- rasterize(as(school_buffers, "SpatVector"), school_pop_r, fun = "count", background = 0)
  
  school_pop_r$num_schools_within_r[is.na(school_pop_r$school_pop)] <- NA
  
  school_pop_r$schools_per_pop <- school_pop_r$num_schools_within_r / school_pop_r$school_pop
  
  school_filename <- paste0("output/data/schools_within_", r, "km_1km_raster.tif")
  
  writeRaster(school_pop_r, school_filename, overwrite = T)
  
  # Combine spatial covariates
  spat_covars_r <- c(wp_pop_dens, school_pop_r, cropland_1km)
  
  combined_filename <- paste0("output/data/spatial_covariate_1km_raster_school_radius_", r, "km.tif")
  
  writeRaster(spat_covars_r, combined_filename, overwrite = T)
}



