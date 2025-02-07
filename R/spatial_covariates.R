library(sf)
library(stars)
library(dplyr)
library(ggplot2)
library(spatstat)
library(units)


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
school_loc_proj <- st_transform(school_loc_sf, 26393)

school_pts <- st_coordinates(school_loc_proj)

circle <- st_buffer(st_point(cbind(0,0)), 2000)

buffers_list <- replicate(nrow(school_pts), circle, simplify = FALSE)

for (i in seq_len(nrow(school_pts))) {
  buffers_list[[i]] <- buffers_list[[i]] + school_pts[i, ]
}

school_buffers <- st_sfc(buffers_list,crs = 26393) %>% 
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
writeRaster(glad_lc, "output/data/nga_GLAD_lulc_100m_raster.tif")

# Create raster of % of cropland in each 1km square
glad_lc$cropland <- glad_lc == 252
cropland_1km <- resample(glad_lc$cropland, wp_pop_dens, method = "average", threads = T)
cropland_1km[is.na(wp_pop_dens$pop_dens)] <- NA
set.names(cropland_1km, "cropland_prop")
writeRaster(cropland_1km, "output/data/nga_GLAD_cropland_1km_raster.tif")

# Combine covars ----------------------------------------------------------

# Combine spatial covariates
spat_covars_r <- c(wp_pop_dens, school_pop_r, cropland_1km)

writeRaster(spat_covars_r, "output/data/spatial_covariate_1km_raster.tif")


plot(rast("output/data/spatial_covariate_1km_raster.tif"))



ggplot()+
  geom_density(data = spat_covars_r, aes(x = cropland_prop))





t <- scale(spat_covars_r)

hist(spat_covars_r, "schools_per_pop")

# Read in primary and secondary age population data
primary_pop_r <- read_stars("data/worldpop_nga/NGA_SAP_1km_2020/NGA_F_M_PRIMARY_2020_1km.tif",
                            proxy = F) %>% 
  setNames("primary_pop")

secondary_pop_r <- read_stars("data/worldpop_nga/NGA_SAP_1km_2020/NGA_F_M_SECONDARY_2020_1km.tif",
                              proxy = F) %>% 
  setNames("secondary_pop")

# Combine primary and secondary age rasters and create attribute for number of schools in pixel
rast_schools <- c(primary_pop_r, secondary_pop_r) %>% 
  mutate(num_schools = lengths(st_intersects(., school_loc_sf)))

rast_schools <- rast_template %>% 
  mutate(num_schools = ifelse(is.na(pop_dens), NA, lengths(st_intersects(., school_loc_sf))),
         num_schools_per_pd = ifelse(num_schools == 0, 0, num_schools/log(pop_dens)))

ggplot() +
  geom_stars(data = rast_schools, aes(fill = log(num_schools+1))) +
  scale_fill_viridis_c(na.value = "transparent")+
  theme(axis.title = element_blank(),
        rect = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

ggsave("output/school_count_px.png")


school_pop_v <- as.vector(rast_schools$primary_pop + rast_schools$secondary_pop)
num_schools_v <- as.vector(rast_schools$num_schools)

schools_per_pop <- num_schools_v / school_pop_v

rast_schools$schools_per_pop <- as.matrix(schools_per_pop, nrow = nrow(rast_schools))


ggplot() +
  geom_stars(data = rast_schools, aes(fill = schools_per_pop)) +
  scale_fill_viridis_c(na.value = "transparent")

test <- st_as_stars(nga_boundary, dx = 1, dy = 1)

test$v <- NA

test$v[6,6] <- 1

test_points <- st_as_sf(test, as_points = T)%>% 
  st_geometry() %>% 
  st_transform(26393)

test_ppp <- as.ppp(test_points[100])

Window(test_ppp) <- as.owin(nga_boundary %>% st_transform(26393))

td <- density(test_ppp, dimyx = c(10,10))

plot(td)

# Cr
t <- rast_schools %>%
  st_intersects(school_loc_sf) %>% 
  lengths()

ggplot() +
  geom_stars(data = rast_schools, aes(fill = log(num_schools))) +
  geom_sf(data = school_loc_sf$geometry, size = 0.1) +
  scale_fill_viridis_c()


st_as_sf(rast_template, as_points = T) %>% 
  st_buffer(dist = units::as_units(2, "km"))

rast_schools$num_schools[rast_template$values == 0] <- NA


ggplot() +
  geom_stars(data = rast_schools, aes(fill = log(per_pop+0.1))) +
  scale_fill_viridis_c()


school_ppp <- school_loc_sf$geometry %>% 
  st_transform(26393) %>% 
  as.ppp()

Window(school_ppp) <- as.owin(nga_boundary %>% st_transform(26393))

school_ppp_km <- rescale(school_ppp, 1000, "km")

plot(school_ppp)

bw.diggle(school_ppp)
bw.scott(school_ppp)
#bw.ppl(school_ppp)

d_school_disc <- density(school_ppp_km, sigma = 2, dimyx = c(1156,1441), 
                    kernel = "disc", positive = TRUE)

plot(d_school_disc, main = "School density - BW of 2km, disc kernel")

d_school_g <- density(school_ppp_km, sigma = 10, dimyx = c(1156,1441), 
                    kernel = "gaussian", positive = TRUE)

plot(d_school_g, main = "School density - BW of 10km, Gaussian kernel")

d_school_stars <- st_as_stars(d_school) %>% 
  setNames("school_density")

st_crs(d_school_stars) <- 26393

plot(d_school_stars)

d_school_stars$school_d_per_pop <- d_school_stars$school_density / pd_r$pop_dens

ggplot() +
  geom_stars(data = d_school_stars, aes(fill = school_density))




# Worldpop data -----------------------------------------------------------

# Read in under 15 population raster

u15_pop_r <- read_stars("data/worldpop_nga/NGA_population_v2_1_agesex/NGA_population_v2_1_agesex_under15.tif",
                        proxy = F) %>% 
  setNames("u15_pop")

u15_pop_r


ggplot() +
  geom_stars(data = st_warp(u15_pop_r, rast_template),
             aes(fill = log(u15_pop))) +
  scale_fill_continuous(na.value = "transparent") +
  geom_sf(data = school_loc_sf, alpha = 0.1)


ggplot(pred_grid) +
  geom_sf(aes(colour = cl_pred), size = 2)

st_transform(d_school_stars, 4326)



ggplot() +
  geom_stars(data = primary_pop_r, aes(fill = log(primary_pop))) +
  scale_fill_viridis_c(na.value = "transparent")


building_class <- read_stars("data/worldpop_nga/building_class/NGA_building_class_metrics_v1_0_nonresidential_count.tif",
                             proxy = F) %>% 
  setNames("nonres_count")


ggplot() +
  geom_stars(data = st_warp(building_class,primary_pop_r), aes(fill = nonres_count)) +
  scale_fill_viridis_c(na.value = "transparent")


# LandScan pop data
ls_pop <- read_stars("data/landscan/landscan-global-2021-assets/landscan-global-2021.tif",
                     proxy = F) %>% 
  setNames("pop")

ls_pop_nga <- ls_pop[nga_boundary]

plot(ls_pop_nga)



ggplot() +
  geom_stars(data = ls_pop[nga_boundary], aes(fill = pop))

ls_pop[nga_boundary]
st_bbox(nga_boundary)


ghsl_built_c <- read_stars("data/ghsl/GHS_BUILT_C_MSZ_E2018_GLOBE_R2023A_54009_10_V1_0_R9_C19/GHS_BUILT_C_MSZ_E2018_GLOBE_R2023A_54009_10_V1_0_R9_C19.tif")%>% 
  setNames("morph_set_zone")

plot(ghsl_built_c, downsample =50, breaks  = "equal")

ggplot() +
  geom_stars(data = ghsl_built_c, aes(fill = as.factor(morph_set_zone)), downsample = 20)

ghsl_land <- read_stars("data/ghsl/GHS_LAND_E2018_GLOBE_R2022A_54009_10_V1_0_R8_C19/GHS_LAND_E2018_GLOBE_R2022A_54009_10_V1_0_R8_C19.tif") %>% 
  setNames("land")

ggplot() +
  geom_stars(data = ghsl_land, aes(fill = as.factor(land)), downsample = 50) +
  geom_sf(data = nga_boundary)


read.csv("data/worldpop_nga/nga_pd_2020_1km_ASCII_XYZ/nga_pd_2020_1km_ASCII_XYZ.csv") %>% 
  st_as_sf(coords = c("X", "Y"), crs = 4326) %>% 
  ggplot() +
  geom_sf(aes(fill = log(Z)))

pd_r <- read_stars("data/worldpop_nga/nga_pd_2020_1km.tif") %>% 
  setNames("pop_dens")

pd_warped <- st_warp(pd_r, rast_template, use_gdal = T, method = "average", no_data_value = 0) %>% 
  setNames("pop_dens")

ggplot() +
  geom_stars(data = pd_warped, aes(fill = log(pop_dens))) +
  scale_fill_viridis_c()

ggplot() +
  geom_stars(data = pd_r, aes(fill = pop_dens)) +
  scale_fill_viridis_c()


rast_schools$per_pop <- rast_schools$num_schools / pd_warped$pop_dens
