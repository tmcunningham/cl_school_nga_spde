library(sf)
library(stars)
library(dplyr)
library(ggplot2)
library(spatstat)

# Read in Nigeria boundary data
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_union() %>% 
  st_geometry() 


st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp", crs = 4326) %>% 
  plot()


# Create a low resolution raster (to resample others)
cell_size <- 0.1
rast_template <- st_as_stars(nga_boundary, dx = cell_size, dy = cell_size)


# School locations --------------------------------------------------------

# Read in school location data
school_loc_sf <- read.csv("output/data/gigamaps_schools/all_nga_school_locations.csv") %>% 
  st_as_sf(coords = c("longitude", "latitude"),
           crs = 4326)

# Read in primary and secondary age population data
primary_pop_r <- read_stars("data/worldpop_nga/NGA_SAP_1km_2020/NGA_F_M_PRIMARY_2020_1km.tif",
                            proxy = F) %>% 
  setNames("primary_pop")

secondary_pop_r <- read_stars("data/worldpop_nga/NGA_SAP_1km_2020/NGA_F_M_SECONDARY_2020_1km.tif",
                              proxy = F) %>% 
  setNames("secondary_pop")

# Combine primary and secondary age rasters
rast_schools <- c(primary_pop_r, secondary_pop_r)

# Create attribute for number of schools in pixel
rast_schools$num_schools <- rast_schools %>% 
  st_as_sf() %>%
  st_intersects(school_loc_sf) %>% 
  lengths()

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
bw.ppl(school_ppp)

d_school <- density(school_ppp_km, sigma = 2, dimyx = c(1156,1441), kernel = "disc", positive = TRUE)

plot(d_school)

d_school_stars <- st_as_stars(d_school) %>% 
  setNames("school_density")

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
  geom_stars(data = pd, aes(fill = log(pop_dens))) +
  scale_fill_viridis_c()


rast_schools$per_pop <- rast_schools$num_schools / pd_warped$pop_dens
