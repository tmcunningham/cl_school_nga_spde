library(haven)
library(dplyr)
library(janitor)
library(ggplot2)
library(sf)
library(forcats)
library(spdep)
library(rgeoda)
library(stars)


# Read in HH data
hh_mics6 <- read_spss("data/mics6/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hh.sav")

# Read in household members data
hl_mics6 <- read_spss("data/mics6/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hl.sav")

# Read in data for 5-17 YOs
fs_mics6 <- read_sav("data/mics6/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/fs.sav")

# Helper function to create a reference df of variables and labels
mics_var_labs <- function(raw_data) {
  raw_labels <- sapply(raw_data, function(x) attributes(x)$label)
  
  vars <- names(unlist(raw_labels))
  
  labels <- unname(unlist(raw_labels))
  
  data.frame(var = vars,
             label = labels)
}

# All CL variables
mics_var_labs(fs_mics6) %>% 
  filter(grepl("^CL", var))

# Percentage of children not working at all (excluding missing)
fs_mics6 %>%
  filter(!is.na(CL3)) %>% 
  summarise(mean(CL3 == 0))

# Working hours by age
ggplot(fs_mics6 %>% filter(!is.na(CL3)),
       aes(x = as_factor(FSAGE), y = CL3, group = FSAGE)) +
  geom_boxplot()

ggplot(fs_mics6 %>% filter(!is.na(CL3)),
       aes(colour = as_factor(FSAGE), x = log(CL3 +1), group = FSAGE)) +
  geom_density()

# Trend of wealth score and CL
ggplot(fs_mics6 %>% filter(!is.na(CL3), CB3 <= 14)) +
  geom_point(aes(x = wscore, y = CL3)) +
  geom_smooth(aes(x = wscore, y = CL3), method = "lm")

# Create new binary variables for economic CL, HH chores CL and total CL (either)
# Based on UNICEF classification
mics6_cl <- fs_mics6 %>% 
  mutate(hh_chores_hours = rowSums(select(.,CL8, CL10, CL13), na.rm = T), # Tot HH chores hours
         # Set hours as 0 for children who do no work
         ec_work_hours = as.numeric(ifelse(CL1A == 2 & CL1B == 2 & CL1C == 2 &
                                             CL1X == 2, 
                                           0, CL3)),
         # Children who work above UNICEF threshold
         ec_cl = (CB3 <= 11 & ec_work_hours >= 1) |
           (CB3 <= 14 & ec_work_hours >= 14) |
           (CB3 <= 17 & ec_work_hours >= 43),
         # Children who do more housework than UNICEF threshold
         hh_cl = CB3 <= 14 & hh_chores_hours >= 21,
         # Work and HH chores combined
         total_cl = ec_cl | hh_cl,
         school = case_when(CB4 == 2 ~ "Never",
                            CB7 == 2 ~ "Not current year",
                            CB7 == 1 ~ "Attended this year"),
         current_school = school == "Attended this year",
         school_cl = case_when(current_school & !total_cl ~ "schl_no_cl",
                               !current_school & total_cl ~ "no_schl_cl",
                               current_school & total_cl ~ "schl_cl",
                               !current_school & !total_cl ~ "no_schl_no_cl")) 

# Join other modules to CL data
mics6_children <- mics6_cl %>%
  left_join(select(hh_mics6, 
                   -any_of(names(select(mics6_cl, -c(HH1,HH2))))),
            by = c("HH1", "HH2")) %>% 
  left_join(select(hl_mics6, 
                   -any_of(names(select(hh_mics6, -c(HH1,HH2))))),
            by = c("HH1", "HH2", "LN" = "HL1"))



# State level CL ----------------------------------------------------------


# Calculate state CL rates using weights
state_cl_rate <- mics6_cl %>%
  group_by(state = as_factor(HH7),
           zone) %>% 
  mutate(state = fct_recode(state, c("ABUJA FEDERAL CAPITAL TERRITORY" = "FCT"))) %>% 
  summarise(child_wcount = sum(fsweight),
            ec_cl_wcount = sum(ec_cl * fsweight, na.rm = T),
            hh_cl_wcount = sum(hh_cl * fsweight, na.rm = T),
            total_cl_wcount = sum(total_cl * fsweight, na.rm = T)) %>% 
  ungroup() %>% 
  mutate(ec_cl_rate = ec_cl_wcount/child_wcount,
         hh_cl_rate = hh_cl_wcount/child_wcount,
         total_cl_rate = total_cl_wcount/child_wcount)

# Read in Nigeria states shapefile
nga_sf <- st_read("data/boundary_data/humdatex_nigeria/geoBoundaries-NGA-ADM1-all/geoBoundaries-NGA-ADM1.shp")

# Join state CL rates to shapefile
cl_sf <- nga_sf %>% 
  mutate(shapeName = toupper(shapeName)) %>% 
  left_join(state_cl_rate, by = c("shapeName" = "state"))

# Map of state CL rates
ggplot() +
  ggspatial::annotation_map_tile(zoom = 6) +
  geom_sf(data = cl_sf, aes(fill = ec_cl_rate), alpha = 0.5) +
  scale_fill_viridis_c()

ggplot() +
  ggspatial::annotation_map_tile(zoom = 6) +
  geom_sf(data = cl_sf, aes(fill = hh_cl_rate), alpha = 0.5) +
  scale_fill_viridis_c()

ggplot() +
  ggspatial::annotation_map_tile(zoom = 6) +
  geom_sf(data = cl_sf, aes(fill = total_cl_rate), alpha = 0.5) +
  scale_fill_viridis_c()

# Moran's I analysis of state CL rate  
nb <- poly2nb(cl_sf)
moran.test(cl_sf$total_cl_rate, nb2listw(nb, style = "W"))
q_w <- queen_weights(cl_sf)
lisa <- local_moran(q_w, cl_sf["total_cl_rate"])
pal <- lisa_colors(lisa)
names(pal) <- lisa_labels(lisa)

# Local Moran map
ggplot() +
  geom_sf(data = st_geometry(cl_sf),
          aes(fill = lisa_labels(lisa)[lisa_clusters(lisa)+1])) +
  scale_fill_manual(values = pal) +
  theme_bw()


# Cluster centroids -------------------------------------------------------

# Read in centroid co-ords and convert to sf
mics6_sf <- read_sav("data/Nigeria MICS6 2021 spatial data/Anonymised_cluster_geocodes.sav") %>% 
  st_as_sf(coords = c("Longitude", "Latitude"),
           crs = "WGS84")

# Join HH and child data to sf
mics6_join_sf <- mics6_sf %>%
  full_join(hh_mics6, by = "HH1", multiple = "all") %>% 
  full_join(select(mics6_cl, 
                   -any_of(names(select(hh_mics6, -c(HH1,HH2))))), 
            by = c("HH1", "HH2"), multiple = "all") %>% 
  full_join(select(hl_mics6, -any_of(names(select(hh_mics6, -c(HH1,HH2))))), 
            by = c("HH1", "HH2"), multiple = "all")

# Buffer for urban clusters
mics6_urban_buffer <- mics6_join_sf %>% 
  distinct(HH1, HH6, geometry) %>% 
  filter(as_factor(HH6) == "URBAN") %>% 
  st_buffer(units::as_units(2,"km"))

# Buffer for rural clusters
mics6_rural_buffer <- mics6_join_sf %>% 
  distinct(HH1, HH6, geometry) %>%
  filter(as_factor(HH6) == "RURAL") %>% 
  st_buffer(units::as_units(5,"km"))

# Combine both sets of buffers
mics6_buffer <- bind_rows(mics6_urban_buffer,
                          mics6_rural_buffer)

# Plot buffers
ggplot(st_geometry(mics6_buffer)) +
  geom_sf()

# Count no. of children attending education
hl_mics6 %>% 
  filter(HL6 <= 12, HL6 >= 5) %>% 
  count(ED9) %>% 
  mutate(prop = n/sum(n))

mics6_join_sf %>% 
  as.data.frame() %>% 
  filter(ED2A < 18 & ED2A > 4) %>% 
  group_by(ED9, total_cl) %>% 
  summarise(sum(fsweight))


kids <- fs_mics6 %>%
  left_join(hl_mics6, by = c("HH1", "HH2", "LN" = "HL1"))

kids %>% filter(HL6 != CB3) %>% select(HH1, HH2, CB3, HL6)


kids %>% 
  filter(HL6 >= 14 & CB3 < 14) %>% 
  select(HL6, CB3)

fs_mics6 %>% 
  count(HH1, HH2, LN) %>% 
  filter(n > 1)


mics6_children %>% 
  group_by(total_cl, current_school) %>% 
  summarise(wtcount = sum(fsweight),
            count = n()) %>% 
  arrange(desc(wtcount)) %>% 
  ungroup() %>% 
  mutate(r = wtcount/sum(wtcount))

mics6_children %>% 
  count(school_cl)


ggplot(mics6_children, aes(x = school_cl, y =wscore)) +
  geom_boxplot()


lm("current_school ~ wscore + HC2 + helevel + HL3",
   data = mics6_children)
 







# School location ---------------------------------------------------------

# Read in school location data
school_loc_sf <- read.csv("data/gigamaps_schools/all_nga_school_locations.csv") %>% 
  st_as_sf(coords = c("longitude", "latitude"),
           crs = 4326)

buffer_school_intersects <- mics6_buffer %>% 
  st_intersects(school_loc_sf)

mics6_buffer$num_schools <- lengths(buffer_school_intersects)


# Read in under 15 population raster
u15_pop_r <- read_stars("data/worldpop_nga/NGA_population_v2_1_agesex/NGA_population_v2_1_agesex_under15.tif")

buffer_u15_pop <- aggregate(u15_pop_r, by = mics6_buffer, FUN = sum, na.rm = T, exact = T)

mics6_buffer$u15_pop <- buffer_u15_pop$NGA_population_v2_1_agesex_under15.tif

mics6_buffer %>% 
  mutate(schools_per_u15 = num_schools/u15_pop) %>% 
  ggplot() +
  geom_density(aes(x = schools_per_u15))

# Read in Nigeria boundary data
nga_boundary <- st_read("data/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_union() %>% 
  st_geometry() 

# Create voronoi object, break out collections and restrict to Nigeria boundary
school_v <- st_voronoi(st_union(school_loc_sf), nga_boundary) %>% 
  st_collection_extract() %>% 
  st_cast() %>% 
  st_intersection(st_union(nga_boundary))

ggplot(school_v) +
  geom_sf()

# Read in under 15 population raster
u15_pop_r <- read_stars("data/worldpop_nga/NGA_population_v2_1_agesex/NGA_population_v2_1_agesex_under15.tif")

r300 <- st_as_stars(st_bbox(u15_pop_r), dx = 0.001)

u15_pop_r300 <- st_warp(u15_pop_r, r300)

pop_agg <- aggregate(u15_pop_r300, by = st_as_sf(school_v), FUN = sum, na.rm = T)

st_extract(u15_pop_r, at = school_v, FUN = sum, na.rm = T)

ggplot() +
  geom_stars(data = pop_r, downsample = 21)
