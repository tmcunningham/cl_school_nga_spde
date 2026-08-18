library(ggplot2)
library(inlabru)
library(INLA)
library(sf)
library(stars)
library(dplyr)
library(terra)
library(tidyterra)
library(kableExtra)
library(stringr)
library(patchwork)
library(ggpattern)

# Define CRS based on https://epsg.io/32632 but with units set to be km
epsg32632km <- "+proj=utm +zone=32 +datum=WGS84 +units=km +no_defs +type=crs"

options(scipen = 999)

# Read in spatial covariates raster
spat_covars_r <- rast("output/data/spatial_covariate_1km_raster.tif")

# Read in models and predictions
spat_clust_fit <- readRDS("output/models/csf/spat_fit.rds")
covar_clust_fit <- readRDS("output/models/csf/covar_fit.rds")
svc_clust_fit <- readRDS("output/models/csf/svc_fit.rds")

spat_clust_pred <- readRDS("output/models/csf/spat_pred.rds")
covar_clust_pred <- readRDS("output/models/csf/covar_pred.rds")
svc_clust_pred <- readRDS("output/models/csf/svc_pred.rds")

svc_clust_coef_pred <- readRDS("output/models/csf/svc_coef_pred.rds")

# Read in Nigeria boundary data
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_transform(epsg32632km) %>%
  st_geometry() %>% 
  st_union() %>% 
  nngeo::st_remove_holes()

# Read in zone boundaries
nga_gpz_all <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries2.shp",
                       crs = 4326) %>%
  st_transform(epsg32632km)


nga_gpz_all$lbl <- str_extract_all(nga_gpz_all$GEONAME, "(?<=^|\\s).", 
                                   simplify = FALSE) %>%
  sapply(function(chars) paste(chars, collapse = ""))


nga_gpz <- nga_gpz_all %>% 
  mutate(lbl = ifelse(GEONAME == "Not surveyed", NA, lbl),
         nudge_y = ifelse(lbl == "NC", -60, ifelse(lbl == "NW", 50, 0))) %>% 
  select(lbl, nudge_y)


# Area not surveyed by MICS
not_surveyed_sf <- nga_gpz_all %>% 
  filter(MICSGEO == "Not surveyed") %>% 
  st_geometry()

# Covariate distribution plots --------------------------------------------

# Plot spatial covariates
pop_dens_p <- ggplot() +
  geom_spatraster(data = spat_covars_r$pop_dens,
                  maxcell = ncell(spat_covars_r)
                  ) +
  scale_fill_distiller(palette = "YlOrRd", 
                       direction = 1,
                       na.value = "transparent", 
                       trans = "log1p", 
                       breaks = c(1, 11, 110, 1100, 11000, 109776),
                       labels = c("0.23", "11", "110", "1100", "11000", "109776"),
                       name = "Population\ndensity") +
  coord_sf() +
  theme_bw() +
  theme(axis.title = element_blank(),
        axis.text = element_text(size = 4),
        legend.key.width = unit(.5, "cm"),
        legend.key.height = unit(0.5, "lines"),
        legend.text = element_text(size = 4),
        legend.title = element_text(size = 5),
        legend.position = "bottom")

schools_p <- ggplot() +
  geom_spatraster(data = spat_covars_r$num_schools_within_2km,
                  maxcell = ncell(spat_covars_r)
                  ) +
  scale_fill_distiller(palette = "BuPu", 
                       direction = 1,
                       na.value = "transparent", 
                       trans = "log1p",
                       breaks = c(0, 3, 10, 30, 90, 272),
                       name = "Schools\nwithin 2km") +
  coord_sf() +
  theme_bw() +
  theme(axis.title = element_blank(),
        axis.text = element_text(size = 4),
        legend.key.width = unit(.5, "cm"),
        legend.key.height = unit(0.5, "lines"),
        legend.text = element_text(size = 4),
        legend.title = element_text(size = 5),
        legend.position = "bottom")


cropland_p <- ggplot() +
  geom_spatraster(data = spat_covars_r$cropland_prop,
                  maxcell = ncell(spat_covars_r)
                  ) +
  scale_fill_distiller(palette = "Greens", 
                       direction = 1,
                       na.value = "transparent",
                       name = "Cropland\nproportion",
                       breaks = c(0, 0.25, 0.5, 0.75, 1),
                       labels = c("0", "0.25", "0.5", "0.75", "1")) +
  coord_sf() +
  theme_bw() +
  theme(axis.title = element_blank(),
        axis.text = element_text(size = 4),
        legend.key.width = unit(.5, "cm"),
        legend.key.height = unit(0.5, "lines"),
        legend.text = element_text(size = 4),
        legend.title = element_text(size = 5),
        legend.position = "bottom")

# Save covariate plots
covar_pw <- wrap_plots(list(pop_dens_p, schools_p, cropland_p), nrow = 1)

ggsave("output/plots/paper/covars.jpg",
       covar_pw,
       width = 14, height = 5.6, units = "cm", dpi = 1200)


# Spatial effects and prediction plots ------------------------------------

# Functions to plot spatial effects
plot_spat_eff_mean <- function(pred, effect, fill_label) {
  
  if (inherits(pred[[effect]], "Spatial")) {
    pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  } else {
    pred_stars <- st_as_stars(st_rasterize(pred[[effect]]))[nga_boundary]
  }
  
  p <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    geom_sf(data = nga_gpz, fill = NA, linewidth = 0.25) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.75, nudge_y = nga_gpz$nudge_y) +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey50",
                    fill = NA) +
    scale_fill_gradient2(high = "#d7191c", mid = "#ffffbf", low =  "#2c7bb6",
                         na.value = "transparent") +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(order = 2)) +
    labs(fill = paste("Mean", fill_label)) +
    coord_sf() +
    theme_bw(base_size = 4.9) +
    theme(axis.title = element_blank(),
          axis.text = element_text(size = 4.9),
          legend.key.size = unit(0.5, "lines"),
          legend.text = element_text(size = 4.9),
          legend.title = element_text(size = 5.6))
             # rect = element_blank(),
             # axis.text = element_blank(),
             # axis.ticks = element_blank(),
             # panel.grid = element_blank())
  
  return(p)
}

plot_spat_eff_gt0 <- function(pred, effect, fill_label) {
  
  prob_effect <- paste0("prob_", effect, "_gt0")
  
  if (inherits(pred[[prob_effect]], "Spatial")) {
    pred_stars <- st_as_stars(
      as(pred[[prob_effect]], "SpatialPixelsDataFrame")
    )
  } else {
    pred_stars <- st_as_stars(
      st_rasterize(pred[[prob_effect]])
    )[nga_boundary]
  }
  
  p <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    geom_sf(data = nga_gpz, fill = NA, linewidth = 0.25) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.75, nudge_y = nga_gpz$nudge_y) +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"),
                    pattern_density = .01,
                    pattern_spacing = 0.037,
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey50",
                    fill = NA) +
    scale_fill_gradient2(high = "#762a83", mid = "#f7f7f7", low = "#00441b",
                         midpoint = 0.5,
                         limits = c(0, 1),
                         breaks = c(0, 0.25, 0.5, 0.75, 1),
                         na.value = "transparent") +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(order = 2)) +
    labs(fill = paste(fill_label, "P(effect > 0)")) +
    coord_sf() +
    theme_bw(base_size = 4.9) +
    theme(axis.title = element_blank(),
          axis.text = element_text(size = 4.9),
          legend.key.size = unit(0.5, "lines"),
          legend.text = element_text(size = 4.9),
          legend.title = element_text(size = 5.6))
  
  return(p)
}

plot_spat_eff_sd <- function(pred, effect, fill_label) {
  
  if (inherits(pred[[effect]], "Spatial")) {
    pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  } else {
    pred_stars <- st_as_stars(st_rasterize(pred[[effect]]))[nga_boundary]
  }
  
  ggplot() +
    geom_stars(data = pred_stars, aes(fill = sd)) +
    geom_sf(data = nga_gpz, fill = NA, colour = "white", linewidth = 0.25) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.75, nudge_y = nga_gpz$nudge_y, colour = "white") +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    fill = NA,
                    pattern_colour = "white",
                    colour = "white") +
    scale_fill_viridis_c(na.value = "transparent") +
    scale_pattern_identity(guide = "legend", name = "", 
                           breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(override.aes = list(colour = 'grey50',
                                                      pattern_colour = "grey50"),
                                  order = 2)) +
    labs(fill = paste("SD", fill_label)) +
    coord_sf() +
    theme_bw(base_size = 4.9) +
    theme(axis.title = element_blank(),
          axis.text = element_text(size = 4.9),
          legend.key.size = unit(0.5, "lines"),
          legend.text = element_text(size = 4.9),
          legend.title = element_text(size = 5.6))
  # rect = element_blank(),
  # axis.text = element_blank(),
  # axis.ticks = element_blank(),
  # panel.grid = element_blank())
  
}

plot_spat_pred_mean <- function(pred, effect, fill_label) {
  
  if (inherits(pred[[effect]], "Spatial")) {
    pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  } else {
    pred_stars <- st_as_stars(st_rasterize(pred[[effect]]))[nga_boundary]
  }
  
  p <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    geom_sf(data = nga_gpz, fill = NA, colour = "white", linewidth = 0.25) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.75, nudge_y = nga_gpz$nudge_y, colour = "white") +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    fill = NA,
                    pattern_colour = "white",
                    colour = "white") +
    scale_fill_viridis_c(option = "magma", na.value = "transparent") +
    scale_pattern_identity(guide = "legend", name = "", 
                           breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(override.aes = list(colour = 'grey50',
                                                      pattern_colour = "grey50"),
                                  order = 2)) +
    labs(fill = paste("Mean", fill_label)) +
    coord_sf() +
    theme_bw(base_size = 4.9) +
    theme(axis.title = element_blank(),
          axis.text = element_text(size = 4.9),
          legend.key.size = unit(0.5, "lines"),
          legend.text = element_text(size = 4.9),
          legend.title = element_text(size = 5.6))
  # rect = element_blank(),
  # axis.text = element_blank(),
  # axis.ticks = element_blank(),
  # panel.grid = element_blank())
  
  return(p)
}

# Save mean and SD spec effect plots for all models
save_mean_sd_spec_plot <- function(pred, effs, labs, filename, 
                              folder = "output/plots/paper/",
                              heightcm = 12.6, widthcm = 14,
                              dpi = 1200){
  
  plots <- list()
  for(j in 1:length(effs)) {
    eff <- effs[j]
    lab <- labs[j]
    p1 <- plot_spat_eff_mean(pred, eff, lab)
    p2 <- plot_spat_eff_sd(pred, eff, lab)
    plots[[length(plots) + 1]] <- p1
    plots[[length(plots) + 1]] <- p2
  }
  pw <- wrap_plots(plots, ncol = 2)
  
  ggsave(paste0(folder, filename),
         pw,
         height = heightcm,
         width = widthcm,
         units = "cm",
         dpi = dpi)
}

spec_effs <- c("oos_spec", "cl_spec", "haz_spec")
spec_labs <- c("OOS\nspecific\nspatial\neffect", 
               "CL\nspecific\nspatial\neffect", 
               "HW\nspecific\nspatial\neffect")

save_mean_sd_spec_plot(spat_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "spat_model_spec_effs.jpg")

save_mean_sd_spec_plot(covar_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "sup_mat/covar_model_spec_effs.jpg")

save_mean_sd_spec_plot(svc_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "sup_mat/svc_model_spec_effs.jpg")


# Save mean and probability > 0 effect plots for all models
save_mean_gt0_spec_plot <- function(pred, effs, labs, filename, 
                                    folder = "output/plots/paper/",
                                    heightcm = 12.6, widthcm = 14,
                                    dpi = 1200){
  
  plots <- list()
  for(j in 1:length(effs)) {
    eff <- effs[j]
    lab <- labs[j]
    p1 <- plot_spat_eff_mean(pred, eff, lab)
    p2 <- plot_spat_eff_gt0(pred, eff, lab)
    plots[[length(plots) + 1]] <- p1
    plots[[length(plots) + 1]] <- p2
  }
  pw <- wrap_plots(plots, ncol = 2)
  
  ggsave(paste0(folder, filename),
         pw,
         height = heightcm,
         width = widthcm,
         units = "cm",
         dpi = dpi)
}

save_mean_gt0_spec_plot(spat_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "spat_model_gt0_spec_effs.jpg")

save_mean_gt0_spec_plot(covar_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "sup_mat/covar_gt0_prob_spec_effs.jpg")

save_mean_gt0_spec_plot(svc_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "sup_mat/svc_model_gt0_spec_effs.jpg")


# Save mean and SD prediction plots for all models
save_mean_sd_pred_plot <- function(pred, effs, labs, filename, 
                                   folder = "output/plots/paper/",
                                   heightcm = 13, widthcm = 14,
                                   dpi = 1200){
  
  plots <- list()
  for(j in 1:length(effs)) {
    eff <- effs[j]
    lab <- labs[j]
    p1 <- plot_spat_pred_mean(pred, eff, lab)
    p2 <- plot_spat_eff_sd(pred, eff, lab)
    plots[[length(plots) + 1]] <- p1
    plots[[length(plots) + 1]] <- p2
  }
  pw <- wrap_plots(plots, ncol = 2)
  
  ggsave(paste0(folder, filename),
         pw,
         height = heightcm,
         width = widthcm,
         units = "cm",
         dpi = dpi)
}

pred_effs <- c("pred_oos_no_clust", "pred_cl_no_clust", "pred_haz_no_clust")
pred_labs <- c("predicted\nOOS risk", 
               "predicted\nCL risk", 
               "predicted\nHW risk")

save_mean_sd_pred_plot(spat_clust_pred, effs = pred_effs,
                       labs = pred_labs,
                       "spat_model_pred.jpg")

save_mean_sd_pred_plot(covar_clust_pred, effs = pred_effs,
                       labs = pred_labs,
                       "sup_mat/covar_model_pred.jpg")

save_mean_sd_pred_plot(svc_clust_pred, effs = pred_effs,
                       labs = pred_labs,
                       "sup_mat/svc_model_pred.jpg")


# SVC coefficient plots ---------------------------------------------------

svc_coef_effs <- c(
  "oos_svc_pop_dens",
  "oos_svc_schools",
  "oos_svc_cropland",
  "cl_svc_pop_dens",
  "cl_svc_schools",
  "cl_svc_cropland",
  "haz_svc_pop_dens",
  "haz_svc_schools",
  "haz_svc_cropland"
)

# Plot SVC mean coefficient estimates
plot_svc_mean <-  function(covar, pred) {
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: HW")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: Schools per pop.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  ggplot() +
    geom_raster(data = pred[[covar]], aes(fill = mean, geometry = geometry), 
                stat = "sf_coordinates") +
    geom_sf(data = nga_gpz, fill = NA, linewidth = 0.21) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.4, nudge_y = nga_gpz$nudge_y) +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey50",
                    fill = NA) +
    scale_fill_gradient2(high = "#d7191c", mid = "#ffffbf", low =  "#2c7bb6",
                         na.value = "transparent") +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(override.aes = list(pattern_spacing = 0.0296,
                                                      pattern_size = 0.12),
                                  order = 2)) +
    coord_sf() +
    labs(x = var_lab, y = outcome_lab, fill = "Mean") + 
    theme_bw(base_size = 3.9) +
    theme(axis.title = element_text(size = 6.16),
          axis.text = element_text(size = 3.9),
          legend.key.size = unit(0.4, "lines"),
          legend.text = element_text(size = 3.9),
          legend.title = element_text(size = 4.5))
}

svc_mean_plots <- lapply(svc_coef_effs,
                         plot_svc_mean, svc_clust_coef_pred)

svc_mean_pw <- wrap_plots(svc_mean_plots, nrow = 3, axis_titles = "collect")

ggsave("output/plots/paper/svc_coefs_mean.jpg",
       svc_mean_pw,
       height = 8.4, width = 14, units = "cm",
       dpi = 1200)


# Plot prob of SVC coefficient estimates being > 0
plot_svc_gt0 <-  function(covar, pred) {
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: HW")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: School per pop.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  effect <- paste0("prob_", covar, "_gt0")
  
  ggplot() +
    geom_raster(data = pred[[effect]], aes(fill = mean, geometry = geometry), 
                stat = "sf_coordinates") +
    geom_sf(data = nga_gpz, fill = NA, linewidth = 0.21) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.4, nudge_y = nga_gpz$nudge_y) +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey50",
                    fill = NA) +
    scale_fill_gradient2(high = "#762a83", mid = "#f7f7f7", low =  "#1b7837",
                         midpoint = 0.5,
                         limits = c(0, 1),
                         breaks = c(0, 0.25, 0.5, 0.75, 1),
                         na.value = "transparent") +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(override.aes = list(pattern_spacing = 0.0296,
                                                      pattern_size = 0.12),
                                  order = 2)) +
    coord_sf() +
    labs(x = var_lab, y = outcome_lab, fill = "P(coef. > 0)") + 
    theme_bw(base_size = 3.9) +
    theme(axis.title = element_text(size = 6.16),
          axis.text = element_text(size = 3.9),
          legend.key.size = unit(0.4, "lines"),
          legend.text = element_text(size = 3.9),
          legend.title = element_text(size = 4.5))
}

svc_gt0_plots <- lapply(svc_coef_effs,
                        plot_svc_gt0, svc_clust_coef_pred)

svc_gt0_pw <- wrap_plots(svc_gt0_plots, nrow = 3, axes = "collect")

ggsave("output/plots/paper/svc_coefs_gt0.jpg",
       svc_gt0_pw,
       height = 8.4, width = 14, units = "cm",
       dpi = 1200)


# Plot 95% CI of SVC coefficient estimates
plot_svc_range95 <-  function(covar, pred) {
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: HW")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: School per pop.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  covar_sf <- pred[[covar]] %>% 
    mutate(range95 = q0.975 - q0.025)
  
  ggplot() +
    geom_raster(data = covar_sf, aes(fill = range95, geometry = geometry), 
              stat = "sf_coordinates") +
    geom_sf(data = nga_gpz, fill = NA, colour = "white", linewidth = 0.21) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.4, nudge_y = nga_gpz$nudge_y, colour = "white") +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    fill = NA,
                    pattern_colour = "white",
                    colour = "white") +
    scale_fill_viridis_c() +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(override.aes = list(pattern_spacing = 0.0296,
                                                      pattern_size = 0.12),
                                  order = 2)) +
    coord_sf() +
    labs(x = var_lab, y = outcome_lab, fill = "95% CI\nrange") + 
    theme_bw(base_size = 3.9) +
    theme(axis.title = element_text(size = 6.16),
          axis.text = element_text(size = 3.9),
          legend.key.size = unit(0.4, "lines"),
          legend.text = element_text(size = 3.9),
          legend.title = element_text(size = 4.5))
}

svc_range95_plots <- lapply(svc_coef_effs,
                            plot_svc_range95, svc_clust_coef_pred)

svc_range95_pw <- wrap_plots(svc_range95_plots, nrow = 3, axes = "collect")

ggsave("output/plots/paper/svc_coefs_range95.jpg",
       svc_range95_pw,
       height = 8.4, width = 14, units = "cm",
       dpi = 1200)

# Plot whether 95% CI of SVC coefficient estimates contains 0
plot_svc_range95_tf <-  function(covar, pred) {
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: HW")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: School per pop.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  covar_sf <- pred[[covar]] %>% 
    mutate(range95 = ifelse(sign(q0.975) == sign(q0.025), q0.975 - q0.025, NA))
  
  ggplot() +
    gg(data = covar_sf, aes(fill = range95), geom = "tile", colour = NA) +
    geom_sf(data = nga_gpz, fill = NA, linewidth = 0.21) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.4, nudge_y = nga_gpz$nudge_y) +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey50",
                    fill = NA) +
    coord_sf() +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_colorbar(order = 1),
           pattern = guide_legend(override.aes = list(pattern_spacing = 0.0296,
                                                      pattern_size = 0.12),
                                  order = 2)) +
    labs(x = var_lab, y = outcome_lab, fill = "95% CI\nrange") + 
    theme_bw(base_size = 3.9) +
    theme(axis.title = element_text(size = 6.16),
          axis.text = element_text(size = 3.9),
          legend.key.size = unit(0.4, "lines"),
          legend.text = element_text(size = 3.9),
          legend.title = element_text(size = 4.5))
}

svc_range95_tf_plots <- lapply(svc_coef_effs,
                               plot_svc_range95_tf, svc_clust_coef_pred)

svc_range95_tf_pw <- wrap_plots(svc_range95_tf_plots, nrow = 3, axis_titles = "collect")

ggsave("output/plots/model_results/clust_lwq_svc_model/svc_coefs_range95_tf.jpg",
       svc_range95_tf_pw,
       height = 8.4, width = 14, units = "cm",
       dpi = 1200)

# Covariate table ---------------------------------------------------------

# Create kable table for covar coeff results
covar_clust_fit$summary.fixed %>% 
  tibble::rownames_to_column() %>% 
  mutate(outcome = ifelse(grepl("Intercept", rowname), 
                          tolower(str_split_i(rowname, "_", 2)),
                          str_split_i(rowname, "_", 1)),
         outcome = ifelse(outcome == "school", "oos", outcome),
         var = ifelse(grepl("Intercept", rowname), 
                      "(Intercept)",
                      str_split_fixed(rowname, "_", 2)[as.numeric(rownames(.)), 2]),
         across(where(is.numeric), ~round(.x, 4)),
         CI = paste0("(",format(`0.025quant`,digits = 2), ", ", format(`0.975quant`, digits = 2),")")) %>% 
  select(outcome, var, mean, sd, CI) %>% 
  filter(outcome != "lwq") %>% 
  tidyr::pivot_wider(id_cols = var,names_from = outcome, values_from = c(mean, sd, CI)) %>% 
  select(var, paste(rep(c("mean", "sd", "CI"),3), c(rep("oos",3),rep("cl",3), rep("haz",3)), sep = "_")) %>% 
  mutate(var = case_when(var == "pop_dens" ~ "Pop. dens.",
                         var == "schools" ~ "Schools per pop.",
                         var == "cropland" ~ "Cropland",
                         TRUE ~ var)) %>% 
  kable(format = "latex", 
        col.names = c("Covariate", 
                      rep(c("Mean", "SD", "95% CI"),3)),
        align = c("l", rep("r", 9)),
        booktabs = T,
        label = "covars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of coefficients of geospatial covariates in Model 2 (linear).") %>%
  add_header_above(.,c(" " = 1, "Outcome: Out of school" = 3, "Outcome: Child labour" = 3,
                       "Ooutcome: Hazardous Work" = 3)) %>%
  collapse_rows(columns = c(1), valign = "middle")%>%
  kable_styling(latex_options = c("hold_position","scale_down")) %>% 
  save_kable("output/tables/paper/geospat_covars.tex")

# DIC/WAIC/CPO table ----------------------------------------------------------

# Function to get summary of measures of fit for each outcome
getfit <- function(fit) {
  fam <- fit$dic$family
  data.frame(dic = tapply(fit$dic$local.dic, fam, sum), 
             waic = tapply(fit$waic$local.waic, fam, sum), 
             cpo = tapply(fit$cpo$cpo, fam, 
                          function(x) - sum(log(x))))
}

# Save table of measures of fit for each outcome for each model
cbind(none = getfit(spat_clust_fit), 
      covar = getfit(covar_clust_fit), 
      svc = getfit(svc_clust_fit)) %>% 
  mutate(across(where(is.numeric),~round(.x,1))) %>%
  mutate(outcome = c("Baseline", "OOS", "CL", "HW")) %>%
  relocate(outcome) %>% 
  kable(format = "latex",
        col.names = c("Outcome", rep(c("DIC","WAIC","CPO"),3)),
        booktabs = T,
        label = "sepdicwaic",
        caption = "DIC, WAIC and CPO measures of model fit for all three models for each outcome variable: baseline, children out of school (OOS), children in child labour (CL), and children in hazardous work (HW).") %>%
  add_header_above(.,c(" " = 1, "Model 1 (no covariates)" = 3, "Model 2 (linear)" = 3, "Model 3 (SVC)" = 3)) %>% 
  collapse_rows(columns = 1, valign = "top") %>%
  kable_styling(full_width = F,latex_options = c("hold_position","scale_down")) %>% 
  save_kable("output/tables/paper/sep_dic_waic.tex")


# Visualise distributions of covariate fixed coefs

plot_cov_dist <- function(covar, label, colors = c("#1f78b4", "#33a02c", "#ff7f00")) {
  ggplot() +
    geom_line(data = covar_clust_fit$marginals.fixed[[paste0("oos_", covar)]], aes(x=x, y=y, color = "OOS")) +
    geom_line(data = covar_clust_fit$marginals.fixed[[paste0("cl_", covar)]], aes(x=x, y=y, color = "CL")) +
    geom_line(data = covar_clust_fit$marginals.fixed[[paste0("haz_", covar)]], aes(x=x, y=y, color = "HW")) +
    theme_bw() +
    scale_color_manual(values = colors, 
                       breaks = as.factor(c("OOS", "CL", "HW"))) +
    geom_vline(xintercept = 0, linewidth = 1) +
    labs(x = label,
         y = "Prob. density",
         colour = "Outcome")
}

pop_dens_coef <- plot_cov_dist("pop_dens", "Pop. dens. coefficient estimate")
ggsave("output/pop_dens_coef_dist.jpg", plot = pop_dens_coef)

school_coef <- plot_cov_dist("schools", "Schools per pop. coefficient estimate")
ggsave("output/school_coef_dist.jpg", plot = school_coef)

cropland_coef <- plot_cov_dist("cropland", "Cropland coefficient estimate")
ggsave("output/cropland_coef_dist.jpg", plot = cropland_coef)


wrap_plots(list(pop_dens_coef,school_coef,cropland_coef), nrow = 3,
           guides = "collect", axes = "collect") %>% 
  ggsave("output/all_coef_dist.jpg", plot = .,
         height = 17, width = 10, units = "cm")


# Hyperpar tables ---------------------------------------------------------

get_hyperpar_table <- function(fit) {
  fit$summary.hyperpar %>% 
    tibble::rownames_to_column() %>% 
    filter(!grepl("svc", rowname)) %>% 
    tidyr::separate_wider_delim(rowname, " for ", 
                                names = c("hyperpar", "outcome")) %>% 
    mutate(across(where(is.numeric), ~ ifelse(hyperpar == "Range", 
                                              format(round(.x,2), digits=2,nsmall = 0), 
                                              format(round(.x,4), digits=4,nsmall = 0))), 
           CI = paste0("(",`0.025quant`, ", ", `0.975quant`,")"),
           outcome = case_when(grepl("lwq_", outcome) ~ "Baseline",
                               grepl("oos_", outcome) ~ "OOS",
                               grepl("cl_", outcome) ~ "CL",
                               grepl("haz_", outcome) ~ "HW"),
           hyperpar = factor(hyperpar, levels = c("Range","Stdev","Precision"),
                             labels = c("Spatial eff. range", 
                                        "Spatial eff. SD", 
                                        "Random eff. precision"))) %>% 
    arrange(hyperpar) %>% 
    select(hyperpar, outcome, mean, sd, CI)
}

# Summary table for hyperpars of random effects
lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit),
       get_hyperpar_table) %>% 
  purrr::reduce(left_join, by = c("hyperpar", "outcome")) %>% 
  kable(format = "latex",
        col.names = c("Hyperparameter", "Outcome", 
                      rep(c("Mean", "SD", "95% CI"),3)),
        align = c(rep("l",2),rep("r",9)),
        booktabs = T,
        label = "hyperpars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of the range and standard deviation (SD) of the spatial effects and the precision of the non-spatial random effects for all three models.") %>%
  add_header_above(.,c(" " = 2, "Model 1 (no covariates)" = 3, "Model 2 (linear)" = 3,
                       "Model 3 (SVC)" = 3)) %>% 
  collapse_rows(columns = 1, valign = "top") %>%
  kable_styling(latex_options = c("hold_position","scale_down")) %>% 
  save_kable("output/tables/paper/hyperpars.tex")

# Function to get hyperparameter summary for spatially varying coefficients
get_svc_pars <- function(outcome) {
  svc_clust_fit$summary.hyperpar %>% 
    filter(grepl(outcome, rownames(.))) %>% 
    tibble::rownames_to_column() %>% 
    tidyr::separate_wider_delim(rowname, " for ", names = c("hyperpar", "out_covar")) %>% 
    mutate(covar = case_when(grepl("pop_dens", out_covar) ~ "Pop. dens.",
                             grepl("schools", out_covar) ~ "Schools per pop.",
                             grepl("cropland", out_covar) ~ "Cropland"),
           across(where(is.numeric), ~ ifelse(hyperpar == "Range", 
                                              format(round(.x,2), digits=2,nsmall = 0), 
                                              format(round(.x,4), digits=4,nsmall = 0))),
           CI = paste0("(",`0.025quant`, ", ", `0.975quant`,")"),
           hyperpar = factor(hyperpar, levels = c("Range","Stdev"),
                             labels = c("SVC range", 
                                        "SVC SD"))) %>% 
    arrange(hyperpar) %>% 
    select(hyperpar, covar, mean, sd, CI)
}

# Save summary table for SVC hyperpars
lapply(list("oos_svc", "cl_svc", "haz_svc"),
       get_svc_pars) %>% 
  purrr::reduce(left_join, by = c("hyperpar", "covar")) %>% 
  kable(format = "latex",
        col.names = c("Hyperparameter", "Covariate", 
                      rep(c("Mean", "SD", "95% CI"),3)),
        align = c(rep("l",2),rep("r",9)),
        booktabs = T,
        label = "svcpars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of hyperparameters of spatial varying coefficients of Model 3.") %>%
  add_header_above(.,c(" " = 2, "Outcome: Out of school" = 3, "Outcome: Child labour" = 3, "Outcome: Hazardous work" = 3)) %>% 
  collapse_rows(columns = 1, valign = "top") %>%
  kable_styling(latex_options = c("hold_position","scale_down")) %>% 
  save_kable("output/tables/paper/svcpars.tex")

# Free up memory
rm(spat_clust_fit, covar_clust_fit, svc_clust_fit, svc_clust_coef_pred)
gc()


# Correlations and diff maps ----------------------------------------------

model_predictions <- list(
  "Model 1" = spat_clust_pred,
  "Model 2" = covar_clust_pred,
  "Model 3" = svc_clust_pred
)

model_pairs <- data.frame(
  model_1 = c("Model 1", "Model 1", "Model 2"),
  model_2 = c("Model 2", "Model 3", "Model 3"),
  correlation_label = c(
    "Models 1 and 2",
    "Models 1 and 3",
    "Models 2 and 3"
  ),
  difference_label = c(
    "Model 2 - Model 1",
    "Model 3 - Model 1",
    "Model 3 - Model 2"
  )
)

effect_labels <- c(
  oos_spec = "OOS",
  cl_spec = "CL",
  haz_spec = "HW"
)

prediction_to_sf <- function(pred, effect) {
  
  effect_sf <- pred[[effect]]
  
  if (inherits(effect_sf, "Spatial")) {
    effect_sf <- st_as_sf(effect_sf)
  }
  
  return(effect_sf)
}

model_correlations <- bind_rows(
  lapply(spec_effs, function(effect) {
    
    bind_rows(
      lapply(seq_len(nrow(model_pairs)), function(j) {
        
        model_1 <- prediction_to_sf(
          model_predictions[[model_pairs$model_1[j]]],
          effect
        )
        
        model_2 <- prediction_to_sf(
          model_predictions[[model_pairs$model_2[j]]],
          effect
        )
        
        data.frame(
          outcome = effect_labels[effect],
          comparison = model_pairs$correlation_label[j],
          correlation = cor(
            model_1$mean,
            model_2$mean,
            use = "complete.obs"
          )
        )
      })
    )
  })
)

model_correlations %>%
  mutate(correlation = round(correlation, 3)) %>%
  tidyr::pivot_wider(
    names_from = comparison,
    values_from = correlation
  ) %>%
  kable(
    format = "latex",
    align = "lrrr",
    booktabs = TRUE,
    label = "modelcorrelations",
    caption = "Spatial Pearson correlations between posterior mean outcome-specific spatial effects across models.") %>%
  kable_styling(latex_options = c("hold_position", "scale_down")) %>%
  save_kable("output/tables/paper/model_spatial_correlations.tex")

model_differences <- bind_rows(
  lapply(spec_effs, function(effect) {
    
    bind_rows(
      lapply(seq_len(nrow(model_pairs)), function(j) {
        
        model_1 <- prediction_to_sf(
          model_predictions[[model_pairs$model_1[j]]],
          effect
        )
        
        model_2 <- prediction_to_sf(
          model_predictions[[model_pairs$model_2[j]]],
          effect
        )
        
        model_2 |>
          transmute(
            difference = mean - model_1$mean,
            outcome = effect_labels[effect],
            comparison = model_pairs$difference_label[j]
          )
      })
    )
  })
) |>
  mutate(
    outcome = factor(
      outcome,
      levels = c("OOS", "CL", "HW")
    ),
    comparison = factor(
      comparison,
      levels = model_pairs$difference_label
    )
  )

difference_limit <- max(
  abs(model_differences$difference),
  na.rm = TRUE
)

model_difference_plot <- ggplot() +
  geom_raster(
    data = model_differences,
    aes(
      fill = difference,
      geometry = geometry
    ),
    stat = "sf_coordinates"
  ) +
  geom_sf(
    data = nga_gpz,
    fill = NA,
    linewidth = 0.21
  ) +
  geom_sf_pattern(
    data = not_surveyed_sf,
    aes(pattern = "crosshatch"),
    pattern_density = .01,
    pattern_spacing = 0.037,
    pattern_alpha = 1,
    pattern_size = 0.15,
    pattern_colour = "grey50",
    fill = NA
  ) +
  facet_grid(
    rows = vars(outcome),
    cols = vars(comparison)
  ) +
  scale_fill_gradient2(
    high = "#8c510a",
    mid = "#f5f5f5",
    low = "#01665e",
    midpoint = 0,
    limits = c(-difference_limit, difference_limit),
    na.value = "transparent"
  ) +
  scale_pattern_identity(
    guide = "legend",
    name = "",
    breaks = "crosshatch",
    labels = "Not\nsurveyed"
  ) +
  guides(
    fill = guide_colorbar(order = 1),
    pattern = guide_legend(order = 2)
  ) +
  labs(
    fill = "Difference\nin posterior mean"
  ) +
  coord_sf() +
  theme_bw(base_size = 4.9) +
  theme(
    axis.title = element_blank(),
    axis.text = element_text(size = 4.9),
    strip.text = element_text(size = 5.2),
    legend.key.size = unit(0.5, "lines"),
    legend.text = element_text(size = 4.9),
    legend.title = element_text(size = 5.6)
  )

ggsave(
  "output/plots/paper/sup_mat/model_spec_effect_differences.jpg",
  model_difference_plot,
  height = 12.6,
  width = 14,
  units = "cm",
  dpi = 1200
)

