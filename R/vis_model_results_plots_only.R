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

nga_plot_mask <- st_read(
  "data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp"
) %>%
  st_make_valid() %>%
  st_transform(epsg32632km) %>%
  st_union()

# Read in models and predictions
spat_clust_pred <- readRDS("output/models/csf/spat_pred.rds")

as_prediction_sf <- function(x) {
  if (inherits(x, "Spatial")) {
    st_as_sf(x)
  } else {
    x
  }
}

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

schools_per_pop <- spat_covars_r$schools_per_pop
school_values <- terra::values(schools_per_pop, mat = FALSE)
school_sigma <- unname(quantile(school_values[school_values > 0], 0.10, na.rm = TRUE))
school_limits <- range(school_values, na.rm = TRUE)
school_trans <- scales::pseudo_log_trans(sigma = school_sigma, base = 10)

school_breaks <- school_trans$inverse(seq(school_trans$transform(school_limits[1]),
                                          school_trans$transform(school_limits[2]),
                                          length.out = 5))


schools_p <- ggplot() +
  geom_spatraster(
    data = schools_per_1000,
    maxcell = ncell(schools_per_1000)
  ) +
  scale_fill_distiller(
    palette = "BuPu",
    direction = 1,
    na.value = "transparent",
    trans = school_trans,
    limits = school_limits,
    breaks = school_breaks,
    labels = scales::label_number(accuracy = 0.01),
    guide = guide_colourbar(barwidth = unit(3.5, "cm")),
    name = "Schools within\n2km buffer per\nschool-age pop."
  ) +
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
                       name = "Proportion\nof land covered\nby cropland",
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
       width = 17.5, height = 7, units = "cm", dpi = 1200)

# Spatial effects and prediction plots ------------------------------------

# Functions to plot spatial effects
plot_spat_eff_mean <- function(pred, effect, fill_label) {
  
  pred_sf <- as_prediction_sf(pred[[effect]])
  
  p <- ggplot() +
    geom_raster(
      data = pred_sf,
      aes(fill = mean, geometry = geometry),
      stat = "sf_coordinates"
    ) +
    geom_sf(data = nga_gpz, fill = NA, linewidth = 0.25) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.75, nudge_y = nga_gpz$nudge_y) +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey20",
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
  
  surface_sf <- pred[[prob_effect]]
  
  if (inherits(surface_sf, "Spatial")) {
    surface_sf <- st_as_sf(surface_sf)
  }
  
  # Explicitly mark cells containing predictions
  surface_sf$valid_cell <- 1L
  
  pred_stars <- st_as_stars(
    st_rasterize(surface_sf["mean"])
  )
  
  coverage_stars <- st_as_stars(
    st_rasterize(
      surface_sf["valid_cell"],
      template = pred_stars
    )
  )
  
  invalid_cells <- is.na(coverage_stars$valid_cell) |
    coverage_stars$valid_cell == 0
  
  pred_stars$mean[invalid_cells] <- NA_real_
  
  prob_labels <- c(
    "< 0.025",
    "0.025–0.1",
    "0.1–0.25",
    "0.25–0.75",
    "0.75–0.9",
    "0.9–0.975",
    "≥ 0.975"
  )
  
  pred_stars <- pred_stars %>%
    mutate(
      prob_bin = case_when(
        is.na(mean) ~ NA_character_,
        mean <= 0.025 ~ "< 0.025",
        mean < 0.10 ~ "0.025–0.1",
        mean < 0.25 ~ "0.1–0.25",
        mean < 0.75 ~ "0.25–0.75",
        mean < 0.90 ~ "0.75–0.9",
        mean < 0.975 ~ "0.9–0.975",
        TRUE ~ "≥ 0.975"
      ),
      prob_bin = factor(prob_bin, levels = prob_labels)
    )
  
  p <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = prob_bin)) +
    geom_sf(data = nga_gpz, fill = NA, colour = "grey20", linewidth = 0.25) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.75, nudge_y = nga_gpz$nudge_y, colour = "grey20") +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"),
                    pattern_density = .01,
                    pattern_spacing = 0.037,
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey20",
                    colour = "grey20",
                    fill = NA) +
    scale_fill_manual(
      values = c(
        "< 0.025" = "#c51b7d",
        "0.025–0.1" = "#e9a3c9",
        "0.1–0.25" = "#fde0ef",
        "0.25–0.75" = "#f7f7f7",
        "0.75–0.9" = "#e6f5d0",
        "0.9–0.975" = "#a1d76a",
        "≥ 0.975" = "#4d9221"
      ),
      drop = FALSE,
      na.translate = FALSE,
      na.value = "transparent"
    ) +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_legend(order = 1),
           pattern = guide_legend(override.aes = list(colour = 'grey20',
                                                      pattern_colour = "grey20",
                                                      fill = "white"),
                                  order = 2)) +
    labs(fill = paste("Prob. > 0", fill_label)) +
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
           pattern = guide_legend(override.aes = list(colour = 'grey20',
                                                      pattern_colour = "grey20"),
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
           pattern = guide_legend(override.aes = list(colour = 'grey20',
                                                      pattern_colour = "grey20"),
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
                                   dpi = 600){
  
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
                       "spat_model_spec_effs.jpg", dpi=600)

# save_mean_sd_spec_plot(covar_clust_pred, effs = spec_effs,
#                        labs = spec_labs,
#                        "sup_mat/covar_model_spec_effs.jpg")

# save_mean_sd_spec_plot(svc_clust_pred, effs = spec_effs,
#                        labs = spec_labs,
#                        "sup_mat/svc_model_spec_effs.jpg")


# Save mean and probability > 0 effect plots for all models
save_mean_gt0_spec_plot <- function(pred, effs, labs, filename, 
                                    folder = "output/plots/paper/",
                                    heightcm = 12.6, widthcm = 14,
                                    dpi = 600){
  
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
  
  svc_gt0_pw <- wrap_plots(
    plots,
    ncol = 2,
    guides = "collect"
  ) +
    theme(
      legend.position = "right",
      legend.box = "vertical",
      legend.justification = "top"
    )
  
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

# save_mean_gt0_spec_plot(covar_clust_pred, effs = spec_effs,
#                         labs = spec_labs,
#                         "sup_mat/covar_gt0_prob_spec_effs.jpg")
# 
# save_mean_gt0_spec_plot(svc_clust_pred, effs = spec_effs,
#                         labs = spec_labs,
#                         "sup_mat/svc_model_gt0_spec_effs.jpg")


# Save mean and SD prediction plots for all models
save_mean_sd_pred_plot <- function(pred, effs, labs, filename, 
                                   folder = "output/plots/paper/",
                                   heightcm = 13, widthcm = 14,
                                   dpi = 600){
  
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

# save_mean_sd_pred_plot(covar_clust_pred, effs = pred_effs,
#                        labs = pred_labs,
#                        "sup_mat/covar_model_pred.jpg")
# 
# save_mean_sd_pred_plot(svc_clust_pred, effs = pred_effs,
#                        labs = pred_labs,
#                        "sup_mat/svc_model_pred.jpg")


# SVC coefficient plots ---------------------------------------------------

svc_clust_coef_pred <- readRDS("output/models/csf/svc_coef_pred.rds")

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
                    pattern_colour = "grey20",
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
       dpi = 600)


# Plot prob of SVC coefficient estimates being > 0
plot_svc_gt0 <-  function(covar, pred) {
  
  
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: HW")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: Schools per pop.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  effect <- paste0("prob_", gsub("_svc", "", covar), "_gt0")
  
  effect_sf <- pred[[effect]] %>%
    mutate(
      prob_bin = cut(
        mean,
        breaks = c(-Inf, 0.025, 0.1, 0.25, 0.75, 0.9, 0.975, Inf),
        labels = c(
          "< 0.025",
          "0.025–0.1",
          "0.1–0.25",
          "0.25–0.75",
          "0.75–0.9",
          "0.9–0.975",
          "≥ 0.975"
        ),
        right = FALSE
      )
    )
  
  ggplot() +
    geom_raster(data = effect_sf, aes(fill = prob_bin, geometry = geometry), 
                stat = "sf_coordinates", show.legend=c(fill=T)) +
    geom_sf(data = nga_gpz, fill = NA, linewidth = 0.21) +
    geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.4, nudge_y = nga_gpz$nudge_y) +
    geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
                    pattern_density = .01, 
                    pattern_spacing = 0.037, 
                    pattern_alpha = 1,
                    pattern_size = 0.15,
                    pattern_colour = "grey20",
                    fill = NA) +
    scale_fill_manual(
      values = c(
        "< 0.025" = "#c51b7d",
        "0.025–0.1" = "#e9a3c9",
        "0.1–0.25" = "#fde0ef",
        "0.25–0.75"  = "#f7f7f7",
        "0.75–0.9" = "#e6f5d0",
        "0.9–0.975" = "#a1d76a",
        "≥ 0.975" = "#4d9221"
      ),
      drop = FALSE,
      na.value = "transparent"
    ) +
    scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
    guides(fill = guide_legend(order = 1),
           pattern = guide_legend(override.aes = list(pattern_spacing = 0.0296,
                                                      pattern_size = 0.12,
                                                      colour = 'grey20',
                                                      fill = "white",
                                                      pattern_colour = "grey20"),
                                  order = 2)) +
    coord_sf() +
    labs(x = var_lab, y = outcome_lab, fill = "Prob.\ncoef. > 0") + 
    theme_bw(base_size = 3.9) +
    theme(axis.title = element_text(size = 6.16),
          axis.text = element_text(size = 3.9),
          legend.key.size = unit(0.4, "lines"),
          legend.text = element_text(size = 3.9),
          legend.title = element_text(size = 4.5))
}

svc_gt0_plots <- lapply(svc_coef_effs,
                        plot_svc_gt0, svc_clust_coef_pred)

svc_gt0_pw <- wrap_plots(
  svc_gt0_plots,
  ncol = 3,
  axes = "collect",
  axis_titles = "collect",
  guides = "collect"
) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.justification = "top"
  )

ggsave("output/plots/paper/svc_coefs_gt0.jpg",
       svc_gt0_pw,
       height = 8.4, width = 14, units = "cm",
       dpi = 600)


# # Plot 95% CI of SVC coefficient estimates
# plot_svc_range95 <-  function(covar, pred) {
#   outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
#                            substr(covar,1,2) == "cl" ~ "Outcome: CL",
#                            substr(covar,1,3) == "haz" ~ "Outcome: HW")
#   
#   var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
#                        grepl("schools", covar) ~ "Var: School per pop.",
#                        grepl("cropland", covar) ~ "Var: Cropland")
#   
#   covar_sf <- pred[[covar]] %>% 
#     mutate(range95 = q0.975 - q0.025)
#   
#   ggplot() +
#     geom_raster(data = covar_sf, aes(fill = range95, geometry = geometry), 
#                 stat = "sf_coordinates") +
#     geom_sf(data = nga_gpz, fill = NA, colour = "white", linewidth = 0.21) +
#     geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.4, nudge_y = nga_gpz$nudge_y, colour = "white") +
#     geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
#                     pattern_density = .01, 
#                     pattern_spacing = 0.037, 
#                     pattern_alpha = 1,
#                     pattern_size = 0.15,
#                     fill = NA,
#                     pattern_colour = "white",
#                     colour = "white") +
#     scale_fill_viridis_c() +
#     scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
#     guides(fill = guide_colorbar(order = 1),
#            pattern = guide_legend(override.aes = list(pattern_spacing = 0.0296,
#                                                       pattern_size = 0.12),
#                                   order = 2)) +
#     coord_sf() +
#     labs(x = var_lab, y = outcome_lab, fill = "95% CI\nrange") + 
#     theme_bw(base_size = 3.9) +
#     theme(axis.title = element_text(size = 6.16),
#           axis.text = element_text(size = 3.9),
#           legend.key.size = unit(0.4, "lines"),
#           legend.text = element_text(size = 3.9),
#           legend.title = element_text(size = 4.5))
# }
# 
# svc_range95_plots <- lapply(svc_coef_effs,
#                             plot_svc_range95, svc_clust_coef_pred)
# 
# svc_range95_pw <- wrap_plots(svc_range95_plots, nrow = 3, axes = "collect")
# 
# ggsave("output/plots/paper/svc_coefs_range95.jpg",
#        svc_range95_pw,
#        height = 8.4, width = 14, units = "cm",
#        dpi = 600)
# 
# # Plot whether 95% CI of SVC coefficient estimates contains 0
# plot_svc_range95_tf <-  function(covar, pred) {
#   outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
#                            substr(covar,1,2) == "cl" ~ "Outcome: CL",
#                            substr(covar,1,3) == "haz" ~ "Outcome: HW")
#   
#   var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
#                        grepl("schools", covar) ~ "Var: School per pop.",
#                        grepl("cropland", covar) ~ "Var: Cropland")
#   
#   covar_sf <- pred[[covar]] %>% 
#     mutate(range95 = ifelse(sign(q0.975) == sign(q0.025), q0.975 - q0.025, NA))
#   
#   ggplot() +
#     gg(data = covar_sf, aes(fill = range95), geom = "tile", colour = NA) +
#     geom_sf(data = nga_gpz, fill = NA, linewidth = 0.21) +
#     geom_sf_text(data = nga_gpz, aes(label = lbl), size = 1.4, nudge_y = nga_gpz$nudge_y) +
#     geom_sf_pattern(data = not_surveyed_sf, aes(pattern = "crosshatch"), 
#                     pattern_density = .01, 
#                     pattern_spacing = 0.037, 
#                     pattern_alpha = 1,
#                     pattern_size = 0.15,
#                     pattern_colour = "grey20",
#                     fill = NA) +
#     coord_sf() +
#     scale_pattern_identity(guide = "legend", name = "", breaks = c("crosshatch"), labels = "Not\nsurveyed") +
#     guides(fill = guide_colorbar(order = 1),
#            pattern = guide_legend(override.aes = list(pattern_spacing = 0.0296,
#                                                       pattern_size = 0.12),
#                                   order = 2)) +
#     labs(x = var_lab, y = outcome_lab, fill = "95% CI\nrange") + 
#     theme_bw(base_size = 3.9) +
#     theme(axis.title = element_text(size = 6.16),
#           axis.text = element_text(size = 3.9),
#           legend.key.size = unit(0.4, "lines"),
#           legend.text = element_text(size = 3.9),
#           legend.title = element_text(size = 4.5))
# }
# 
# svc_range95_tf_plots <- lapply(svc_coef_effs,
#                                plot_svc_range95_tf, svc_clust_coef_pred)
# 
# svc_range95_tf_pw <- wrap_plots(svc_range95_tf_plots, nrow = 3, axis_titles = "collect")
# 
# ggsave("output/plots/model_results/clust_lwq_svc_model/svc_coefs_range95_tf.jpg",
#        svc_range95_tf_pw,
#        height = 8.4, width = 14, units = "cm",
#        dpi = 600)



