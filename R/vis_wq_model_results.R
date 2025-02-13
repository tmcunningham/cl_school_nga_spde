library(ggplot2)
library(inlabru)
library(INLA)
library(sf)
library(stars)
library(dplyr)
library(terra)
library(tidyterra)
library(egg)
library(kableExtra)
library(stringr)
library(patchwork)

# Define CRS based on https://epsg.io/32632 but with units set to be km
epsg32632km <- "+proj=utm +zone=33 +datum=WGS84 +units=km +no_defs +type=crs"

options(scipen = 999)

# Read in spatial covariates raster
spat_covars_r <- rast("output/data/spatial_covariate_1km_raster.tif")

# Function to plot spatial covariates
plot_spat_covars <- function(raster, layer, breaks = NULL, fill_label,
                             transf = NULL, maxcell = ncell(raster)) {
  
  ggplot() +
    geom_spatraster(data = raster[[layer]],
                    maxcell = maxcell) +
    {if(!is.null(transf))scale_fill_terrain_c(na.value = "transparent", 
                         trans = transf, 
                         breaks = breaks,
                         name = fill_label)
      } +
    {if(is.null(transf))
      scale_fill_terrain_c(na.value = "transparent",
                           breaks = breaks,
                           name = fill_label)
      } +
    theme(axis.title = element_blank(),
          rect = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),
          legend.position = "bottom",
          text = element_text(size = 10))
}

# Plot spatial covariates
pop_dens_p <- plot_spat_covars(spat_covars_r, "pop_dens", breaks = c(0,5,50,500,5000,50000), 
                               fill_label = "Population\ndensity", transf = "log1p")

ggsave("output/plots/paper/log_pop_dens.png", pop_dens_p)

schools_pop_p <- plot_spat_covars(spat_covars_r, "schools_per_pop", breaks = c(0, 1, 3, 9),
                                  fill_label = "Schools \nwithin 2km\nper school age\npopulation", 
                                  transf = "log1p")

ggsave("output/plots/paper/schools_per_pop.png", schools_pop_p)

cropland_p <- plot_spat_covars(spat_covars_r, "cropland_prop", breaks = c(0, .25, .5, .75, 1),
                               fill_label = "Cropland\nproportion")

ggsave("output/plots/paper/cropland.png", cropland_p)

g <- ggarrange(pop_dens_p, schools_pop_p, cropland_p, nrow = 1)

ggsave("output/plots/paper/geospat_covars.png", g, height = 3, width = 10)

# Read in Nigeria boundary data
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_transform(epsg32632km) %>%
  st_geometry() %>% 
  st_union() %>% 
  nngeo::st_remove_holes()


nga_gpz <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries2.shp",
                      crs = 4326) %>%
  st_transform(epsg32632km) %>%
  st_geometry()


# Read in models and predictions
# spat_fit <- readRDS("output/models/mesh2_wp_lwq_spat_fit.rds")
# spat_pred <- readRDS("output/models/mesh2_wp_lwq_spat_pred.rds")
# covar_fit <- readRDS("output/models/mesh2_wp_lwq_covar_fit.rds")
# covar_pred <- readRDS("output/models/mesh2_wp_lwq_covar_pred.rds")
# svc_fit <- readRDS("output/models/lwq_svc_fit.rds")
# svc_pred <- readRDS("output/models/lwq_svc_pred.rds")
# ind_fit <- readRDS("output/models/lwq_ind_fit.rds")
# ind_pred <- readRDS("output/models/lwq_ind_pred.rds")

spat_clust_fit <- readRDS("output/models/final_models/spat_fit.rds")
covar_clust_fit <- readRDS("output/models/final_models/covar_fit.rds")
svc_clust_fit <- readRDS("output/models/final_models/svc_fit.rds")

spat_clust_pred <- readRDS("output/models/final_models/spat_pred.rds")
covar_clust_pred <- readRDS("output/models/final_models/covar_pred.rds")
svc_clust_pred <- readRDS("output/models/final_models/svc_pred.rds")

svc_clust_coef_pred <- readRDS("output/models/final_models/svc_coef_pred.rds")

# Nigeria bounding box and aspect ratio for plots
nga_bbox <- st_bbox(nga_boundary)
ratio <- unname((nga_bbox$ymax - nga_bbox$ymin)/(nga_bbox$xmax - nga_bbox$xmin))


# Plot spatial effects
save_spat_eff_plot <- function(pred, effect, fill_label, out_folder) {
  
  pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  
  p_mean <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    scale_fill_gradient2(high = "#d7191c", mid = "#ffffbf", low =  "#2c7bb6",
                         na.value = "transparent") +
    labs(fill = paste("Mean", fill_label)) +
    theme(axis.title = element_blank(),
          rect = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank())
  
  ggsave(paste0("output/plots/model_results/",  out_folder, "/mean_", effect, ".png"), 
         p_mean,
         dpi = 1000)
  
  p_sd <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = sd)) +
    scale_fill_viridis_c(na.value = "transparent") +
    labs(fill = paste("SD", fill_label)) +
    theme(axis.title = element_blank(),
          rect = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank())
  
  ggsave(paste0("output/plots/model_results/", out_folder, "/sd_", effect,".png"), 
         p_sd,
         dpi = 1000)
   
}

spat_eff_df <- data.frame(eff = c("lwq_spat",
                                  "oos_spat", "cl_spat", "haz_spat", 
                                  "oos_spec", "cl_spec", "haz_spec"),
                          lab = c("lowest WQ\nshared spatial\neffect",
                                  "total OOS\nspatial effect", "total CL\nspatial effect", "total\nhazardous\nwork spatial\neffect",
                                  "OOS\nspecific spatial\neffect", "CL\nspecific spatial\neffect", "hazardous\nwork specific\nspatial effect"))


pred_list <- list(list(spat_clust_pred,"clust_lwq_spatial_only_model"),
                  list(covar_clust_pred, "clust_lwq_covar_model"),
                  list(svc_clust_pred, "clust_lwq_svc_model"))



for (i in 1:length(pred_list)) {
  obj <- pred_list[[i]][[1]]
  model_name <- pred_list[[i]][[2]]
  
  for(j in 1:nrow(spat_eff_df)) {
    eff <- spat_eff_df$eff[j]
    lab <- spat_eff_df$lab[j]
    
    save_spat_eff_plot(obj, eff, lab, model_name)
  }
}


plot_spat_eff_mean <- function(pred, effect, fill_label) {
  
  pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  
  p <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    geom_sf(data = nga_gpz, fill = NA) +
    scale_fill_gradient2(high = "#d7191c", mid = "#ffffbf", low =  "#2c7bb6",
                         na.value = "transparent") +
    labs(fill = paste("Mean", fill_label)) +
    coord_sf() +
    theme_bw() +
    theme(axis.title = element_blank(),
          legend.key.size = unit(0.7, "lines"),
          legend.text = element_text(size = 7),
          legend.title = element_text(size = 8))
             # rect = element_blank(),
             # axis.text = element_blank(),
             # axis.ticks = element_blank(),
             # panel.grid = element_blank())
  
  return(p)
}

plot_spat_eff_sd <- function(pred, effect, fill_label) {
  
  pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  
  ggplot() +
    geom_stars(data = pred_stars, aes(fill = sd)) +
    geom_sf(data = nga_gpz, fill = NA) +
    scale_fill_viridis_c(na.value = "transparent") +
    labs(fill = paste("SD", fill_label)) +
    coord_sf() +
    theme_bw() +
    theme(axis.title = element_blank(),
          legend.key.size = unit(0.7, "lines"),
          legend.text = element_text(size = 7),
          legend.title = element_text(size = 8))
  # rect = element_blank(),
  # axis.text = element_blank(),
  # axis.ticks = element_blank(),
  # panel.grid = element_blank())
  
}

plot_spat_pred_mean <- function(pred, effect, fill_label) {
  
  pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  
  p <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    geom_sf(data = nga_gpz, fill = NA) +
    scale_fill_viridis_c(option = "magma", na.value = "transparent") +
    labs(fill = paste("Mean", fill_label)) +
    coord_sf() +
    theme_bw() +
    theme(axis.title = element_blank(),
          legend.key.size = unit(0.7, "lines"),
          legend.text = element_text(size = 7),
          legend.title = element_text(size = 8))
  # rect = element_blank(),
  # axis.text = element_blank(),
  # axis.ticks = element_blank(),
  # panel.grid = element_blank())
  
  return(p)
}


# Plot mean and SD spec effect for all models
save_mean_sd_spec_plot <- function(pred, effs, labs, filename, 
                              folder = "output/plots/paper/",
                              heightcm = 20, widthcm = 20){
  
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
         units = "cm")
}

spec_effs <- c("oos_spec", "cl_spec", "haz_spec")
spec_labs <- c("OOS\nspecific spatial\neffect", 
               "CL\nspecific spatial\neffect", 
               "hazardous\nwork specific\nspatial effect")

save_mean_sd_spec_plot(spat_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "spat_model_spec_effs.png")

save_mean_sd_spec_plot(covar_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "covar_model_spec_effs.png")

save_mean_sd_spec_plot(svc_clust_pred, effs = spec_effs,
                       labs = spec_labs,
                       "svc_model_spec_effs.png")

save_mean_sd_pred_plot <- function(pred, effs, labs, filename, 
                                   folder = "output/plots/paper/",
                                   heightcm = 20, widthcm = 20){
  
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
         units = "cm")
}

pred_effs <- c("pred_oos", "pred_cl", "pred_haz")
pred_labs <- c("predicted\nOOS risk", 
               "predicted\nCL risk", 
               "predicted\nhaz. work\nrisk")

save_mean_sd_pred_plot(spat_clust_pred, effs = pred_effs,
                       labs = pred_labs,
                       "spat_model_pred.png")

save_mean_sd_pred_plot(covar_clust_pred, effs = pred_effs,
                       labs = pred_labs,
                       "covar_model_pred.png")

save_mean_sd_pred_plot(svc_clust_pred, effs = pred_effs,
                       labs = pred_labs,
                       "svc_model_pred.png")





pred_df <- data.frame(eff = c("pred_oos", "pred_cl", "pred_haz"),
                          lab = c("predicted\nOOS risk", 
                                  "predicted\nCL risk", 
                                  "predicted\nhaz. work\nrisk"))


# Plot mean and SD predictions for spat model
spat_pred_plots <- list()
pred <- spat_clust_pred

for(j in 1:nrow(pred_df)) {
  eff <- pred_df$eff[j]
  lab <- pred_df$lab[j]
  
  p1 <- plot_spat_pred_mean(pred, eff, lab)
  p2 <- plot_spat_eff_sd(pred, eff, lab)
  spat_pred_plots[[length(spat_pred_plots) + 1]] <- p1
  spat_pred_plots[[length(spat_pred_plots) + 1]] <- p2
}

pred_pw <- wrap_plots(spat_pred_plots, nrow = 3)

ggsave("output/gisruk/abstract/spat_model_preds.png",
       pred_pw,
       height = 20,
       width = 20,
       units = "cm")





# Plot mean spec effect for all models
spec_eff_mean_plots <- list()

for (pred in list(spat_clust_pred, covar_clust_pred, svc_clust_pred)) {
  
  for(j in 1:nrow(spec_eff_df)) {
    eff <- spec_eff_df$eff[j]
    lab <- spec_eff_df$lab[j]
    
    p <- plot_spat_eff_mean(pred, eff, lab)
    
    spec_eff_mean_plots[[length(spec_eff_mean_plots) + 1]] <- p
  }
}

wrap_plots(spec_eff_mean_plots, ncol = 3, nrow = 3)

ggsave("output/plots/model_results/all_models_mean_spec_effs.png")


# Plot predictions
save_pred_plot <- function(pred, effect, fill_label, out_folder, pal) {
  
  pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  
  p_mean <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    scale_fill_distiller(palette = pal, 
                         na.value = "transparent", 
                         limits = c(0, 1)) +
    labs(fill = paste("Mean", fill_label)) +
    theme(axis.title = element_blank(),
          rect = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank())
  
  ggsave(paste0("output/plots/model_results/",  out_folder, "/mean_", effect, ".png"), p_mean)
  
  p_sd <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = sd)) +
    scale_fill_viridis_c(na.value = "transparent") +
    labs(fill = paste("SD", fill_label)) +
    theme(axis.title = element_blank(),
          rect = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank())
  
  ggsave(paste0("output/plots/model_results/", out_folder, "/sd_", effect,".png"), p_sd)
  
}

pred_eff_df <- data.frame(eff = c("pred_oos","pred_cl", "pred_haz"),
                          lab = c("predicted\nOOS risk", "predicted\nCL risk", "predicted\nhazardous\nwork risk"),
                          pal = c("YlGn", "YlGnBu", " YlOrRd"))


for (i in 1:length(pred_list)) {
  obj <- pred_list[[i]][[1]]
  model_name <- pred_list[[i]][[2]]
  
  for(j in 1:nrow(pred_eff_df)) {
    eff <- pred_eff_df$eff[j]
    lab <- pred_eff_df$lab[j]
    pal <- pred_eff_df$pal[j]
    
    save_pred_plot(obj, eff, lab, model_name, pal)
  }
}


# SVC coefficient plots ---------------------------------------------------


# Plot SVC coefficient estimates
plot_svc_mean <-  function(covar, pred) {
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: Haz. work")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: School avail.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  ggplot() +
    geom_raster(data = pred[[covar]], aes(fill = mean, geometry = geometry), 
                stat = "sf_coordinates") +
    geom_sf(data = nga_gpz, fill = NA) +
    scale_fill_gradient2(high = "#d7191c", mid = "#ffffbf", low =  "#2c7bb6",
                         na.value = "transparent") +
    coord_sf() +
    theme_bw() +
    labs(x = var_lab, y = outcome_lab, fill = "Mean") + 
    theme(
          legend.key.size = unit(0.7, "lines"),
          legend.text = element_text(size = 7),
          legend.title = element_text(size = 8))
}

svc_mean_plots <- lapply(names(svc_clust_coef_pred),
                         plot_svc_mean, svc_clust_coef_pred)

svc_mean_pw <- wrap_plots(svc_mean_plots, nrow = 3, axis_titles = "collect")

ggsave("output/plots/paper/svc_coefs_mean.png",
       svc_mean_pw,
       height = 20, width = 25, units = "cm")


# Plot SVC coefficient estimates
plot_svc_range95 <-  function(covar, pred) {
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: Haz. work")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: School avail.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  covar_sf <- pred[[covar]] %>% 
    mutate(range95 = q0.975 - q0.025)
  
  ggplot() +
    geom_raster(data = covar_sf, aes(fill = range95, geometry = geometry), 
              stat = "sf_coordinates") +
    geom_sf(data = nga_gpz, fill = NA) +
    scale_fill_viridis_c() +
    coord_sf() +
    theme_bw() +
    labs(x = var_lab, y = outcome_lab, fill = "95% CI\nrange") + 
    theme(
      legend.key.size = unit(0.7, "lines"),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8))
}

svc_range95_plots <- lapply(names(svc_clust_coef_pred),
                            plot_svc_range95, svc_clust_coef_pred)

svc_range95_pw <- wrap_plots(svc_range95_plots, nrow = 3, axis_titles = "collect")

ggsave("output/plots/paper/svc_coefs_range95.png",
       svc_range95_pw,
       height = 20, width = 25, units = "cm")

# Plot SVC coefficient estimates
plot_svc_range95_tf <-  function(covar, pred) {
  outcome_lab <- case_when(substr(covar,1,3) == "oos" ~ "Outcome: OOS",
                           substr(covar,1,2) == "cl" ~ "Outcome: CL",
                           substr(covar,1,3) == "haz" ~ "Outcome: Haz. work")
  
  var_lab <- case_when(grepl("pop_dens", covar) ~ "Var: Pop. dens.",
                       grepl("schools", covar) ~ "Var: School avail.",
                       grepl("cropland", covar) ~ "Var: Cropland")
  
  covar_sf <- pred[[covar]] %>% 
    mutate(range95 = ifelse(sign(q0.975) == sign(q0.025), q0.975 - q0.025, NA))
  
  ggplot() +
    gg(data = covar_sf, aes(fill = range95), geom = "tile", colour = NA) +
    geom_sf(data = nga_gpz, fill = NA) +
    coord_sf() +
    theme_bw() +
    labs(x = var_lab, y = outcome_lab, fill = "95% CI\nrange") + 
    theme(
      legend.key.size = unit(0.7, "lines"),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8))
}

svc_range95_tf_plots <- lapply(names(svc_clust_coef_pred),
                               plot_svc_range95_tf, svc_clust_coef_pred)

svc_range95_tf_pw <- wrap_plots(svc_range95_tf_plots, nrow = 3, axis_titles = "collect")

ggsave("output/plots/model_results/clust_lwq_svc_model/svc_coefs_range95_tf.png",
       svc_range95_tf_pw,
       height = 20, width = 23, units = "cm")




# Covariate table ---------------------------------------------------------

# Save geospat covars table
covar_clust_fit$summary.fixed %>% 
  tibble::rownames_to_column("geospat_covar") %>% 
  filter(!grepl("Intercept*", geospat_covar)) %>% 
  tidyr::separate_wider_delim(geospat_covar,"_",names = c("outcome", "geospat_covar"), too_many = "merge") %>% 
  select(outcome, geospat_covar, mean, sd, `0.025quant`, `0.975quant`) %>% 
  arrange(geospat_covar) %>% 
  write.csv("output/tables/lwq_geospat_covar_model_coefs.csv",
            row.names = F)

# # Save mutilevel individual covars table
# bind_rows(ind_fit$summary.random$oos_fixed %>% mutate(outcome = "OOS"),
#           ind_fit$summary.random$cl_fixed %>% mutate(outcome = "CL"),
#           ind_fit$summary.random$haz_fixed %>% mutate(outcome = "Haz. work")) %>% 
#   select(outcome, covariate = ID, mean, sd, `0.025quant`, `0.975quant`) %>% 
#   mutate(outcome = factor(outcome, levels = c("OOS", "CL", "Haz. work"), ordered = T)) %>% 
#   arrange(covariate, outcome) %>% 
#   filter(covariate != "(Intercept)")%>% 
#   write.csv("output/tables/lwq_ind_covar_model_coefs.csv",
#             row.names = F)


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
         CI = paste0("(",`0.025quant`, ", ", `0.975quant`,")")) %>% 
  select(outcome, var, mean, sd, CI) %>% 
  filter(outcome != "lwq") %>% 
  tidyr::pivot_wider(id_cols = var,names_from = outcome, values_from = c(mean, sd, CI)) %>% 
  select(var, paste(rep(c("mean", "sd", "CI"),3), c(rep("oos",3),rep("cl",3), rep("haz",3)), sep = "_")) %>% 
  mutate(var = case_when(var == "pop_dens" ~ "Population density",
                         var == "schools" ~ "School availability",
                         var == "cropland" ~ "Cropland proportion",
                         TRUE ~ var)) %>% 
  kable(format = "latex", 
        col.names = c("Covariate", 
                      rep(c("Mean", "SD", "95% CI"),3)),
        booktabs = T,
        label = "covars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of geospatial covariates in the geospatial model.") %>%
  add_header_above(.,c(" " = 1, "Out of school" = 3, "Child labour hours" = 3,
                       "Hazardous work" = 3)) %>%
  collapse_rows(columns = c(1), valign = "middle")%>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/geospat_covars.tex")
  

# # Function to create table of individual covariate results for one outcome
# prep_ind_covars <- function(table, dp = 4){
#   table %>% 
#     select(mean, sd, `0.025quant`, `0.975quant`) %>% 
#     mutate(across(where(is.numeric), ~round(.x, dp)),
#            CI = paste0("(",`0.025quant`, ", ", `0.975quant`,")")) %>%
#     select(-c(`0.025quant`, `0.975quant`))
# }
# 
# # Create kable table for individual covariate results for all outcomes
# lapply(X = ind_fit$summary.random[c("oos_fixed", "cl_fixed", "haz_fixed")],
#        FUN = prep_ind_covars) %>% 
#   bind_cols(covar = ind_fit$summary.random$oos_fixed$ID, .) %>% 
#   kable(format = "latex", 
#         col.names = c("Covariate", 
#                      rep(c("Mean", "SD", "95% CI"),3)),
#         booktabs = T,
#         label = "indcovars",
#         caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of individual-level covariates in the multilevel model.") %>%
#   add_header_above(.,c(" " = 1, "Out of school" = 3, "Child labour hours" = 3,
#                        "Hazardous work" = 3)) %>%
#   collapse_rows(columns = c(1), valign = "middle")%>%
#   kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
#   save_kable("output/tables/paper/ind_covars.tex")


# DIC/WAIC table ----------------------------------------------------------

get_fitm <- function(fit, measure = "dic") {
  
  if (measure =="cpo") {
    -sum(log(fit[[measure]][[measure]][rm_idx]))
  }
  else if (measure == "mlik") {
    fit[[measure]][[1]]
  }
  else {
    sum(fit[[measure]][[paste0("local.", measure)]][rm_idx])
  }
}

getfit <- function(fit) {
  fam <- fit$dic$family
  data.frame(dic = tapply(fit$dic$local.dic, fam, sum), 
             waic = tapply(fit$waic$local.waic, fam, sum), 
             cpo = tapply(fit$cpo$cpo, fam, 
                          function(x) - sum(log(x))))
}

getfit(spat_clust_fit)


rbind(none = getfit(spat_clust_fit), 
      covar = getfit(covar_clust_fit), 
      svc = getfit(svc_clust_fit)) %>% 
  tibble::rownames_to_column(var = "model") %>% 
  tidyr::separate_wider_delim(model, ".", names = c("model", "outcome")) %>% 
  mutate(outcome = factor(as.numeric(outcome), levels = 1:4, 
                          labels = c("LWQ", "OOS", "CL", "Haz. work")),
         model = factor(model, levels = c("none", "covar", "svc"),
                        labels = c("1 (no covariates)", "2 (linear)", "3 (SVC)"))) %>% 
  arrange(outcome,model) %>% 
  select(Outcome = outcome, Model = model, DIC = dic, WAIC = waic, CPO = cpo) %>% 
  kable(format = "latex",
        booktabs = T,
        label = "sepdicwaic",
        caption = "DIC, WAIC and CPO measures of model fit for all three models for each outcome variable: children in the lowest wealth quintile (LWQ), children out of school (OOS), children in child labour (CL), and children in hazardous work (Haz. work).") %>%
  collapse_rows(columns = 1, valign = "top") %>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/sep_dic_waic.tex")



data.frame(Model = c("Model 1 (no covariates)", "Model 2 (linear)", "Model 3 (SVC)"),
           DIC = unlist(lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit), get_fitm)),
           WAIC = unlist(lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit), get_fitm, "waic")),
           CPO = unlist(lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit), get_fitm, "cpo")),
           MLIK = unlist(lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit), get_fitm, "mlik")),
           `DIC adj.` = unlist(lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit), get_fitm, "dic", rm_lwq = T)),
           `WAIC adj.` = unlist(lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit), get_fitm, "waic", rm_lwq = T)),
           `CPO adj.` = unlist(lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit), get_fitm, "cpo", rm_lwq = T))) %>% 
  kable(format = "latex",
        booktabs = T,
        label = "dicwaic",
        caption = "Dirichlet information criterion (DIC) and Watanabe–Akaike information criterion (WAIC) for all three models.") %>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/dic_waic.tex")



# Hyperpar tables ---------------------------------------------------------

get_hyperpar_table <- function(fit) {
  fit$summary.hyperpar %>% 
    tibble::rownames_to_column() %>% 
    filter(!grepl("svc", rowname)) %>% 
    tidyr::separate_wider_delim(rowname, " for ", 
                                names = c("hyperpar", "outcome")) %>%
    mutate(across(where(is.numeric), ~round(.x, 4)),
           CI = paste0("(",`0.025quant`, ", ", `0.975quant`,")"),
           outcome = case_when(grepl("lwq_", outcome) ~ "LWQ",
                               grepl("oos_", outcome) ~ "OOS",
                               grepl("cl_", outcome) ~ "CL",
                               grepl("haz_", outcome) ~ "Haz. work"),
           hyperpar = factor(hyperpar, levels = c("Range","Stdev","Precision"),
                             labels = c("SPDE range", 
                                        "SPDE std. dev.", 
                                        "Random eff. precision"))) %>% 
    arrange(hyperpar) %>% 
    select(hyperpar, outcome, mean, sd, CI)
}

lapply(list(spat_clust_fit, covar_clust_fit, svc_clust_fit),
       get_hyperpar_table) %>% 
  purrr::reduce(left_join, by = c("hyperpar", "outcome")) %>% 
  kable(format = "latex",
        col.names = c("Hyperparameter", "Outcome", 
                      rep(c("Mean", "SD", "95% CI"),3)),
        booktabs = T,
        label = "hyperpars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of hyperparameters of random effects for all three models.") %>%
  add_header_above(.,c(" " = 2, "Model 1 (no covariates)" = 3, "Model 2 (linear)" = 3,
                       "Model 3 (SVC)" = 3)) %>% 
  collapse_rows(columns = 1, valign = "top") %>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/hyperpars.tex")


get_hyperpar_table(spat_clust_fit) %>% 
  kable(format = "latex",
        col.names = c("Hyperparameter", "Outcome", 
                      "Mean", "SD", "95% CI"),
        booktabs = T,
        label = "hyperpars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of hyperparameters of random effects for all outcomes.") %>% 
  collapse_rows(columns = 1, valign = "top") %>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/gisruk/abstract/spat_hyperpars.tex")


get_svc_pars <- function(outcome) {
  svc_clust_fit$summary.hyperpar %>% 
    filter(grepl(outcome, rownames(.))) %>% 
    tibble::rownames_to_column() %>% 
    tidyr::separate_wider_delim(rowname, " for ", names = c("hyperpar", "out_covar")) %>% 
    mutate(covar = case_when(grepl("pop_dens", out_covar) ~ "Pop. dens.",
                             grepl("schools", out_covar) ~ "Schools per pop.",
                             grepl("cropland", out_covar) ~ "Cropland")) %>%
    mutate(across(where(is.numeric), ~round(.x, 4)),
           CI = paste0("(",`0.025quant`, ", ", `0.975quant`,")"),
           hyperpar = factor(hyperpar, levels = c("Range","Stdev"),
                             labels = c("Range", 
                                        "Std. dev."))) %>% 
    arrange(hyperpar) %>% 
    select(hyperpar, covar, mean, sd, CI)
}

lapply(list("oos_svc", "cl_svc", "haz_svc"),
       get_svc_pars) %>% 
  purrr::reduce(left_join, by = c("hyperpar", "covar")) %>% 
  kable(format = "latex",
        col.names = c("Hyperparameter", "Covariate", 
                      rep(c("Mean", "SD", "95% CI"),3)),
        booktabs = T,
        label = "svcpars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of hyperparameters of spatial varying coefficients of Model 3.") %>%
  add_header_above(.,c(" " = 2, "Out of school" = 3, "Child labour" = 3,
                       "Hazardous work" = 3)) %>% 
  collapse_rows(columns = 1, valign = "top") %>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/svcpars.tex")


# Visualise distributions of covariate fixed coefs

ggplot() +
  geom_line(data = covar_clust_fit$marginals.fixed$oos_pop_dens, aes(x=x, y=y, color = "OOS")) +
  geom_line(data = covar_clust_fit$marginals.fixed$cl_pop_dens, aes(x=x, y=y, color = "CL")) +
  geom_line(data = covar_clust_fit$marginals.fixed$haz_pop_dens, aes(x=x, y=y, color = "Haz. work"))
  

ggplot() +
  geom_line(data = covar_clust_fit$marginals.fixed$oos_schools, aes(x=x, y=y, color = "OOS")) +
  geom_line(data = covar_clust_fit$marginals.fixed$cl_schools, aes(x=x, y=y, color = "CL")) +
  geom_line(data = covar_clust_fit$marginals.fixed$haz_schools, aes(x=x, y=y, color = "Haz. work"))

ggplot() +
  geom_line(data = covar_clust_fit$marginals.fixed$oos_cropland, aes(x=x, y=y, color = "OOS")) +
  geom_line(data = covar_clust_fit$marginals.fixed$cl_cropland, aes(x=x, y=y, color = "CL")) +
  geom_line(data = covar_clust_fit$marginals.fixed$haz_cropland, aes(x=x, y=y, color = "Haz. work"))




