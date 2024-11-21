library(ggplot2)
library(inlabru)
library(INLA)
library(sf)
library(stars)
library(dplyr)


# Read in Nigeria boundary data
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_union() %>% 
  st_geometry() 

# Read in models and predictions
spat_fit <- readRDS("output/models/lwq_spat_fit.rds")
spat_pred <- readRDS("output/models/lwq_spat_pred.rds")
covar_fit <- readRDS("output/models/lwq_covar_fit.rds")
covar_pred <- readRDS("output/models/lwq_covar_pred.rds")
ind_fit <- readRDS("output/models/lwq_ind_fit.rds")
ind_pred <- readRDS("output/models/lwq_ind_pred.rds")

# Plot spatial effects
save_spat_eff_plot <- function(pred, effect, fill_label, out_folder) {
  
  pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  
  p_mean <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    scale_fill_viridis_c(na.value = "transparent") +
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

spat_eff_df <- data.frame(eff = c("lwq_spat",
                                  "oos_spat", "cl_spat", "haz_spat", 
                                  "oos_spec", "cl_spec", "haz_spec"),
                          lab = c("lowest WQ\nshared spatial\neffect",
                                  "total OOS\nspatial effect", "total CL\nspatial effect", "total\nhazardous\nwork spatial\neffect",
                                  "OOS\nspecific spatial\neffect", "CL\nspecific spatial\neffect", "hazardous\nwork specific\nspatial effect"))


pred_list <- list(list(spat_pred,"lwq_spatial_only_model"),
                  list(covar_pred, "lwq_geospat_covar_model"),
                  list(ind_pred, "lwq_ind_covar_model"))

for (i in 1:length(pred_list)) {
  obj <- pred_list[[i]][[1]]
  model_name <- pred_list[[i]][[2]]
  
  for(j in 1:nrow(spat_eff_df)) {
    eff <- spat_eff_df$eff[j]
    lab <- spat_eff_df$lab[j]
    
    save_spat_eff_plot(obj, eff, lab, model_name)
  }
}

# Plot predictions
save_pred_plot <- function(pred, effect, fill_label, out_folder) {
  
  pred_stars <- st_as_stars(as(pred[[effect]], "SpatialPixelsDataFrame"))
  
  p_mean <- ggplot() +
    geom_stars(data = pred_stars, aes(fill = mean)) +
    scale_fill_viridis_c(na.value = "transparent", limits = c(0, 1)) +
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
                          lab = c("predicted\nOOS risk", "predicted\nCL risk", "predicted\nhazardous\nwork risk"))

pred_list_no_ind <- list(list(spat_pred,"spatial_only_model"),
                         list(covar_pred, "geospat_covar_model"))


for (i in 1:length(pred_list_no_ind)) {
  obj <- pred_list_no_ind[[i]][[1]]
  model_name <- pred_list_no_ind[[i]][[2]]
  
  for(j in 1:nrow(pred_eff_df)) {
    eff <- pred_eff_df$eff[j]
    lab <- pred_eff_df$lab[j]
    
    save_pred_plot(obj, eff, lab, model_name)
  }
}

# Save geospat covars table
covar_fit$summary.fixed %>% 
  tibble::rownames_to_column("geospat_covar") %>% 
  filter(!grepl("Intercept*", geospat_covar)) %>% 
  tidyr::separate_wider_delim(geospat_covar,"_",names = c("outcome", "geospat_covar"), too_many = "merge") %>% 
  select(outcome, geospat_covar, mean, sd, `0.025quant`, `0.975quant`) %>% 
  arrange(geospat_covar) %>% 
  write.csv("output/tables/lwq_geospat_covar_model_coefs.csv")

# Save mutilevel individual covars table
bind_rows(ind_fit$summary.random$oos_fixed %>% mutate(outcome = "OOS"),
          ind_fit$summary.random$cl_fixed %>% mutate(outcome = "CL"),
          ind_fit$summary.random$haz_fixed %>% mutate(outcome = "Haz. work")) %>% 
  select(outcome, covariate = ID, mean, sd, `0.025quant`, `0.975quant`) %>% 
  mutate(outcome = factor(outcome, levels = c("OOS", "CL", "Haz. work"), ordered = T)) %>% 
  arrange(covariate, outcome) %>% 
  filter(covariate != "(Intercept)")%>% 
  write.csv("output/tables/lwq_ind_covar_model_coefs.csv")


