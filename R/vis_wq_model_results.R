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
                          pal = c("Blues", "Greens", "Reds"))

pred_list_no_ind <- list(list(spat_pred,"lwq_spatial_only_model"),
                         list(covar_pred, "lwq_geospat_covar_model"))


for (i in 1:length(pred_list_no_ind)) {
  obj <- pred_list_no_ind[[i]][[1]]
  model_name <- pred_list_no_ind[[i]][[2]]
  
  for(j in 1:nrow(pred_eff_df)) {
    eff <- pred_eff_df$eff[j]
    lab <- pred_eff_df$lab[j]
    pal <- pred_eff_df$pal[j]
    
    save_pred_plot(obj, eff, lab, model_name, pal)
  }
}

# Save geospat covars table
covar_fit$summary.fixed %>% 
  tibble::rownames_to_column("geospat_covar") %>% 
  filter(!grepl("Intercept*", geospat_covar)) %>% 
  tidyr::separate_wider_delim(geospat_covar,"_",names = c("outcome", "geospat_covar"), too_many = "merge") %>% 
  select(outcome, geospat_covar, mean, sd, `0.025quant`, `0.975quant`) %>% 
  arrange(geospat_covar) %>% 
  write.csv("output/tables/lwq_geospat_covar_model_coefs.csv",
            row.names = F)

# Save mutilevel individual covars table
bind_rows(ind_fit$summary.random$oos_fixed %>% mutate(outcome = "OOS"),
          ind_fit$summary.random$cl_fixed %>% mutate(outcome = "CL"),
          ind_fit$summary.random$haz_fixed %>% mutate(outcome = "Haz. work")) %>% 
  select(outcome, covariate = ID, mean, sd, `0.025quant`, `0.975quant`) %>% 
  mutate(outcome = factor(outcome, levels = c("OOS", "CL", "Haz. work"), ordered = T)) %>% 
  arrange(covariate, outcome) %>% 
  filter(covariate != "(Intercept)")%>% 
  write.csv("output/tables/lwq_ind_covar_model_coefs.csv",
            row.names = F)


# Create kable table for covar coeff results
covar_fit$summary.fixed %>% 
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
  mutate(var = case_when(var == "log_pop_dens" ~ "Log population density",
                         var == "schools" ~ "School availability",
                         var == "cropland" ~ "Cropland proportion",
                         TRUE ~ var)) %>% 
  kable(format = "latex", 
        col.names = c("Covariate", 
                      rep(c("Mean", "SD", "95% CI"),3)),
        booktabs = T,
        label = "indcovars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of geospatial covariates in the geospatial model.") %>%
  add_header_above(.,c(" " = 1, "Out of school" = 3, "Child labour hours" = 3,
                       "Hazardous work" = 3)) %>%
  collapse_rows(columns = c(1), valign = "middle")%>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/geospat_covars.tex")
  

# Function to create table of individual covariate results for one outcome
prep_ind_covars <- function(table, dp = 4){
  table %>% 
    select(mean, sd, `0.025quant`, `0.975quant`) %>% 
    mutate(across(where(is.numeric), ~round(.x, dp)),
           CI = paste0("(",`0.025quant`, ", ", `0.975quant`,")")) %>%
    select(-c(`0.025quant`, `0.975quant`))
}

# Create kable table for individual covariate results for all outcomes
lapply(X = ind_fit$summary.random[c("oos_fixed", "cl_fixed", "haz_fixed")],
       FUN = prep_ind_covars) %>% 
  bind_cols(covar = ind_fit$summary.random$oos_fixed$ID, .) %>% 
  kable(format = "latex", 
        col.names = c("Covariate", 
                     rep(c("Mean", "SD", "95% CI"),3)),
        booktabs = T,
        label = "indcovars",
        caption = "Mean, standard deviation (SD), and 95\\% credible interval (95\\% CI) of posterior distributions of individual-level covariates in the multilevel model.") %>%
  add_header_above(.,c(" " = 1, "Out of school" = 3, "Child labour hours" = 3,
                       "Hazardous work" = 3)) %>%
  collapse_rows(columns = c(1), valign = "middle")%>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/ind_covars.tex")

get_fitm <- function(fit, measure = "dic") {
  fit[[measure]][[measure]]
}

data.frame(Model = c("Spatial only", "Geospatial covariates", "Multilevel model"),
           DIC = unlist(lapply(list(spat_fit, covar_fit, ind_fit), get_fitm)),
           WAIC = unlist(lapply(list(spat_fit, covar_fit, ind_fit), get_fitm, "waic"))) %>% 
  kable(format = "latex",
        caption = "Dirichlet information criterion (DIC) and Watanabe–Akaike information criterion (WAIC) for all three models.") %>%
  kable_styling(latex_options = c("striped","HOLD_position","scale_down")) %>% 
  save_kable("output/tables/paper/dic_waic.tex")
