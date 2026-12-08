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

options(scipen = 999)

epsg32632km <- "+proj=utm +zone=32 +datum=WGS84 +units=km +no_defs +type=crs"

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

spat_clust_pred <- readRDS("output/models/csf/spat_pred.rds")
covar_clust_pred <- readRDS("output/models/csf/covar_pred.rds")
svc_clust_pred <- readRDS("output/models/csf/svc_pred.rds")



# Model comparison --------------------------------------------------------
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


risk_effs <- c(
  "pred_oos_no_clust",
  "pred_cl_no_clust",
  "pred_haz_no_clust"
)

effect_labels <- c(
  pred_oos_no_clust = "OOS",
  pred_cl_no_clust = "CL",
  pred_haz_no_clust = "HW"
)

prediction_to_df <- function(pred, effect) {
  
  surface <- pred[[effect]]
  
  if (inherits(surface, "Spatial")) {
    surface <- st_as_sf(surface)
  }
  
  if (inherits(surface, "sf")) {
    
    if (!all(c("x", "y") %in% names(surface))) {
      xy <- st_coordinates(surface)
      surface$x <- xy[, 1]
      surface$y <- xy[, 2]
    }
    
    surface <- st_drop_geometry(surface)
  }
  
  surface %>%
    transmute(
      x = x,
      y = y,
      mean = mean
    )
}


# Correlations ------------------------------------------------------------
model_correlations <- bind_rows(
  lapply(risk_effs, function(effect) {
    
    bind_rows(
      lapply(seq_len(nrow(model_pairs)), function(j) {
        
        model_1_name <- model_pairs$model_1[j]
        model_2_name <- model_pairs$model_2[j]
        
        model_1_df <- prediction_to_df(
          model_predictions[[model_1_name]],
          effect
        ) %>%
          rename(mean_1 = mean)
        
        model_2_df <- prediction_to_df(
          model_predictions[[model_2_name]],
          effect
        ) %>%
          rename(mean_2 = mean)
        
        paired_predictions <- inner_join(
          model_1_df,
          model_2_df,
          by = c("x", "y")
        )
        
        data.frame(
          outcome = effect_labels[[effect]],
          comparison = model_pairs$correlation_label[j],
          correlation = cor(
            paired_predictions$mean_1,
            paired_predictions$mean_2,
            use = "complete.obs",
            method = "pearson"
          )
        )
      })
    )
  })
)

model_correlations %>%
  mutate(correlation = round(correlation, 4)) %>%
  tidyr::pivot_wider(
    names_from = comparison,
    values_from = correlation
  ) %>%
  kable(
    format = "latex",
    align = "lrrr",
    booktabs = TRUE,
    label = "modelcorrelations",
    caption = "Pearson correlations between posterior mean structured predicted risks across models estimated at each 1km raster cell. Correlations shown for each outcome: out-of-school children (OOS), child labour (CL) and hazardous work (HW)") %>%
  kable_styling(
    latex_options = c("hold_position", "scale_down")
  ) %>%
  save_kable(
    "output/tables/paper/model_predicted_risk_correlations.tex"
  )


# Difference maps ---------------------------------------------------------
model_differences <- bind_rows(
  lapply(risk_effs, function(effect) {
    
    bind_rows(
      lapply(seq_len(nrow(model_pairs)), function(j) {
        
        model_1_name <- model_pairs$model_1[j]
        model_2_name <- model_pairs$model_2[j]
        
        model_1_df <- prediction_to_df(
          model_predictions[[model_1_name]],
          effect
        ) %>%
          rename(mean_1 = mean)
        
        model_2_df <- prediction_to_df(
          model_predictions[[model_2_name]],
          effect
        ) %>%
          rename(mean_2 = mean)
        
        inner_join(
          model_1_df,
          model_2_df,
          by = c("x", "y")
        ) %>%
          transmute(
            x = x,
            y = y,
            difference = mean_2 - mean_1,
            outcome = effect_labels[[effect]],
            comparison = model_pairs$difference_label[j]
          )
      })
    )
  })
) %>%
  mutate(
    outcome = factor(
      outcome,
      levels = c("OOS", "CL", "HW")
    ),
    comparison = factor(
      comparison,
      levels = model_pairs$difference_label
    ),
    difference_bin = cut(
      difference,
      breaks = c(
        -Inf, -0.1, -0.05, -0.02,
        0.02, 0.05, 0.1, Inf
      ),
      labels = c(
        "< -0.10",
        "-0.10 to -0.05",
        "-0.05 to -0.02",
        "-0.02 to 0.02",
        "0.02 to 0.05",
        "0.05 to 0.10",
        "> 0.10"
      ),
      right = TRUE
    )
  )

model_difference_plot <- ggplot() +
  geom_raster(
    data = model_differences,
    aes(
      x = x,
      y = y,
      fill = difference_bin
    )
  ) +
  geom_sf(
    data = nga_gpz,
    fill = NA,
    linewidth = 0.21
  ) +
  geom_sf_pattern(
    data = not_surveyed_sf,
    aes(pattern = "crosshatch"),
    pattern_density = 0.01,
    pattern_spacing = 0.037,
    pattern_alpha = 1,
    pattern_size = 0.15,
    pattern_colour = "grey20",
    fill = NA
  ) +
  facet_grid(
    rows = vars(outcome),
    cols = vars(comparison)
  ) +
  scale_fill_manual(
    values = c(
      "< -0.10" = "#01665e",
      "-0.10 to -0.05" = "#5ab4ac",
      "-0.05 to -0.02" = "#c7eae5",
      "-0.02 to 0.02" = "#f5f5f5",
      "0.02 to 0.05" = "#f6e8c3",
      "0.05 to 0.10" = "#d8b365",
      "> 0.10" = "#8c510a"
    ),
    drop = FALSE,
    na.value = "transparent",
    na.translate = FALSE
  ) +
  scale_pattern_identity(
    guide = "legend",
    name = "",
    breaks = "crosshatch",
    labels = "Not\nsurveyed"
  ) +
  guides(
    fill = guide_legend(order = 1),
    pattern = guide_legend(order = 2)
  ) +
  labs(fill = "Difference in\nmean predicted\nrisk") +
  coord_sf() +
  theme_bw(base_size = 4.9) +
  theme(strip.placement = "outside",
        strip.text = element_text(size = 6.16),
        strip.background = element_blank(),
        axis.title = element_blank(),
        axis.text = element_text(size = 4.9),
        legend.key.size = unit(0.5, "lines"),
        legend.text = element_text(size = 4.9),
        legend.title = element_text(size = 5.6))

ggsave(
  "output/plots/paper/sup_mat/model_predicted_risk_differences.jpg",
  model_difference_plot,
  height = 8.4, width = 14,
  units = "cm",
  dpi = 600
)
