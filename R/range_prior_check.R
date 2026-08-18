


prior_ranges <- c(300, 1500)

# Define CRS based on https://epsg.io/32632 but with units set to be km
epsg32632km <- "+proj=utm +zone=32 +datum=WGS84 +units=km +no_defs +type=crs"

# Read in HH data
hh_mics6 <- read_spss("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hh.sav")

# Read in household members data
hl_mics6 <- read_spss("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hl.sav")

# Read in data for 5-17 YOs
fs_mics6 <- read_sav("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/fs.sav")

# Read in centroid co-ords and convert to sf
mics6_sf <- read_sav("data/mics/Nigeria MICS6 2021 spatial data/Anonymised_cluster_geocodes.sav") %>% 
  st_as_sf(coords = c("Longitude", "Latitude"),
           crs = "WGS84")

# Read in Nigeria boundary data and project to CRS
nga_boundary <- st_read("data/mics/Nigeria MICS6 2021 spatial data/Boundary shapefiles/Shapefiles/mics_boundaries.shp",
                        crs = 4326) %>%
  st_transform(epsg32632km) %>%
  st_geometry() %>% 
  st_union() %>% 
  nngeo::st_remove_holes()

nga_bbox <- st_bbox(nga_boundary)

# Create new binary variables for economic CL, HH chores CL and total CL (either)
# Based on UNICEF classification
# ONLY look at those 14 and younger
mics6_cl <- fs_mics6 %>% 
  filter(CB3 <= 14) %>% 
  mutate(hh_chores_hours = rowSums(select(.,CL8, CL10, CL13), na.rm = T), # Tot HH chores hours
         # Set hours as 0 for children who do no work
         ec_work_hours = as.numeric(ifelse(CL1A == 2 & CL1B == 2 & CL1C == 2 &
                                             CL1X == 2, 
                                           0, CL3)),
         # Children who work above UNICEF threshold
         ec_cl = (CB3 <= 11 & ec_work_hours >= 1) |
           (CB3 <= 14 & ec_work_hours >= 14),
         # Children who do more housework than UNICEF threshold
         hh_cl = hh_chores_hours >= 21,
         # Work and HH chores combined
         total_cl = ec_cl | hh_cl,
         school = case_when(CB4 == 2 ~ "Never",
                            CB7 == 2 ~ "Not current year",
                            CB7 == 1 ~ "Attended this year"),
         current_school = school == "Attended this year",
         out_of_school = !current_school,
         haz_work = case_when(CL4 == 1 | CL5 == 1 | CL6A == 1 | CL6B == 1 | CL6C == 1 | 
                                CL6D == 1 | CL6E == 1 | CL6X == 1 ~ TRUE,
                              CL4 == 9 | CL5 == 9 | CL6A == 9 | CL6B == 9 | CL6C == 9 | 
                                CL6D == 9 | CL6E == 9 | CL6X == 9 ~ NA,
                              TRUE ~ FALSE)) 

# Join other modules to CL data
mics6_children <- mics6_cl %>%
  left_join(hh_mics6, by = c("HH1", "HH2"), suffix = c("",".duplicate")) %>% 
  select(-ends_with(".duplicate")) %>% 
  left_join(hl_mics6, by = c("HH1", "HH2", "LN" = "HL1"), suffix = c("",".duplicate")) %>% 
  select(-ends_with(".duplicate"))


# Join child data to sf and drop NAs in outcomes
mics6_children_sf <- mics6_sf %>%
  right_join(filter(mics6_children, windex5 != 0, !is.na(total_cl), !is.na(out_of_school), !is.na(haz_work)), 
             by = "HH1", multiple = "all")

# Sf object with aggregated cluster level CL and school attendance
# Transform CRS to be flat - need to get distance measure in e.g. km
agg_sf <- mics6_children_sf %>% 
  group_by(clust = as.integer(HH1),
           urb = as_factor(HH6)) %>% 
  summarise(total = n(),
            cl = sum(total_cl),
            haz_work = sum(haz_work),
            out_of_school = sum(out_of_school),
            lowest_wq = sum(as_factor(windex5) == "Poorest")) %>% 
  st_transform(crs = epsg32632km)

# Model setup -------------------------------------------------------------------

# Extract coordinates
coords <- st_coordinates(agg_sf)

# Create mesh
# Finer mesh for actual results
mesh <- inla.mesh.2d(loc = coords,
                     boundary = nga_boundary,
                     max.edge = c(50,75),
                     cutoff = 10,
                     max.n = c(48000, 16000),
                     crs = epsg32632km)

# Set coarse prediction grid
pred_sf <- fm_pixels(mesh, mask = nga_boundary,
                     dims = round(c(nga_bbox$xmax - nga_bbox$xmin, nga_bbox$ymax - nga_bbox$ymin)/5))

# Save model and predictions for priors
for (r in prior_ranges) {
  # Build model
  spde_model <- inla.spde2.pcmatern(mesh = mesh, 
                                    alpha = 2, 
                                    prior.range = c(r, 0.5),
                                    prior.sigma = c(10, 0.01))
  # Cluster precision prior
  pc_prec <- list(prior = "pcprec", param = c(1, 0.1))
  
  # Specify all components
  cmp <- ~ -1 +
    lwq_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
    oos_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
    cl_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
    haz_clust(clust, model = "iid", constr = TRUE, hyper = list(prec = pc_prec)) +
    lwq_spat(geometry, model = spde_model) +
    oos_spec(geometry, model = spde_model) +
    cl_spec(geometry, model = spde_model) + 
    haz_spec(geometry, model = spde_model) +
    oos_pop_dens(pop_dens, model = "linear") +
    cl_pop_dens(pop_dens, model = "linear") +
    haz_pop_dens(pop_dens, model = "linear") +
    oos_schools(schools_per_pop, model = "linear") +
    cl_schools(schools_per_pop, model = "linear") +
    haz_schools(schools_per_pop, model = "linear") +
    oos_cropland(cropland_prop, model = "linear") +
    cl_cropland(cropland_prop, model = "linear") +
    haz_cropland(cropland_prop, model = "linear") +
    oos_svc_pop_dens(geometry, weights = pop_dens, model = spde_model) +
    cl_svc_pop_dens(geometry, weights = pop_dens, model = spde_model) +
    haz_svc_pop_dens(geometry, weights = pop_dens, model = spde_model) +
    oos_svc_schools(geometry, weights = schools_per_pop, model = spde_model) +
    cl_svc_schools(geometry, weights = schools_per_pop, model = spde_model) +
    haz_svc_schools(geometry, weights = schools_per_pop, model = spde_model) +
    oos_svc_cropland(geometry, weights = cropland_prop, model = spde_model) +
    cl_svc_cropland(geometry, weights = cropland_prop, model = spde_model) +
    haz_svc_cropland(geometry, weights = cropland_prop, model = spde_model)
  
  # Set formulae
  spat_fmla.lwq <- lowest_wq ~ lwq_clust + lwq_spat
  spat_fmla.oos <- out_of_school ~ oos_clust + lwq_spat + oos_spec
  spat_fmla.cl <- cl ~ cl_clust + lwq_spat + cl_spec
  spat_fmla.haz <- haz_work ~ haz_clust + lwq_spat + haz_spec
  
  # Create likelihoods
  spat_lik_lwq <- like(family = "binomial",
                       formula = spat_fmla.lwq,
                       Ntrials = agg_sf$total,
                       data = agg_sf
  )
  
  spat_lik_oos <- like(family = "binomial",
                       formula = spat_fmla.oos,
                       Ntrials = agg_sf$total,
                       data = agg_sf
  )
  
  spat_lik_cl <- like(family = "binomial",
                      formula = spat_fmla.cl,
                      Ntrials = agg_sf$total,
                      data = agg_sf
  )
  
  spat_lik_haz <- like(family = "binomial",
                       formula = spat_fmla.haz,
                       Ntrials = agg_sf$total,
                       data = agg_sf
  )
  
  # Fit model
  spat_clust_fit <- bru(cmp, spat_lik_lwq, spat_lik_oos, spat_lik_cl, spat_lik_haz,
                        options = list(
                          control.compute = list(waic = TRUE, cpo = TRUE, dic = TRUE, mlik = TRUE),
                          control.inla = list(
                            int.strategy = "eb"
                          ),
                          verbose = TRUE,
                          bru_verbose = 1#, bru_initial = spat_cpo
                        )
  )
  
  # Save fit
  fit_file <- paste0("output/models/range_prior/spat_fit_range_prior", r, ".rds")
  saveRDS(spat_clust_fit, file = fit_file)
  
  # Predict empty model
  spat_clust_pred <- predict(spat_clust_fit, pred_sf,
                             ~ list(
                               lwq_spat = lwq_spat,
                               oos_spec = oos_spec,
                               cl_spec = cl_spec,
                               haz_spec = haz_spec
                             ))
  
  # Save prediction
  pred_file <- paste0("output/models/range_prior/spat_pred_range_prior", r, ".rds")
  saveRDS(spat_clust_pred, file = pred_file)
  
  spat_clust_pred <- predict(spat_clust_fit300, pred_sf,
                             ~list(
                               lwq_spat = lwq_spat,
                               oos_spec = oos_spec,
                               cl_spec = cl_spec,
                               haz_spec = haz_spec
                             ))
  # Save prediction
  pred_file <- paste0("output/models/range_prior/spat_pred_range_prior", 300, ".rds")
  saveRDS(spat_clust_pred, file = pred_file)
}

spat_clust_pred300 <- readRDS("output/models/range_prior/spat_pred_range_prior300.rds")
spat_clust_pred1500 <- readRDS("output/models/range_prior/spat_pred_range_prior1500.rds")


spat_clust_fit1500 <- readRDS("output/models/range_prior/spat_fit_range_prior1500.rds")


# Plot mean surfaces ------------------------------------------------------

# Function to plot spatial effect mean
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

# Plot outcome-specific spatial effect mean surfaces
effs <- c("oos_spec", "cl_spec", "haz_spec")
labs <- c("OOS\nspecific\nspatial\neffect", 
          "CL\nspecific\nspatial\neffect", 
          "HW\nspecific\nspatial\neffect")

plots <- list()
for(j in 1:length(effs)) {
  eff <- effs[j]
  lab <- labs[j]
  p1 <- plot_spat_eff_mean(spat_clust_pred300, eff, lab)
  p2 <- plot_spat_eff_mean(spat_clust_pred1500, eff, lab)
  
  if(j == 1) {
    p1 <- p1 + ggtitle("Prior: P(r < 300 km) = 0.5") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    p2 <- p2 + ggtitle("Prior: P(r < 1500km) = 0.5") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  }
  
  plots[[length(plots) + 1]] <- p1
  plots[[length(plots) + 1]] <- p2
}
pw <- wrap_plots(plots, ncol = 2)

ggsave("output/plots/paper/sup_mat/spat_model_spec_effs_rangeprior.jpg",
       pw,
       height = 13, 
       width = 14,
       units = "cm",
       dpi = 1200)


# Plot posterior hyperpar densities ---------------------------------------

spat_clust_fit300 <- readRDS("output/models/range_prior/spat_fit_range_prior300.rds")
spat_clust_fit1000 <- readRDS("output/models/csf/spat_fit.rds")
spat_clust_fit1500 <- readRDS("output/models/range_prior/spat_fit_range_prior1500.rds")

fits <- list(
  "P(r < 300km) = 0.5" = spat_clust_fit300,
  "P(r < 1000km) = 0.5" = spat_clust_fit1000,
  "P(r < 1500km) = 0.5" = spat_clust_fit1500
)

names(fits[[1]]$marginals.hyperpar)

outcomes <- c("Baseline", "OOS", "CL", "HW")
hyperpars <- c("Precision", "Range", "SD")

par_key <- data.frame(
  raw_name = names(fits[[1]]$marginals.hyperpar),
  outcome = rep(outcomes, each = length(hyperpars)),
  hyperparameter = rep(hyperpars, times = length(outcomes))
)

all_dfs <- list()

for (prior in names(fits)) {
  
  
  fit <- fits[[prior]]
  out <- list()
  
  for (raw_name in names(fit$marginals.hyperpar)) {
    marg <- inla.smarginal(fit$marginals.hyperpar[[raw_name]])
    df <- as.data.frame(marg)
    names(df) <- c("value", "density")
    
    df$raw_name <- raw_name
    df$prior <- prior
    
    out[[raw_name]] <- df
  }
  
  all_dfs[[prior]] <- bind_rows(out) %>% left_join(par_key, by = "raw_name")
}



plot_df <- bind_rows(all_dfs) %>% 
  mutate(outcome = factor(outcome, levels = c("Baseline", "OOS", "CL", "HW")),
         hyperparameter = factor(hyperparameter, levels = c("Range", "SD", "Precision")),
         prior = factor(prior, levels = c("P(r < 300km) = 0.5", "P(r < 1000km) = 0.5", "P(r < 1500km) = 0.5"), ordered = T))

hyperpar_rangeprior_plot <- ggplot(plot_df, aes(x = value, y = density, colour = prior)) +
  geom_line() +
  ggh4x::facet_grid2(
    outcome ~ hyperparameter,
    scales = "free",
    independent = "all"
  ) +
  labs(
    x = NULL,
    y = "Posterior density",
    colour = "Range prior"
  ) +
  scale_colour_manual(
    breaks = c("P(r < 300km) = 0.5", "P(r < 1000km) = 0.5", "P(r < 1500km) = 0.5"),
    values = c(
      "P(r < 300km) = 0.5" = "#F8766D",
      "P(r < 1000km) = 0.5" = "#619CFF",
      "P(r < 1500km) = 0.5" = "#00BA38"
    )
  ) +
  theme_bw(base_size = 4.9) +
  theme(strip.placement = "outside",
        strip.text = element_text(size = 6.16),
        strip.background = element_blank(),
        axis.title = element_blank(),
        axis.text = element_text(size = 4.9),
        legend.key.size = unit(0.5, "lines"),
        legend.text = element_text(size = 4.9),
        legend.title = element_text(size = 5.6))

ggsave("output/plots/paper/sup_mat/hyperpar_dist_rangeprior.jpg",
       hyperpar_rangeprior_plot,
       height = 8.4, width = 14, units = "cm",
       dpi = 1200)


