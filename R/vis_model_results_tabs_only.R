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

# Read in models and predictions
spat_clust_fit <- readRDS("output/models/csf/spat_fit.rds")
covar_clust_fit <- readRDS("output/models/csf/covar_fit.rds")
svc_clust_fit <- readRDS("output/models/csf/svc_fit.rds")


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
                       "Outcome: Hazardous Work" = 3)) %>%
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
        col.names = c("Outcome", rep(c("DIC","WAIC","NLCPO"),3)),
        booktabs = T,
        label = "sepdicwaic",
        caption = "DIC, WAIC and negative-log CPO (NLCPO) measures of model fit for all three models for each outcome variable: baseline, children out of school (OOS), children in child labour (CL), and children in hazardous work (HW).") %>%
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
rm(spat_clust_fit, covar_clust_fit, svc_clust_fit)
gc()
