library(INLA)
library(sf)
library(dplyr)
library(ggplot2)
library(scales)
library(stringr)
library(terra)
library(kableExtra)


# Covariate correlation ---------------------------------------------------

r1_data <- readRDS("output/data/csf/school_radius_sens_test/model_data_school_radius_1km.rds")
r2_data <- readRDS("output/data/csf/model_data.rds")
r4_data <- readRDS("output/data/csf/school_radius_sens_test/model_data_school_radius_4km.rds")
r8_data <- readRDS("output/data/csf/school_radius_sens_test/model_data_school_radius_8km.rds")

school_values <- data.frame(
  `1 km` = r1_data$schools_per_pop,
  `2 km` = r2_data$schools_per_pop,
  `4 km` = r4_data$schools_per_pop,
  `8 km` = r8_data$schools_per_pop,
  check.names = FALSE
)

cor_table <- cor(
  school_values
) %>% 
  data.frame("Buffer radius" = rownames(cor_table), ., check.names = FALSE)

knitr::kable(
  cor_table,
  format = "latex",
  digits = 4,
  booktabs = T,
  row.names = F,
  caption = paste(
    "Correlations between schools-per-population covariates at cluster locations calculated using multiple buffer radii."
  )
) %>%
  kable_styling(full_width = F,latex_options = c("hold_position","scale_down")) %>% 
  save_kable("output/tables/paper/sup_mat/school_sens_tes_cor.tex")



# Coefficient vals --------------------------------------------------------

r1_clust_fit <- readRDS("output/models/csf/school_radius_sens_test/covar_fit_school_radius_1km.rds")
r2_clust_fit <- readRDS("output/models/csf/covar_fit.rds")
r4_clust_fit <- readRDS("output/models/csf/school_radius_sens_test/covar_fit_school_radius_4km.rds")
r8_clust_fit <- readRDS("output/models/csf/school_radius_sens_test/covar_fit_school_radius_8km.rds")

school_sens_test_covar_tab <- function(fit, radius_lab, covar = "schools") {
  
  fit$summary.fixed %>% 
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
    select(outcome, var, mean, CI) %>% 
    filter(outcome != "lwq") %>% 
    tidyr::pivot_wider(id_cols = var,names_from = outcome, values_from = c(mean, CI)) %>% 
    select(var, paste(rep(c("mean", "CI"),3), c(rep("oos",2),rep("cl",2), rep("haz",2)), sep = "_")) %>% 
    mutate(var = case_when(var == "pop_dens" ~ "Pop. dens.",
                           var == "schools" ~ "Schools per pop.",
                           var == "cropland" ~ "Cropland",
                           TRUE ~ var),
           radius = radius_lab)
  
  
}

bind_rows(
  school_sens_test_covar_tab(r1_clust_fit, "1 km"),
  school_sens_test_covar_tab(r2_clust_fit, "2 km"),
  school_sens_test_covar_tab(r4_clust_fit, "4 km"),
  school_sens_test_covar_tab(r8_clust_fit, "8 km")
) %>% 
  mutate(var = factor(var, levels = c("Pop. dens.","Schools per pop.","Cropland"))) %>% 
  arrange(var, radius) %>% 
  select(var, radius, mean_oos, CI_oos, mean_cl, CI_cl, mean_haz, CI_haz) %>% 
  kable(format = "latex", 
        col.names = c("Covariate", "Buffer radius", 
                      rep(c("Mean", "95% CI"),3)),
        align = c("l", "l", rep("r", 6)),
        booktabs = T,
        label = "senstestcovars",
        caption = "Mean, and 95\\% credible interval (95\\% CI) of posterior distributions of coefficients of geospatial covariates in Model 2 (linear) under different school access buffer radii.") %>%
  add_header_above(.,c(" " = 2, "Outcome: Out of school" = 2, "Outcome: Child labour" = 2,
                       "Outcome: Hazardous Work" = 2)) %>%
  collapse_rows(columns = c(1), valign = "middle")%>%
  kable_styling(latex_options = c("hold_position","scale_down")) %>% 
  save_kable("output/tables/paper/sup_mat/school_sens_test_covars.tex")





# Function to get summary of measures of fit for each outcome
getfit <- function(fit) {
  fam <- fit$dic$family
  data.frame(dic = tapply(fit$dic$local.dic, fam, sum), 
             waic = tapply(fit$waic$local.waic, fam, sum), 
             cpo = tapply(fit$cpo$cpo, fam, 
                          function(x) - sum(log(x))))
}


getfit(r8_clust_fit)
