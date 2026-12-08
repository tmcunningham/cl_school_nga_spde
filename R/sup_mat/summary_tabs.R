library(haven) # For reading SPSS
library(dplyr) # For wrangling
library(kableExtra)
library(tidyr)
library(stringr)

# Read in HH data
hh_mics6 <- read_spss("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hh.sav")

# Read in household members data
hl_mics6 <- read_spss("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/hl.sav")

# Read in data for 5-17 YOs
fs_mics6 <- read_sav("data/mics/Nigeria MICS6 Datasets/Nigeria MICS6 SPSS Datasets/fs.sav")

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

# Remove children with missing outcome
children_sample <- mics6_children %>% 
  filter(windex5 != 0, !is.na(total_cl), !is.na(out_of_school), !is.na(haz_work))

# Labels for overlap table
overlap_levels <- c(
  "None of the three outcomes",
  "Out of school only",
  "Child labour only",
  "Hazardous work only",
  "Out of school and child labour",
  "Out of school and hazardous work",
  "Child labour and hazardous work",
  "All three outcomes"
)

# Total prevalence and overlap table --------------------------------------

# Total weighted and unweighted
total_n <- nrow(children_sample)
total_weight <- sum(children_sample$fsweight)

# Overall prevalence tables
oos_tab <- children_sample %>% 
  filter(out_of_school) %>% 
  summarise(overlap = "Out of school",
            raw_count = n(),
            raw_prop = raw_count / total_n,
            weight_prop = sum(fsweight) / total_weight)

cl_tab <- children_sample %>% 
  filter(total_cl) %>% 
  summarise(overlap = "Child labour",
            raw_count = n(),
            raw_prop = raw_count / total_n,
            weight_prop = sum(fsweight) / total_weight)

hw_tab <- children_sample %>% 
  filter(haz_work) %>% 
  summarise(overlap = "Hazardous work",
            raw_count = n(),
            raw_prop = raw_count / total_n,
            weight_prop = sum(fsweight) / total_weight)

prev_tab <- bind_rows(oos_tab, cl_tab, hw_tab)


# Create overlap table
overlap_tab <- children_sample %>% 
  group_by(out_of_school, total_cl, haz_work) %>% 
  summarise(raw_count = n(),
            sum_weight = sum(fsweight)) %>% 
  ungroup() %>% 
  mutate(raw_prop = raw_count / sum(raw_count), 
         weight_prop = sum_weight / sum(sum_weight),
         overlap = factor(case_when(
           !out_of_school & !total_cl & !haz_work ~ 
             "None of the three outcomes",
           out_of_school & !total_cl & !haz_work ~
             "Out of school only",
           !out_of_school &  total_cl & !haz_work ~
             "Child labour only",
           !out_of_school & !total_cl &  haz_work ~
             "Hazardous work only",
           out_of_school &  total_cl & !haz_work ~
             "Out of school and child labour",
           out_of_school & !total_cl &  haz_work ~
             "Out of school and hazardous work",
           !out_of_school &  total_cl &  haz_work ~
             "Child labour and hazardous work",
           out_of_school &  total_cl &  haz_work ~
             "All three outcomes"
         ), levels = overlap_levels)
  ) %>% 
  arrange(overlap)

# Combine overlap table with prevalence, format and save
bind_rows(prev_tab, overlap_tab) %>% 
  mutate(across(c(raw_prop, weight_prop),
                ~ paste0(formatC(.x * 100, format = "f", digits = 2), "\\%")
                )) %>% 
  select(`Outcome combination` = overlap, 
         `Unweighted n` = raw_count, 
         `Unweighted percentage` = raw_prop, 
         `Weighted percentage` = weight_prop) %>%
  mutate(
    `Outcome combination` = if_else(
      row_number() <= 3,
      cell_spec(
        `Outcome combination`,
        format = "latex",
        bold = TRUE
      ),
      `Outcome combination`
    )
  ) %>% 
  kable(format = "latex",
        align = "lrrr",
        booktabs = TRUE,
        linesep = "",
        escape = FALSE,
        label = "overlap",
        caption = "Child-level prevalence and overlap of out-of-school status, child labour and hazardous work in the complete case sample of Nigeria MICS6. The unweighted count and proportion of all children in the sample are shown for each outcome set alongside the weighted proportion. The first three rows (in bold) show the total prevalence of the individual outcomes, while the other rows show the overlap between outcomes and are mutually exclusive.") %>%
  kable_styling(latex_options = c("hold_position","scale_down")) %>%
  row_spec(3, extra_latex_after = "\\midrule") %>% 
  save_kable("output/tables/paper/prev.tex")



# Crosstabs prevalence and overlap ----------------------------------------

make_crosstab <- function(grp, estimate, data = children_sample) {
  
  group_values <- data[[grp]]
  
  if (inherits(group_values, "haven_labelled")) {
    group_values <- haven::as_factor(group_values)
  }
  
  df <- data %>%
    mutate(
      subgroup = as_factor(.data[[grp]]),
      weight = if (estimate == "weighted") {
        fsweight
      } else {
        1
      },
      overlap = factor(
        case_when(
          !out_of_school & !total_cl & !haz_work ~
            "None of the three outcomes",
          out_of_school & !total_cl & !haz_work ~
            "Out of school only",
          !out_of_school & total_cl & !haz_work ~
            "Child labour only",
          !out_of_school & !total_cl & haz_work ~
            "Hazardous work only",
          out_of_school & total_cl & !haz_work ~
            "Out of school and child labour",
          out_of_school & !total_cl & haz_work ~
            "Out of school and hazardous work",
          !out_of_school & total_cl & haz_work ~
            "Child labour and hazardous work",
          out_of_school & total_cl & haz_work ~
            "All three outcomes"
        ), levels = overlap_levels)
    )
  
  # Overall prevalence within each subgroup
  prevalence <- df %>%
    group_by(subgroup) %>%
    summarise(`Out of school` = weighted.mean(out_of_school, weight),
              `Child labour` = weighted.mean(total_cl, weight),
              `Hazardous work` = weighted.mean(haz_work, weight)) %>%
    ungroup() %>% 
    pivot_longer(cols = -subgroup, names_to = "measure", values_to = "prop")
  
  # Overlap within each subgroup
  overlap <- df %>%
    group_by(subgroup, overlap) %>%
    summarise(group_weight = sum(weight)) %>%
    ungroup() %>% 
    group_by(subgroup) %>%
    mutate(prop = group_weight / sum(group_weight)) %>%
    ungroup() %>%
    select(subgroup, measure = overlap, prop)
  
  row_order <- c(
    "Out of school",
    "Child labour",
    "Hazardous work",
    overlap_levels
  )
  
  final_tab <- bind_rows(prevalence, overlap) %>%
    mutate(measure = factor(measure, levels = row_order)) %>%
    arrange(measure) %>%
    pivot_wider(names_from = subgroup, values_from = prop, values_fill = 0) %>%
    rename(`Outcome combination` = measure)
  
  
  group_sizes <- count(df, subgroup)
  
  new_headers <- setNames(
    paste0(as.character(group_sizes$subgroup), "\n(n = ", group_sizes$n, ")"),
    as.character(group_sizes$subgroup)
  )
  
  old_headers <- names(final_tab)[-1]
  names(final_tab)[-1] <- unname(new_headers[old_headers])
  
  final_tab %>% 
    rename_with(str_to_sentence, -`Outcome combination`)
}

urb_rur_w <- make_crosstab("HH6", "weighted") %>% 
  rename_with(~paste0(toupper(substr(.x, 1, 1)), substring(.x, 2)), -`Outcome combination`)
urb_rur <- make_crosstab("HH6", "unweighted") %>% 
  rename_with(~paste0(toupper(substr(.x, 1, 1)), substring(.x, 2)), -`Outcome combination`)

sex_w <- make_crosstab("HL4", "weighted") %>% 
  rename_with(~paste0(toupper(substr(.x, 1, 1)), substring(.x, 2)), -`Outcome combination`)
sex <- make_crosstab("HL4", "unweighted") %>% 
  rename_with(~paste0(toupper(substr(.x, 1, 1)), substring(.x, 2)), -`Outcome combination`)

zone_w <- make_crosstab("zone", "weighted") %>% 
  rename_with( ~ sub("^(North|South) (Central|East|West|South)", "\\1-\\2", .x),
               -`Outcome combination`)
zone <- make_crosstab("zone", "unweighted") %>% 
  rename_with( ~ sub("^(North|South) (Central|East|West|South)", "\\1-\\2", .x),
               -`Outcome combination`)


age_w <- make_crosstab("age_group", "weighted",
                       data = children_sample %>% 
                         mutate(age_group = ifelse(CB3 <= 11, "Age 5-11", "Age 12-14")))
age <- make_crosstab("age_group", "unweighted",
                     data = children_sample %>% 
                       mutate(age_group = ifelse(CB3 <= 11, "Age 5-11", "Age 12-14")))


zone_w %>% 
  left_join(urb_rur_w, by = c("Outcome combination")) %>% 
  left_join(sex_w, by = c("Outcome combination")) %>% 
  left_join(age_w, by = c("Outcome combination")) %>% 
  mutate( across(-c(`Outcome combination`), 
                 ~ paste0(formatC(.x * 100, format = "f", digits = 2), "\\%")),
          `Outcome combination` = if_else(
            row_number() <= 3, 
            cell_spec(`Outcome combination`, format = "latex", bold = TRUE),
            `Outcome combination`)) %>% 
  rename_with(
    ~ kableExtra::linebreak(.x, align = "c"),
    -`Outcome combination`
  ) %>% 
  kable(format = "latex",
        align = c("l", rep("r", 12)),
        booktabs = TRUE,
        linesep = "",
        escape = FALSE,
        label = "overlap",
        caption = "Weighted child-level prevalence and overlap of out-of-school status, child labour and hazardous work by zone, sector, sex and age group in the complete case sample of Nigeria MICS6. The first three rows (in bold) show the total prevalence of the individual outcomes, while the other rows show the overlap between outcomes and are mutually exclusive.") %>%
  add_header_above(
    c(" " = 1, "Geopolitical zone" = ncol(zone_w) - 1, "Urban/rural residence" = ncol(urb_rur_w) - 1, "Sex" = ncol(sex_w) - 1, "Age group" = ncol(age_w) - 1)
  ) %>% 
  kable_styling(latex_options = c("hold_position","scale_down")) %>%
  row_spec(3, extra_latex_after = "\\midrule") %>% 
  save_kable("output/tables/paper/subgroup_prev_w.tex")

zone %>% 
  left_join(urb_rur, by = c("Outcome combination")) %>% 
  left_join(sex, by = c("Outcome combination")) %>% 
  left_join(age, by = c("Outcome combination")) %>% 
  mutate( across(-c(`Outcome combination`), 
                 ~ paste0(formatC(.x * 100, format = "f", digits = 2), "\\%")),
          `Outcome combination` = if_else(
            row_number() <= 3, 
            cell_spec(`Outcome combination`, format = "latex", bold = TRUE),
            `Outcome combination`)) %>% 
  rename_with(
    ~ kableExtra::linebreak(.x, align = "c"),
    -`Outcome combination`
  ) %>% 
  kable(format = "latex",
        align = c("l", rep("r", 12)),
        booktabs = TRUE,
        linesep = "",
        escape = FALSE,
        label = "overlap",
        caption = "Unweighted child-level prevalence and overlap of out-of-school status, child labour and hazardous work by zone, sector, sex and age group in the complete case sample of Nigeria MICS6. The first three rows (in bold) show the total prevalence of the individual outcomes, while the other rows show the overlap between outcomes and are mutually exclusive.") %>%
  add_header_above(
    c(" " = 1, "Geopolitical zone" = ncol(zone_w) - 1, "Urban/rural residence" = ncol(urb_rur_w) - 1, "Sex" = ncol(sex_w) - 1, "Age group" = ncol(age_w) - 1)
  ) %>% 
  kable_styling(latex_options = c("hold_position","scale_down")) %>%
  row_spec(3, extra_latex_after = "\\midrule") %>% 
  save_kable("output/tables/paper/subgroup_prev_unw.tex")
  

