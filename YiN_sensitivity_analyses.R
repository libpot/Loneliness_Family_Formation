###################################################
###### YOUNG IN NORWAY (YOUTH COHORT STUDY) ######
##################################################
############## SENSITIVITY ANALYSES ##############
##################################################


library(tidyverse)
library(mice)
library(survival)
library(splines)
library(marginaleffects)
library(WeightIt)
library(CMAverse)
library(cobalt)
library(gbm) 
library(mice)
library(contsurvplot)
library(cowplot)


# data loading
imp_family_form_dataset_raw <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/imp_family_form_dataset")
family_form_dataset <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/family_form_data")

# data re-formatting 
imp_family_form_dataset <- imp_family_form_dataset_raw %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(marr, cohab, child)) %>% 
  mutate(time = case_when(event_type == "marr" ~ marry,
                          event_type == "cohab" ~ cohaby,
                          event_type == "child" ~ childy)) %>% 
  select(-c(marry, cohaby, childy))

### MODERATION BY GENDER ###
sex_models <- imp_family_form_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_2*gender, 
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_2 = c(25,75)),
                                                    by = "gender")),
         male = map(.x = hazard_ratio_unadj,
                    ~ .x[.x$gender == "male",]),
         female = map(.x = hazard_ratio_unadj,
                      ~ .x[.x$gender == "female",]))

sex_results <- select(sex_models, male, female) %>% 
  pivot_longer(cols = c(male, female), names_to = "sex", values_to = "contrasts") %>% 
  group_by(event_type, sex) %>% 
  nest() %>% 
  mutate(contrasts = map(.x = data, 
                         ~ summary(mice::pool(.x$contrasts), conf.int = TRUE))) %>% # pooling according to Rubin's rules
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`), ~ exp(.x))) %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(sex, event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>% 
  select(sex, cohab, marr, child)
write.csv(sex_results, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/sex_results")

### DIRECT MEASURE OF LONELINESS ###
direct_models <- imp_family_form_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneli_dir_2, 
                                   robust = T, data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneli_dir_2 = c(25,75)))))

direct_results <- select(direct_models, hazard_ratio_unadj) %>% 
  group_by(event_type) %>% 
  nest() %>% 
  mutate(contrasts = map(.x = data, 
                         ~ summary(mice::pool(.x$hazard_ratio_unadj), conf.int = TRUE))) %>% 
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`), ~ exp(.x))) %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>% 
  select(cohab, marr, child)
write.csv(direct_results, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/direct_results")



### SD-BASED LONELINESS CONTRAST ###
median <- median(family_form_dataset$loneliness_2, na.rm = T)
two_SD_above <- median(family_form_dataset$loneliness_2, na.rm = T) + sd(family_form_dataset$loneliness_2, na.rm = T)*2

# fitting simple, unadjusted survival models
twoSD_models <- imp_family_form_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_2,
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_2 = c(median,two_SD_above)))))

twoSD_results <- select(twoSD_models, hazard_ratio_unadj) %>% 
  group_by(event_type) %>% 
  nest() %>% 
  mutate(contrasts = map(.x = data, 
                         ~ summary(mice::pool(.x$hazard_ratio_unadj), conf.int = TRUE))) %>% 
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`), ~ exp(.x))) %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>% 
  select(cohab, marr, child)
write.csv(twoSD_results, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/twoSD_results")



