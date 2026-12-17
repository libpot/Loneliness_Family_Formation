###################################################
### UNDERSTANDING SOCIETY (UK HOUSEHOLD PANEL) ###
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
library(CMAverse)


# data loading
imp_ukhp_dataset_raw <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_ukhp_dataset")
ukhp_dataset <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/ukhp_dataset")

# data re-formatting 
imp_ukhp_dataset <- imp_ukhp_dataset_raw %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(evermar_dv, evercoh_dv, anychild_dv)) %>% 
  mutate(time = case_when(event_type == "evermar_dv" ~ lmar1y_dv,
                          event_type == "evercoh_dv" ~ coh1y_dv,
                          event_type == "anychild_dv" ~ ch1by_dv)) %>% 
  select(-c(ch1by_dv, lmar1y_dv, coh1y_dv))


### MODERATION BY GENDER ###
sex_models <- imp_ukhp_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness*xgender, 
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    by = "xgender",
                                                    variables = list(loneliness = c(25,75)))),
         male = map(.x = hazard_ratio_unadj,
                    ~ .x[.x$xgender == "male",]),
         female = map(.x = hazard_ratio_unadj,
                      ~ .x[.x$xgender == "female",]))

sex_results <- select(sex_models, male, female) %>% 
  pivot_longer(cols = c(male, female), names_to = "sex", values_to = "contrasts") %>% 
  group_by(event_type, sex) %>% 
  nest() %>% 
  mutate(contrasts = map(.x = data, 
                         ~ summary(mice::pool(.x$contrasts), conf.int = TRUE))) %>% 
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`), ~ exp(.x))) %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(sex, event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>% 
  select(sex, evercoh_dv, evermar_dv, anychild_dv)
write.csv(sex_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/sex_results") 

### DIRECT MEASURE OF LONELINESS ###
direct_models <- imp_ukhp_dataset %>%
  mutate(dir_lonely = ((dir_lonely-1)/(3-1))*100) %>% 
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ dir_lonely, 
                                   robust = T, data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(dir_lonely = c(25,75)))))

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
  select(evercoh_dv, evermar_dv, anychild_dv)
write.csv(direct_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/direct_results")


### SD-BASED LONELINESS CONTRAST ###
median <- median(ukhp_dataset$loneliness, na.rm = T)
twoSD_above <-  2*sd(ukhp_dataset$loneliness, na.rm = T) + median(ukhp_dataset$loneliness, na.rm = T)

twoSD_models <- imp_ukhp_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness, 
                                   robust = T, data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness = c(median,twoSD_above)))))

twoSD_results <- select(twoSD_models, hazard_ratio_unadj) %>% 
  group_by(event_type) %>% 
  nest() %>% 
  mutate(contrasts = map(.x = data, 
                         ~ summary(mice::pool(.x$hazard_ratio_unadj), conf.int = TRUE))) %>% # pooling according to Rubin's rules
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`), ~ exp(.x))) %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>% 
  select(evercoh_dv, evermar_dv, anychild_dv)
write.csv(twoSD_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/twoSD_results")

