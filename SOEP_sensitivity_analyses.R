############################################################
### SOCIOECONOMIC PANEL (SOEP - GERMAN HOUSEHOLD PANEL) ###
###########################################################
################# SENSITIVITY ANALYSES ####################
##########################################################


library(tidyverse)
library(mice)
library(survival)
library(splines)
library(marginaleffects)
library(WeightIt)
library(cobalt)
library(gbm) 
library(mice)
library(miceadds)
library(contsurvplot)
library(cowplot)



# data loading
imp_soep_dataset_raw <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_soep_dataset")
soep_dataset <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/soep_dataset")


# data re-formatting 
imp_soep_dataset <- imp_soep_dataset_raw %>% 
  mutate(time_to_birth = round(time_to_birth)) %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(marriage, cohabitation, childbirth)) %>% 
  mutate(time = case_when(event_type == "marriage" ~ time_to_first_marriage,
                          event_type == "cohabitation" ~ time_to_first_cohab,
                          event_type == "childbirth" ~ time_to_birth)) %>% 
  select(-c(time_to_first_marriage, time_to_first_cohab, time_to_birth))



### MODERATION BY GENDER ###
sex_models <- imp_soep_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_2013*sex, 
                                   robust = T, data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_2013 = c(25,75)),
                                                    by = "sex")),
         male = map(.x = hazard_ratio_unadj,
                                 ~ .x[.x$sex == "male",]),
         female = map(.x = hazard_ratio_unadj,
                                 ~ .x[.x$sex == "female",]))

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
  select(sex, cohabitation, marriage, childbirth)
write.csv(sex_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/SOEP/sex_results")



### DIRECT MEASURE OF LONELINESS ###
direct_models <- imp_soep_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ lonely_dir_2013, 
                                   robust = T, data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(lonely_dir_2013 = c(25,75)))))

direct_results <- select(direct_models, hazard_ratio_unadj) %>% 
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
  select(cohabitation, marriage, childbirth)
write.csv(direct_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/SOEP/direct_results")



### SD-BASED LONELINESS CONTRAST ###
median <- median(soep_dataset$loneliness_2013, na.rm = T)
twoSD_above <-  2*sd(soep_dataset$loneliness_2013, na.rm = T) + median(soep_dataset$loneliness_2013, na.rm = T)

twoSD_models <- imp_soep_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_2013, 
                                   robust = T, data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_2013 = c(median,twoSD_above)))))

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
  select(cohabitation, marriage, childbirth)
write.csv(twoSD_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/SOEP/twoSD_results")
