##################################################
#### Pairfam (FReDA) Family-Demographic Panel ####
##################################################
############# SENSITIVITY ANALYSES ###############
##################################################


library(tidyverse)
library(mice)
library(survival)
library(splines)
library(marginaleffects)
library(WeightIt)
library(cobalt)
library(gbm) 
library(mice)
library(contsurvplot)
library(cowplot)



# data loading
imp_freda_dataset_raw <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_freda_dataset")
freda_dataset <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/freda_dataset")

# data re-formatting 
imp_freda_dataset <- imp_freda_dataset_raw %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(mar, coh, child)) %>% 
  mutate(time = case_when(event_type == "mar" ~ firstmar_dat,
                          event_type == "coh" ~ firstcoh_dat,
                          event_type == "child" ~ firstchild_dat)) %>% 
  select(-c(firstmar_dat, firstcoh_dat, firstchild_dat))

### MODERATION BY GENDER ###
sex_models <- imp_freda_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_4*sex, 
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_4 = c(25,75)),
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
  select(sex, coh, mar, child)
write.csv(sex_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/sex_results")


### SD-BASED LONELINESS CONTRAST ###
median <- median(freda_dataset$loneliness_4, na.rm = T)
twoSD_above <-  2*sd(freda_dataset$loneliness_4, na.rm = T) + median(freda_dataset$loneliness_4, na.rm = T)

twoSD_models <- imp_freda_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_4, 
                                   robust = T, data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_4 = c(median,twoSD_above)))))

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
  select(coh, mar, child)
write.csv(twoSD_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/twoSD_results")
