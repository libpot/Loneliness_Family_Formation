###################################################
###### YOUNG IN NORWAY (YOUTH COHORT STUDY) ######
##################################################
################ MAIN ANALYSES ###################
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
# n = 3,966 persons; 45,305 person-years

# data re-formatting 
imp_family_form_dataset <- imp_family_form_dataset_raw %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(marr, cohab, child)) %>% 
  mutate(time = case_when(event_type == "marr" ~ marry,
                          event_type == "cohab" ~ cohaby,
                          event_type == "child" ~ childy)) %>% 
  select(-c(marry, cohaby, childy))

# loneliness distribution
windowsFonts(Times = windowsFont("Times New Roman"))
ggplot(imp_family_form_dataset_raw[imp_family_form_dataset_raw$.imp == 1,], 
       aes(x = loneliness_2)) +
  geom_density(fill = "lightgray", alpha = 0.3, adjust = 2.5) +
  geom_vline(aes(xintercept = 25, color = "Low"), linewidth = 1) +
  geom_vline(aes(xintercept = 75, color = "Severe"), linewidth = 1) +
  scale_color_manual(name = "", values = c("Low" = "#F8766D", "Severe" = "#00BFC4")) +
  theme_classic() +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels = c("0", "25\nLow", "50", "75\nSevere", "100")) +
  labs(title = "Population Distribution of Loneliness",
       x = "Loneliness Score (0-100)",
       y = "Density") +
  theme(legend.position = "none",
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
ggsave(filename = "loneliness_distribution.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 5, 
       height = 5,  
       bg="white",
       dpi=400)


# fitting simple, unadjusted survival models
nonadj_models <- imp_family_form_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_2,
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                                 ~ avg_comparisons(.x, type = "lp", # log-HR
                                                   variables = list(loneliness_2 = c(25,75)))),
         surv_prob_diff_unadj = map2(.x = unadj_model,
                                     .y = data,
                                     ~ avg_comparisons(.x, type = "survival", # survival (non-event) probability
                                                       variables = list(loneliness_2 = c(25,75)),
                                                       newdata = datagrid(time = 26, 
                                                                          grid_type = "counterfactual", 
                                                                          loneliness_2 = c(25,75), 
                                                                          newdata = .y))))

nonadj_results <- select(nonadj_models, hazard_ratio_unadj, surv_prob_diff_unadj) %>% 
  pivot_longer(cols = c(hazard_ratio_unadj, surv_prob_diff_unadj), names_to = "effect", values_to = "contrasts") %>% 
  group_by(event_type, effect) %>% 
  nest() %>% 
  mutate(contrasts = map(.x = data, 
                         ~ summary(mice::pool(.x$contrasts), conf.int = TRUE))) %>% # pooling according to Rubin's rules
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`), 
                ~ case_when(effect == "hazard_ratio_unadj" ~ exp(.x), # -> HR
                            effect == "surv_prob_diff_unadj" ~ .x*100)), # -> percentage points
         adjustment = "none") %>%  
  select(event_type, adjustment, effect, estimate, `2.5 %`, `97.5 %`) 

# visualizing unadjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

cox_cohab <- coxph(Surv(time, event) ~ ns(loneliness_2, knots = quantile(loneliness_2, probs = 0.50), Boundary.knots = quantile(loneliness_2, probs = c(0.00, 0.95))), 
                   data = nonadj_models[nonadj_models$event_type == "cohab",]$data[[1]], x = TRUE)
cox_marriage <- coxph(Surv(time, event) ~ ns(loneliness_2, knots = quantile(loneliness_2, probs = 0.50), Boundary.knots = quantile(loneliness_2, probs = c(0.00, 0.95))), 
                      data = nonadj_models[nonadj_models$event_type == "marr",]$data[[1]], x = TRUE)
cox_child <- coxph(Surv(time, event) ~ ns(loneliness_2, knots = quantile(loneliness_2, probs = 0.50), Boundary.knots = quantile(loneliness_2, probs = c(0.00, 0.95))), 
                   data = nonadj_models[nonadj_models$event_type == "child",]$data[[1]], x = TRUE)

surv_curve_cohab <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                    data = nonadj_models[nonadj_models$event_type == "cohab",]$data[[1]],
                                    model = cox_cohab, 
                                    horizon=c(25, 75)) +
  scale_y_continuous(limits = c(0.18, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(r = 40, t = 40, b = 54),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

surv_curve_marriage <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                       data = nonadj_models[nonadj_models$event_type == "marr",]$data[[1]],
                                       model = cox_marriage, 
                                       horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness (0-100)",
       title = "Marriage") +
  scale_x_continuous(limits = c(0, 25.9)) +
  scale_y_continuous(limits = c(0.20, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 40, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15, face = "bold"),
        legend.title = element_text(size = 15, face = "bold", margin = margin(r = 15)),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low (25)", "Severe (75)"))
#guides(color = guide_legend(title.position = "top"))


surv_curve_child <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                    data = nonadj_models[nonadj_models$event_type == "child",]$data[[1]],
                                    model = cox_child, 
                                    horizon=c(25, 75)) +
  scale_y_continuous(limits = c(0.08, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  scale_x_continuous(limits = c(0, 25.45)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        panel.grid = element_blank(),
        plot.margin = margin(r = 40, t = 40, b = 54),
        legend.position = "none",
        text = element_text(size = 14, family = "Times"))

combined_unadj_surv_curves <- plot_grid(surv_curve_cohab, surv_curve_marriage, surv_curve_child,
                                        ncol = 3) +
  draw_label("Survival Curves of Family Transitions by Loneliness Levels", 
             fontface = "bold",
             x = 0.5, hjust = 0.5,   
             y = 0.995, vjust = 0.995,
             size = 18, fontfamily = "Times")

ggsave(filename = "combined_unadj_surv_curves.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)




### Inverse Probability of Treatment Weighting (IPTW) ###

# specifying exposure models
basic_adj <- loneliness_2 ~ age + gender + migrant_backgr + sexual_orientation + urbanity + chronic_disease + disability +  
                            parental_education + parental_employment + parental_occupation + living_situation
ext_adj <- loneliness_2 ~ age + gender + migrant_backgr + sexual_orientation + urbanity + chronic_disease + disability +  
                          parental_education + parental_employment + parental_occupation + living_situation +
                          warmth_care + overcontrol + relationship_1 + friend_support_1 + close_friends_1 + 
                          depression_1 + anxiety_1 + selfesteem_1


# fitting exposure models and creating weights
exp_models <- imp_family_form_dataset_raw %>%
  group_by(.imp) %>% 
  nest() %>% 
  mutate(weights_basic = map(.x = data,
                             ~ weightit(basic_adj,
                                        data = .x,
                                        method = "gbm", # generalized boosted modeling (GBM)
                                        criterion = "p.mean", # minimizes treatment-covariate correlations
                                        estimand = "ATE")),
         weights_ext = map(.x = data,
                           ~ weightit(ext_adj,
                                      data = .x,
                                      method = "gbm", 
                                      criterion = "p.mean", 
                                      estimand = "ATE")),
         ESS_basic = map_dbl(.x = weights_basic,
                             ~ summary(.x)$effective.sample.size["Weighted",]), 
         weights_ext_trim = map(.x = weights_ext, 
                                ~ trim(.x, at = .99)),
         ESS_ext_trim = map_dbl(.x = weights_ext_trim,
                                ~ summary(.x)$effective.sample.size["Weighted",]))
weighted_family_form_data <- select(exp_models, .imp, weights_basic, weights_ext, weights_ext_trim)
save(weighted_family_form_data, file = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/weighted_family_form_data.RData")

# assessing covariate balance
summary(exp_models$weights_ext[[1]]) # extreme weights (> 10) -> trimming 
summary(exp_models$weights_ext_trim[[1]])

mean(exp_models$ESS_basic)
mean(exp_models$ESS_ext_trim)

love_plot_ext <- love.plot(weighted_family_form_data$weights_ext_trim[[10]], 
                           stats = "correlations",
                           sample.names = c("Original", "Weighted"),
                           thresholds = c(cor = .1),
                           var.names = c(age = "Age",
                                         gender_male = "Male sex",
                                         migrant_backgr_migrant = "Migration background",
                                         sexual_orientation_heterosexual = "Heterosexual orientation",
                                         urbanity_urban = "Urban residence",
                                         disability = "Disability",
                                         chronic_disease = "Chronic condition",
                                         parental_education_lower = "Low parental education",
                                         parental_employment_unemployed = "Parental unemployment",
                                         parental_occupation = "Parental occupation",
                                         "living_situation_with parents" = "Living with biological parents",
                                         warmth_care = "Warm parenting",
                                         overcontrol = "Overcontrolling parenting",
                                         relationship_1_yes = "Steady relationship",
                                         close_friends_1 = "Close friendships",
                                         friend_support_1 = "Support from friends",
                                         selfesteem_1 = "Self-esteem",
                                         anxiety_1 = "Anxiety symptoms",
                                         depression_1 = "Depressive symptoms")) 

ggsave(filename = "love_plot_ext.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 6,
       height = 6,
       device = "jpeg",
       dpi=400)

load("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/weighted_family_form_data.RData")

adj_outc_models <- imp_family_form_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  left_join(., weighted_family_form_data, by = ".imp") %>% 
  mutate(basic_adj_model = map2(.x = data, .y = weights_basic, 
                                ~ coxph_weightit(survival::Surv(time, event) ~ loneliness_2,
                                                 vcov = "HC0", 
                                                 data = .x, weightit = .y)),
         ext_adj_model = map2(.x = data, .y = weights_ext_trim, 
                              ~ coxph_weightit(survival::Surv(time, event) ~ loneliness_2, 
                                               vcov = "HC0", 
                                               data = .x, weightit = .y)),
         hazard_ratio_basic = map(.x = basic_adj_model,
                                  ~ avg_comparisons(.x, type = "lp", # log-HR 
                                                    variables = list(loneliness_2 = c(25,75)))),
         surv_prob_diff_basic = map2(.x = basic_adj_model,
                                      .y = data,
                                       ~ avg_comparisons(.x, type = "survival", 
                                                          variables = list(loneliness_2 = c(25,75)),
                                                          newdata = datagrid(time = 26, 
                                                                             grid_type = "counterfactual", 
                                                                             loneliness_2 = c(25,75), 
                                                                             newdata = .y))),
         hazard_ratio_ext = map(.x = ext_adj_model,
                                ~ avg_comparisons(.x, type = "lp", # log-HR
                                                  variables = list(loneliness_2 = c(25,75)))),
         surv_prob_diff_ext = map2(.x = ext_adj_model,
                                   .y = data,
                                   ~ avg_comparisons(.x, type = "survival", 
                                                     variables = list(loneliness_2 = c(25,75)),
                                                     newdata = datagrid(time = 26, 
                                                                        grid_type = "counterfactual", 
                                                                        loneliness_2 = c(25,75), 
                                                                         newdata = .y))))

adj_results <- select(adj_outc_models, hazard_ratio_basic:surv_prob_diff_ext) %>% 
  pivot_longer(cols = c(hazard_ratio_basic:surv_prob_diff_ext), names_to = "effect", values_to = "contrasts") %>% 
  group_by(effect, event_type) %>%  nest() %>% 
  mutate(contrasts = map(.x = data, ~ summary(pool(.x$contrasts), conf.int = TRUE))) %>% # pooling according to Rubin's rules
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`), 
                ~ case_when(effect %in% c("hazard_ratio_basic", "hazard_ratio_ext") ~ exp(.x), # -> HR
                            effect %in% c("surv_prob_diff_basic", "surv_prob_diff_ext") ~ .x*100)), # -> percentage points
         adjustment = case_when(effect %in% c("hazard_ratio_basic","surv_prob_diff_basic") ~ "basic",
                                effect %in% c("hazard_ratio_ext","surv_prob_diff_ext") ~ "full")) %>% 
  select(event_type, effect, adjustment, estimate, `2.5 %`, `97.5 %`) 

# summarizing effect estimates
combined_results_raw <- bind_rows(nonadj_results, adj_results) %>% 
  mutate(effect = str_remove(effect, "_(unadj|basic|ext)$"))
write.csv(combined_results_raw, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/combined_results_raw")

combined_results <- combined_results_raw %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(adjustment, event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>%
  arrange(effect) %>% 
  select(effect, adjustment, cohab, marr, child)
write.csv(combined_results, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/combined_results")


# visualizing adjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

adj_cox_cohab <- coxph(Surv(time, event) ~ ns(loneliness_2, knots = quantile(loneliness_2, probs = 0.50), Boundary.knots = quantile(loneliness_2, probs = c(0.00, 0.95))) +
                                           age + gender + migrant_backgr + sexual_orientation + urbanity + chronic_disease + disability +  parental_education + parental_employment + parental_occupation + living_situation + warmth_care + overcontrol + relationship_1 + friend_support_1 + close_friends_1 + depression_1 + anxiety_1 + selfesteem_1, 
                       data = nonadj_models[nonadj_models$event_type == "cohab",]$data[[1]], x = TRUE)
adj_cox_marriage <- coxph(Surv(time, event) ~ ns(loneliness_2, knots = quantile(loneliness_2, probs = 0.50), Boundary.knots = quantile(loneliness_2, probs = c(0.00, 0.95))) +
                                              age + gender + migrant_backgr + sexual_orientation + urbanity + chronic_disease + disability +  parental_education + parental_employment + parental_occupation + living_situation + warmth_care + overcontrol + relationship_1 + friend_support_1 + close_friends_1 + depression_1 + anxiety_1 + selfesteem_1, 
                          data = nonadj_models[nonadj_models$event_type == "marr",]$data[[5]], x = TRUE)
adj_cox_child <- coxph(Surv(time, event) ~ ns(loneliness_2, knots = quantile(loneliness_2, probs = 0.50), Boundary.knots = quantile(loneliness_2, probs = c(0.00, 0.95))) +
                                           age + gender + migrant_backgr + sexual_orientation + urbanity + chronic_disease + disability +  parental_education + parental_employment + parental_occupation + living_situation + warmth_care + overcontrol + relationship_1 + friend_support_1 + close_friends_1 + depression_1 + anxiety_1 + selfesteem_1,                        
                       data = nonadj_models[nonadj_models$event_type == "child",]$data[[1]], x = TRUE)

adj_surv_curve_cohab <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                        data = nonadj_models[nonadj_models$event_type == "cohab",]$data[[1]],
                                        model = adj_cox_cohab, 
                                        horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  scale_y_continuous(limits = c(0.18, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(r = 40, t = 40, b = 54),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

adj_surv_curve_marriage <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                           data = nonadj_models[nonadj_models$event_type == "marr",]$data[[5]],
                                           model = adj_cox_marriage, 
                                           horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness (0-100)",
       title = "Marriage") +
  scale_x_continuous(limits = c(0, 25.9)) +
  scale_y_continuous(limits = c(0.24, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 40, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15, face = "bold"),
        legend.title = element_text(size = 15, face = "bold", margin = margin(r = 15)),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low (25)", "Severe (75)"))

adj_surv_curve_child <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                        data = nonadj_models[nonadj_models$event_type == "child",]$data[[1]],
                                        model = adj_cox_child, 
                                        horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
  scale_y_continuous(limits = c(0.09, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        panel.grid = element_blank(),
        plot.margin = margin(r = 40, t = 40, b = 54),
        legend.position = "none",
        text = element_text(size = 14, family = "Times"))

combined_adj_surv_curves <- plot_grid(adj_surv_curve_cohab, adj_surv_curve_marriage, adj_surv_curve_child,
                                      ncol = 3) +
  draw_label("Adjusted Survival Curves of Family Transitions by Loneliness Levels", 
             fontface = "bold",
             x = 0.5, hjust = 0.5,   
             y = 0.995, vjust = 0.995,
             size = 18, fontfamily = "Times")

ggsave(filename = "combined_adj_surv_curves.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)




###########################
### MEDIATION ANALYSIS ###
#########################

confounders_basic <- c("age", "gender", "migrant_backgr", "sexual_orientation", "urbanity", "chronic_disease", "disability", 
                       "parental_education", "parental_employment", "parental_occupation", "living_situation")
confounders_ext <- c("age", "gender", "migrant_backgr", "sexual_orientation", "urbanity", "chronic_disease", "disability", 
                     "parental_education", "parental_employment", "parental_occupation", "living_situation", 
                     "warmth_care", "overcontrol", "relationship_1", "friend_support_1", "close_friends_1", 
                     "depression_1", "anxiety_1", "selfesteem_1")

mediate_imp_family_form_dataset <- imp_family_form_dataset %>% 
  pivot_longer(names_to = "mediator",
               values_to = "mediator_value",
               cols = c(relationship_4, friend_support_4, close_friends_4,
                        depression_4, anxiety_4, selfesteem_4, 
                        income_4, labor_mark_excl_4))

mediate_models <- mediate_imp_family_form_dataset %>% 
  group_by(.imp, event_type, mediator) %>% 
  nest() %>% 
  filter(event_type %in% c("child", "marr")) %>% 
  mutate(cmest = map2(.x = data,
                      .y = mediator,
                      ~ cmest(data = .x,
                              model = "rb", # regression-based method
                              outcome = "time", 
                              event = "event",
                              exposure = "loneliness_2",
                              mediator = "mediator_value", 
                              basec = confounders_ext, 
                              EMint = FALSE,
                              mreg = ifelse(.y %in% c("relationship_4", "labor_mark_excl_4"), list("logistic"), list("linear")), 
                              yreg = "coxph", # outcome: Cox regression
                              astar = 25, # the control value
                              a = 75, # the "active" value 
                              mval = list(median(.x$mediator_value)), 
                              estimation = "paramfunc", 
                              inference = "delta")), 
         pm = map_dbl(.x = cmest,
                      ~ summary(.x)$summarydf["pm","Estimate"]*100),
         pm_se = map_dbl(.x = cmest,
                         ~ summary(.x)$summarydf["pm","Std.error"]*100))


mediate_yin_est <- select(mediate_models, pm, pm_se) %>% 
  group_by(event_type, mediator) %>% 
  nest() %>% 
  mutate(mediator = factor(case_when(mediator == "relationship_4" ~ "Romantic relationship",
                                     mediator == "friend_support_4" ~ "Support from friends",
                                     mediator == "close_friends_4" ~ "Close friendships",
                                     mediator == "depression_4" ~ "Depressive symptoms",
                                     mediator == "anxiety_4" ~ "Anxiety symptoms",
                                     mediator == "selfesteem_4" ~ "Self-esteem",
                                     mediator == "labor_mark_excl_4" ~ "Labor market exclusion",
                                     mediator == "income_4" ~ "Earnings (income)"),
                           levels = rev(c("Romantic relationship","Support from friends","Close friendships",
                                          "Labor market exclusion","Earnings (income)",
                                          "Depressive symptoms","Anxiety symptoms","Self-esteem")),
                           ordered = TRUE),
         miceadd = map(.x = data,
                       ~ miceadds::pool_mi(qhat = .x$pm, 
                                           u = .x$pm_se^2)),
         pm = map_dbl(.x = miceadd,
                      ~ summary(.x)$results),
         pm_full = map_chr(.x = miceadd,
                           ~ paste0(formatC(round(summary(.x)$results, 2), format = "f", digits = 2), " (", 
                                    formatC(round(summary(.x)$`(lower`, 2), format = "f", digits = 2), ", ", 
                                    formatC(round(summary(.x)$`upper)`, 2), format = "f", digits = 2), ")"))) %>% 
  ungroup() %>% 
  select(event_type, mediator, pm, pm_full)
write.csv(mediate_yin_est, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/mediate_yin_est")

prop_med_plot_data <- mediate_est %>% 
  ungroup() %>% 
  mutate(pm = as.numeric(formatC(round(pm, 1), format = "f", digits = 1)),
         event_type = factor(case_when(event_type == "child" ~ "Parenthood",
                                       event_type == "marr" ~ "Marriage")))

windowsFonts(Times = windowsFont("Times New Roman"))
plot_yin_prop_mediated <- ggplot(prop_med_plot_data, 
                             aes(x = event_type, 
                                 y = mediator,
                                 fill = pm)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_hline(yintercept = c(0.5, 3.5, 5.5, 8.5), colour = "black", linewidth = 1)+
  geom_text(aes(label = sprintf("%.1f", pm)), size = 4) +
  scale_fill_gradient2(low = "#2166AC",
                       mid = "white",
                       high = "#B2182B",
                       midpoint = 1,
                       name = "Proportion mediated (%)") +
  theme_minimal(base_size = 16, base_family = "Times New Roman") +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.text = element_text(face = "bold", color = "black"),
        legend.position = "bottom")

ggsave(filename = "plot_yin_prop_mediated.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 5, 
       height = 10,  
       bg="white",
       dpi=700)
