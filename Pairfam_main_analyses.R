##################################################
#### Pairfam (FReDA) Family-Demographic Panel ####
##################################################
############### MAIN ANALYSES ####################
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
library(CMAverse)


# data loading
imp_freda_dataset_raw <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_freda_dataset")
freda_dataset <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/freda_dataset")
# n = 3,172 persons; 15,619 person-years

# loneliness distribution
ggplot(imp_freda_dataset_raw[imp_freda_dataset_raw$.imp == 1,], 
       aes(x = loneliness_4)) +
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
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam", 
       width = 5, 
       height = 5,  
       bg="white",
       dpi=400)

# data re-formatting 
imp_freda_dataset <- imp_freda_dataset_raw %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(mar, coh, child)) %>% 
  mutate(time = case_when(event_type == "mar" ~ firstmar_dat,
                          event_type == "coh" ~ firstcoh_dat,
                          event_type == "child" ~ firstchild_dat)) %>% 
  select(-c(firstmar_dat, firstcoh_dat, firstchild_dat))

# fitting simple, unadjusted survival models
nonadj_models <- imp_freda_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_4,
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_4 = c(25,75)))),
         surv_prob_diff_unadj = map2(.x = unadj_model, 
                                     .y = data,
                                     ~ avg_comparisons(.x, type = "survival", # survival (non-event) probability
                                                       variables = list(loneliness_4 = c(25,75)),
                                                       newdata = datagrid(time = 8,
                                                                          grid_type = "counterfactual",
                                                                          loneliness_4 = c(25,75),
                                                                          newdata = .y))))

nonadj_results <- select(nonadj_models, hazard_ratio_unadj, surv_prob_diff_unadj) %>% 
  pivot_longer(cols = c(hazard_ratio_unadj, surv_prob_diff_unadj), names_to = "effect", values_to = "contrasts") %>% 
  group_by(event_type, effect) %>% 
  nest() %>% 
  mutate(contrasts = map(.x = data, 
                         ~ summary(mice::pool(.x$contrasts), conf.int = TRUE))) %>% # pooling according to Rubin's rules
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`),
                ~ case_when(effect == "hazard_ratio_unadj" ~ exp(.x),
                            effect == "surv_prob_diff_unadj" ~ .x*100)),
         adjustment = "none") %>% 
  select(event_type, adjustment, effect, estimate, `2.5 %`, `97.5 %`) 

# visualizing unadjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

cox_cohab <- coxph(Surv(time, event) ~ ns(loneliness_4, knots = quantile(loneliness_4, probs = 0.50), Boundary.knots = quantile(loneliness_4, probs = c(0.00, 0.95))), 
                   data = nonadj_models[nonadj_models$event_type == "coh",]$data[[1]], x = TRUE)
cox_marriage <- coxph(Surv(time, event) ~ ns(loneliness_4, knots = quantile(loneliness_4, probs = 0.50), Boundary.knots = quantile(loneliness_4, probs = c(0.00, 0.95))), 
                      data = nonadj_models[nonadj_models$event_type == "mar",]$data[[1]], x = TRUE)
cox_child <- coxph(Surv(time, event) ~ ns(loneliness_4, knots = quantile(loneliness_4, probs = 0.50), Boundary.knots = quantile(loneliness_4, probs = c(0.00, 0.95))), 
                   data = nonadj_models[nonadj_models$event_type == "child",]$data[[8]], x = TRUE)

surv_curve_cohab <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                    data = nonadj_models[nonadj_models$event_type == "coh",]$data[[1]],
                                    model = cox_cohab, 
                                    horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(r = 40, t = 40, b = 54),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

surv_curve_marriage <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                       data = nonadj_models[nonadj_models$event_type == "mar",]$data[[1]],
                                       model = cox_marriage, 
                                       horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness (0-100)",
       title = "Marriage") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 40, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15, face = "bold"),
        legend.title = element_text(size = 15, face = "bold", margin = margin(r = 15)),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low (25)", "Severe (75)"))
#guides(color = guide_legend(title.position = "top"))


surv_curve_child <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                    data = nonadj_models[nonadj_models$event_type == "child",]$data[[8]],
                                    model = cox_child, 
                                    horizon=c(25, 75)) +
  #scale_x_continuous(limits = c(0, 9.83)) +
  #scale_y_continuous(limits = c(0.70, 1.00)) +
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
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)




### Inverse Probability of Treatment Weighting (IPTW) ###

# specifying exposure models
basic_adj <- loneliness_4 ~ age + sex + migrant_backgr + sexual_orient_1 + urbanity + phys_health_1 + disability_1 + 
                            parent_education + parent_income + parent_employment + living_situation_1

ext_adj <- loneliness_4 ~ age + sex + migrant_backgr + sexual_orient_1 + urbanity + phys_health_1 + disability_1 + 
                          parent_education + parent_income + parent_employment + living_situation_1 + 
                          parent_bond + parent_conflict + relationship_1 + friend_satisf_1 + 
                          extraversion_2 + agreeableness_2 + neuroticism_2 + 
                          selfesteem_1 + depressive_1 + life_satisf_1 

probe_iptw <- weightit(ext_adj,
                       data = nonadj_models$data[[1]],
                       method = "gbm", # generalized boosted modeling (GBM)
                       criterion = "p.mean", # minimizes treatment-covariate correlations
                       estimand = "ATE")

# fitting exposure models and creating weights
exp_models <- imp_freda_dataset_raw %>%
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
                                      estimand = "ATE")),
         ESS_basic = map_dbl(.x = weights_basic,
                             ~ summary(.x)$effective.sample.size["Weighted",]), 
         weights_ext_trim = map(.x = weights_ext, 
                                ~ trim(.x, at = .99)),
         ESS_ext_trim = map_dbl(.x = weights_ext_trim,
                                ~ summary(.x)$effective.sample.size["Weighted",]))
weighted_freda_data <- select(exp_models, .imp, weights_basic, weights_ext, weights_ext_trim)
save(weighted_freda_data, file = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/weighted_freda_data.RData")

# assessing covariate balance
summary(exp_models$weights_ext[[1]]) # extreme weights (> 10) -> trimming 
summary(exp_models$weights_ext_trim[[1]])

mean(exp_models$ESS_basic)
mean(exp_models$ESS_ext_trim)

love_plot_ext <- love.plot(exp_models$weights_basic[[3]], 
                           stats = "correlations",
                           sample.names = c("Original", "Weighted"),
                           thresholds = c(cor = .1),
                           var.names = c(age = "Age",
                                         sex_male = "Male sex",
                                         migrant_backgr = "Migration background",
                                         sexual_orient_1 = "Sexual minority",
                                         urbanity_urban = "Urban residence",
                                         disability_1 = "Disability",
                                         "phys_health_1_satisfactory-very good" = "Good physical health",
                                         parent_education_lower = "Low parental education",
                                         parent_employment_unemployed = "Parental unemployment",
                                         parent_income = "Parental income",
                                         "living_situation_1_with both parents" = "Living with biological parents",
                                         parent_bond = "Emotional closeness with parents",
                                         parent_conflict = "Conflict with parents",
                                         relationship_1 = "Steady relationship",
                                         friend_satisf_1 = "Friendship satisfaction",
                                         agreeableness_2 = "Agreeableness",
                                         extraversion_2 = "Extraversion",
                                         neuroticism_2 = "Neuroticism",
                                         selfesteem_1 = "Self-esteem",
                                         life_satisf_1 = "Life satisfaction",
                                         depressive_1 = "Depressive symptoms")) 

ggsave(filename = "love_plot_ext.jpeg",
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam", 
       width = 6,
       height = 6,
       device = "jpeg",
       dpi=400)

load("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/weighted_freda_data.RData")
adj_outc_models <- imp_freda_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  left_join(., weighted_freda_data, by = ".imp") %>% 
  mutate(basic_adj_model = map2(.x = data, .y = weights_basic, 
                                ~ coxph_weightit(survival::Surv(time, event) ~ loneliness_4, 
                                                 vcov = "HC0", 
                                                 data = .x, weightit = .y)),
         ext_adj_model = map2(.x = data, .y = weights_ext_trim, 
                              ~ coxph_weightit(survival::Surv(time, event) ~ loneliness_4,
                                               vcov = "HC0", 
                                               data = .x, weightit = .y)),
         hazard_ratio_basic = map(.x = basic_adj_model,
                                  ~ avg_comparisons(.x, type = "lp", # log-HR,
                                                    variables = list(loneliness_4 = c(25,75)))),
         surv_prob_diff_basic = map2(.x = basic_adj_model, 
                                     .y = data,
                                     ~ avg_comparisons(.x, type = "survival",
                                                       variables = list(loneliness_4 = c(25,75)),
                                                       newdata = datagrid(time = 8,
                                                                          grid_type = "counterfactual",
                                                                          loneliness_4 = c(25,75),
                                                                          newdata = .y))),
         hazard_ratio_ext = map(.x = ext_adj_model,
                                ~ avg_comparisons(.x, type = "lp", # log-HR
                                                  variables = list(loneliness_4 = c(25,75)))),
         surv_prob_diff_ext = map2(.x = ext_adj_model,
                                   .y = data,
                                   ~ avg_comparisons(.x, type = "survival",
                                                     variables = list(loneliness_4 = c(25,75)),
                                                     newdata = datagrid(time = 8,
                                                                        grid_type = "counterfactual",
                                                                        loneliness_4 = c(25,75),
                                                                        newdata = .y))))

adj_results <- select(adj_outc_models, hazard_ratio_basic:surv_prob_diff_ext) %>% 
  pivot_longer(cols = c(hazard_ratio_basic:surv_prob_diff_ext), names_to = "effect", values_to = "contrasts") %>% 
  group_by(effect, event_type) %>%  nest() %>% 
  mutate(contrasts = map(.x = data, ~ summary(pool(.x$contrasts), conf.int = TRUE))) %>% # pooling according to Rubin's rules
  select(contrasts) %>% unnest() %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`),
                ~ case_when(effect %in% c("hazard_ratio_basic","hazard_ratio_ext") ~ exp(.x),
                            effect %in% c("surv_prob_diff_basic","surv_prob_diff_ext") ~ .x*100)),
         adjustment = case_when(effect %in% c("hazard_ratio_basic","surv_prob_diff_basic") ~ "basic",
                                effect %in% c("hazard_ratio_ext","surv_prob_diff_ext") ~ "full")) %>% 
  select(event_type, adjustment, effect, estimate, `2.5 %`, `97.5 %`)

# summarizing effect estimates
combined_results_raw <- bind_rows(nonadj_results, adj_results) %>% 
  mutate(effect = str_remove(effect, "_(unadj|basic|ext)$"))
write.csv(combined_results_raw, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/combined_results_raw")


combined_results <- combined_results_raw %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(adjustment, event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>% 
  arrange(effect) %>% 
  select(effect, adjustment, coh, mar, child)
write.csv(combined_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/combined_results")

# visualizing adjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

adj_cox_cohab <- coxph(Surv(time, event) ~ ns(loneliness_4, knots = quantile(loneliness_4, probs = 0.50), Boundary.knots = quantile(loneliness_4, probs = c(0.00, 0.95))) +
                                           age + sex + migrant_backgr + sexual_orient_1 + urbanity + phys_health_1 + disability_1 + parent_education + parent_income + parent_employment + living_situation_1 + parent_bond + parent_conflict + relationship_1 + friend_satisf_1 + extraversion_2 + agreeableness_2 + neuroticism_2 + selfesteem_1 + depressive_1 + life_satisf_1, 
                       data = nonadj_models[nonadj_models$event_type == "coh",]$data[[1]], x = TRUE)
adj_cox_marriage <- coxph(Surv(time, event) ~ ns(loneliness_4, knots = quantile(loneliness_4, probs = 0.50), Boundary.knots = quantile(loneliness_4, probs = c(0.00, 0.95))) +
                                              age + sex + migrant_backgr + sexual_orient_1 + urbanity + phys_health_1 + disability_1 + parent_education + parent_income + parent_employment + living_situation_1 + parent_bond + parent_conflict + relationship_1 + friend_satisf_1 + extraversion_2 + agreeableness_2 + neuroticism_2 + selfesteem_1 + depressive_1 + life_satisf_1,
                          data = nonadj_models[nonadj_models$event_type == "mar",]$data[[1]], x = TRUE)
adj_cox_child <- coxph(Surv(time, event) ~ ns(loneliness_4, knots = quantile(loneliness_4, probs = 0.50), Boundary.knots = quantile(loneliness_4, probs = c(0.00, 0.95))) +
                                           age + sex + migrant_backgr + sexual_orient_1 + urbanity + phys_health_1 + disability_1 + parent_education + parent_income + parent_employment + living_situation_1 + parent_bond + parent_conflict + relationship_1 + friend_satisf_1 + extraversion_2 + agreeableness_2 + neuroticism_2 + selfesteem_1 + depressive_1 + life_satisf_1, 
                       data = nonadj_models[nonadj_models$event_type == "child",]$data[[1]], x = TRUE)

adj_surv_curve_cohab <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                        data = nonadj_models[nonadj_models$event_type == "coh",]$data[[1]],
                                        model = adj_cox_cohab, 
                                        horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(r = 40, t = 40, b = 54),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

adj_surv_curve_marriage <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                           data = nonadj_models[nonadj_models$event_type == "mar",]$data[[1]],
                                           model = adj_cox_marriage, 
                                           horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness (0-100)",
       title = "Marriage") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 40, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15, face = "bold"),
        legend.title = element_text(size = 15, face = "bold", margin = margin(r = 15)),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low (25)", "Severe (75)"))

adj_surv_curve_child <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                        data = nonadj_models[nonadj_models$event_type == "child",]$data[[1]],
                                        model = adj_cox_child, 
                                        horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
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
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)


###########################
### MEDIATION ANALYSIS ###
#########################

confounders_basic <- c("age", "sex", "migrant_backgr", "sexual_orient_1", "urbanity", "phys_health_1", "disability_1", 
                       "parent_education", "parent_income", "parent_employment", "living_situation_1")
confounders_ext <- c("age", "sex", "migrant_backgr", "sexual_orient_1", "urbanity", "phys_health_1", "disability_1", 
                     "parent_education", "parent_income", "parent_employment", "living_situation_1", 
                     "parent_bond", "parent_conflict", "relationship_1", "friend_satisf_1", 
                     "extraversion_2", "agreeableness_2", "neuroticism_2", 
                     "selfesteem_1", "depressive_1", "life_satisf_1")

mediate_imp_freda_dataset <- imp_freda_dataset %>% 
  pivot_longer(names_to = "mediator",
               values_to = "mediator_value",
               cols = c(relationship_6, friend_satisf_6, friend_number_6,
                        selfesteem_6, life_satisf_6, psych_distress_6, depressive_6,
                        labor_market_excl_6, income_6))

mediate_freda_models <- mediate_imp_freda_dataset %>% 
  group_by(.imp, event_type, mediator) %>% 
  nest() %>% 
  filter(event_type %in% c("coh", "child")) %>% 
  mutate(cmest = map2(.x = data,
                      .y = mediator,
                      ~ cmest(data = .x,
                              model = "rb", # regression-based method
                              outcome = "time", 
                              event = "event",
                              exposure = "loneliness_4",
                              mediator = "mediator_value", 
                              basec = confounders_ext, 
                              EMint = FALSE,
                              mreg = ifelse(.y %in% c("relationship_6", "labor_market_excl_6"), list("logistic"), list("linear")), 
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


mediate_freda_est <- select(mediate_freda_models, pm, pm_se) %>% 
  group_by(event_type, mediator) %>% 
  nest() %>% 
  mutate(mediator = factor(case_when(mediator == "relationship_6" ~ "Romantic relationship",
                                     mediator == "friend_satisf_6" ~ "Satisfaction with friendships",
                                     mediator == "friend_number_6" ~ "Number of close friendships",
                                     mediator == "depressive_6" ~ "Depressive symptoms",
                                     mediator == "psych_distress_6" ~ "Psychological distress",
                                     mediator == "selfesteem_6" ~ "Self-esteem",
                                     mediator == "life_satisf_6" ~ "Life satisfaction",
                                     mediator == "labor_market_excl_6" ~ "Labor market exclusion",
                                     mediator == "income_6" ~ "Earnings (income)"),
                           levels = rev(c("Romantic relationship","Satisfaction with friendships","Number of close friendships",
                                          "Labor market exclusion","Earnings (income)",
                                          "Depressive symptoms","Psychological distress","Self-esteem","Life satisfaction")),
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
write.csv(mediate_freda_est, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/Pairfam/mediate_freda_est")

