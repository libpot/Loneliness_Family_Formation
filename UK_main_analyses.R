###################################################
### UNDERSTANDING SOCIETY (UK HOUSEHOLD PANEL) ###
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
library(CMAverse)


# data loading
imp_ukhp_dataset_raw <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_ukhp_dataset")
ukhp_dataset <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/ukhp_dataset")
# n = 3,463 persons; 13,154 person-years

# data re-formatting 
imp_ukhp_dataset <- imp_ukhp_dataset_raw %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(evermar_dv, evercoh_dv, anychild_dv)) %>% 
  mutate(time = case_when(event_type == "evermar_dv" ~ lmar1y_dv,
                          event_type == "evercoh_dv" ~ coh1y_dv,
                          event_type == "anychild_dv" ~ ch1by_dv)) %>% 
  select(-c(ch1by_dv, lmar1y_dv, coh1y_dv))


# loneliness distribution
windowsFonts(Times = windowsFont("Times New Roman"))
ggplot(imp_ukhp_dataset_raw[imp_ukhp_dataset_raw$.imp == 1,], 
       aes(x = loneliness)) +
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
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP", 
       width = 5, 
       height = 5,  
       bg="white",
       dpi=400)


# fitting simple, unadjusted survival models
nonadj_models <- imp_ukhp_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness,
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                          ~ avg_comparisons(.x, type = "lp", # log-HR
                                            variables = list(loneliness = c(25,75)))),
         surv_prob_diff_unadj = map2(.x = unadj_model, 
                                    .y = data,
                                    ~ avg_comparisons(.x, type = "survival", # survival (non-event) probability
                                                      variables = list(loneliness = c(25,75)),
                                                      newdata = datagrid(time = 6,
                                                                         grid_type = "counterfactual",
                                                                         loneliness = c(25,75),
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

cox_cohab <- coxph(Surv(time, event) ~ ns(loneliness, knots = quantile(loneliness, probs = 0.50), Boundary.knots = quantile(loneliness, probs = c(0.00, 0.95))), 
                   data = nonadj_models[nonadj_models$event_type == "evercoh_dv",]$data[[1]], x = TRUE)
cox_marriage <- coxph(Surv(time, event) ~ ns(loneliness, knots = quantile(loneliness, probs = 0.50), Boundary.knots = quantile(loneliness, probs = c(0.00, 0.95))), 
                      data = nonadj_models[nonadj_models$event_type == "evermar_dv",]$data[[7]], x = TRUE)
cox_child <- coxph(Surv(time, event) ~ ns(loneliness, knots = quantile(loneliness, probs = 0.50), Boundary.knots = quantile(loneliness, probs = c(0.00, 0.95))), 
                   data = nonadj_models[nonadj_models$event_type == "anychild_dv",]$data[[8]], x = TRUE)

surv_curve_cohab <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                    data = nonadj_models[nonadj_models$event_type == "evercoh_dv",]$data[[1]],
                                    model = cox_cohab, 
                                    horizon=c(25, 75)) +
  #scale_y_continuous(limits = c(0.45, 1.00)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(r = 40, t = 40, b = 54),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

surv_curve_marriage <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                       data = nonadj_models[nonadj_models$event_type == "evermar_dv",]$data[[1]],
                                       model = cox_marriage, 
                                       horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness (0-100)",
       title = "Marriage") +
  scale_x_continuous(limits = c(0, 5.9)) +
  scale_y_continuous(limits = c(0.80, 1.00), breaks = c(0.8, 0.9, 1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 40, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15, face = "bold"),
        legend.title = element_text(size = 15, face = "bold", margin = margin(r = 15)),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low (25)", "Severe (75)"))
#guides(color = guide_legend(title.position = "top"))


surv_curve_child <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                    data = nonadj_models[nonadj_models$event_type == "anychild_dv",]$data[[8]],
                                    model = cox_child, 
                                    horizon=c(25, 75)) +
  scale_y_continuous(limits = c(0.88, 1.00), breaks = c(0.9, 0.95, 1.0)) +
  scale_x_continuous(limits = c(0, 5.9)) +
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
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)




### Inverse Probability of Treatment Weighting (IPTW) ###

# specifying exposure models
basic_adj <- loneliness ~ xgender + i_dvage + xmigrant_background + urbanity + disability + chronic_cond +
  xparent_education + xparent_employment + xparent_occupation + xliving_situation
ext_adj <- loneliness ~ xgender + i_dvage + xmigrant_background + urbanity + disability + chronic_cond +
  xparent_education + xparent_employment + xparent_occupation + xliving_situation +
  g_parent_relat + g_parent_confl + g_ncrr1 + e_friend_support + g_ypnpal + c_big5a_dv + c_big5n_dv + c_big5e_dv + 
  f_selfesteem + g_scghq1_dv + g_sf12mcs_dv + g_sclfsato

# fitting exposure models and creating weights
exp_models <- imp_ukhp_dataset_raw %>%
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
weighted_ukhp_data <- select(exp_models, .imp, weights_basic, weights_ext, weights_ext_trim)
save(weighted_ukhp_data, file = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/weighted_ukhp_data.RData")

load("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/weighted_data_analysis.RData")
# assessing covariate balance
summary(exp_models$weights_ext[[1]]) # extreme weights (> 10) -> trimming 
summary(exp_models$weights_ext_trim[[1]])

mean(exp_models$ESS_basic)
mean(exp_models$ESS_ext_trim)

love_plot_ext <- love.plot(exp_models$weights_ext[[5]], 
                           stats = "correlations",
                           sample.names = c("Original", "Weighted"),
                           thresholds = c(cor = .1),
                           var.names = c(i_dvage = "Age",
                                         xgender_male = "Male sex",
                                         "xmigrant_background_native-born" = "Migration background",
                                         urbanity_urban = "Urban residence",
                                         disability = "Disability",
                                         chronic_cond = "Chronic condition",
                                         xparent_education_lower = "Parental education",
                                         xparent_employment_employed = "Parental unemployment",
                                         xparent_occupation = "Parental occupation",
                                         xliving_situation_diverse = "Not living with biological parents",
                                         g_parent_relat = "Parent-child relationship quality",
                                         g_parent_confl = "Conflict with parents",
                                         g_ncrr1_single = "No steady relationship",
                                         g_ypnpal = "Number of close friends",
                                         e_friend_support = "Supportive friendships",
                                         c_big5a_dv = "Agreeableness",
                                         c_big5e_dv = "Extraversion",
                                         c_big5n_dv = "Neuroticism",
                                         f_selfesteem = "Self-esteem",
                                         g_scghq1_dv = "Mental distress (GHQ-12)",
                                         g_sf12mcs_dv = "Mental functioning (SF-12)",
                                         g_sclfsato = "Life satisfaction")) 

ggsave(filename = "love_plot_ext.jpeg",
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP", 
       width = 6,
       height = 6,
       device = "jpeg",
       dpi=400)

adj_outc_models <- imp_ukhp_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  left_join(., weighted_ukhp_data, by = ".imp") %>% 
  mutate(basic_adj_model = map2(.x = data, .y = weights_basic, 
                                ~ coxph_weightit(survival::Surv(time, event) ~ loneliness, 
                                                 vcov = "HC0", 
                                                 data = .x, weightit = .y)),
         ext_adj_model = map2(.x = data, .y = weights_ext_trim, 
                              ~ coxph_weightit(survival::Surv(time, event) ~ loneliness,
                                               vcov = "HC0", 
                                               data = .x, weightit = .y)),
         hazard_ratio_basic = map(.x = basic_adj_model,
                             ~ avg_comparisons(.x, type = "lp", # log-HR,
                                               variables = list(loneliness = c(25,75)))),
         surv_prob_diff_basic = map2(.x = basic_adj_model, 
                                     .y = data,
                                     ~ avg_comparisons(.x, type = "survival",
                                                       variables = list(loneliness = c(25,75)),
                                                       newdata = datagrid(time = 6,
                                                                          grid_type = "counterfactual",
                                                                          loneliness = c(25,75),
                                                                          newdata = .y))),
         hazard_ratio_ext = map(.x = ext_adj_model,
                                ~ avg_comparisons(.x, type = "lp", # log-HR
                                                  variables = list(loneliness = c(25,75)))),
         surv_prob_diff_ext = map2(.x = ext_adj_model,
                                   .y = data,
                                   ~ avg_comparisons(.x, type = "survival",
                                                     variables = list(loneliness = c(25,75)),
                                                     newdata = datagrid(time = 6,
                                                                        grid_type = "counterfactual",
                                                                        loneliness = c(25,75),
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
write.csv(combined_results_raw, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/combined_results_raw")


combined_results <- combined_results_raw %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(`2.5 %`, 2), format = "f", digits = 2), ", ", 
                      formatC(round(`97.5 %`, 2), format = "f", digits = 2), ")")) %>% 
  select(adjustment, event_type, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") %>% 
  arrange(effect) %>% 
  select(effect, adjustment, evercoh_dv, evermar_dv, anychild_dv)
write.csv(combined_results, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/combined_results")


# visualizing adjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

adj_cox_cohab <- coxph(Surv(time, event) ~ ns(loneliness, knots = quantile(loneliness, probs = 0.50), Boundary.knots = quantile(loneliness, probs = c(0.00, 0.95))) +
                                           xgender + i_dvage + xmigrant_background + urbanity + disability + chronic_cond + xparent_education + xparent_employment + xparent_occupation + xliving_situation + g_parent_relat + g_parent_confl + g_ncrr1 + e_friend_support + g_ypnpal + c_big5a_dv + c_big5n_dv + c_big5e_dv + f_selfesteem + g_scghq1_dv + g_sf12mcs_dv + g_sclfsato, 
                       data = nonadj_models[nonadj_models$event_type == "evercoh_dv",]$data[[3]], x = TRUE)
adj_cox_marriage <- coxph(Surv(time, event) ~ ns(loneliness, knots = quantile(loneliness, probs = 0.50), Boundary.knots = quantile(loneliness, probs = c(0.00, 0.95))) +
                                              xgender + i_dvage + xmigrant_background + urbanity + disability + chronic_cond + xparent_education + xparent_employment + xparent_occupation + xliving_situation + g_parent_relat + g_parent_confl + g_ncrr1 + e_friend_support + g_ypnpal + c_big5a_dv + c_big5n_dv + c_big5e_dv + f_selfesteem + g_scghq1_dv + g_sf12mcs_dv + g_sclfsato, 
                          data = nonadj_models[nonadj_models$event_type == "evermar_dv",]$data[[3]], x = TRUE)
adj_cox_child <- coxph(Surv(time, event) ~ ns(loneliness, knots = quantile(loneliness, probs = 0.50), Boundary.knots = quantile(loneliness, probs = c(0.00, 0.95))) +
                                           xgender + i_dvage + xmigrant_background + urbanity + disability + chronic_cond + xparent_education + xparent_employment + xparent_occupation + xliving_situation + g_parent_relat + g_parent_confl + g_ncrr1 + e_friend_support + g_ypnpal + c_big5a_dv + c_big5n_dv + c_big5e_dv + f_selfesteem + g_scghq1_dv + g_sf12mcs_dv + g_sclfsato, 
                       data = nonadj_models[nonadj_models$event_type == "anychild_dv",]$data[[3]], x = TRUE)

adj_surv_curve_cohab <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                        data = nonadj_models[nonadj_models$event_type == "evercoh_dv",]$data[[1]],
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

adj_surv_curve_marriage <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                           data = nonadj_models[nonadj_models$event_type == "evermar_dv",]$data[[1]],
                                           model = adj_cox_marriage, 
                                           horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness (0-100)",
       title = "Marriage") +
  scale_x_continuous(limits = c(0, 5.9)) +
  scale_y_continuous(limits = c(0.80, 1.00), breaks = c(0.8, 0.9, 1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 40, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15, face = "bold"),
        legend.title = element_text(size = 15, face = "bold", margin = margin(r = 15)),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low (25)", "Severe (75)"))

adj_surv_curve_child <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                        data = nonadj_models[nonadj_models$event_type == "anychild_dv",]$data[[3]],
                                        model = adj_cox_child, 
                                        horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
  scale_y_continuous(breaks = c(0.9, 0.95, 1.0)) +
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
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)




###########################
### MEDIATION ANALYSIS ###
#########################

confounders_basic <- c("xgender", "i_dvage", "xmigrant_background", "urbanity", "disability", "chronic_cond", 
                       "xparent_education", "xparent_employment", "xparent_occupation", "xliving_situation")
confounders_ext <- c("xgender", "i_dvage", "xmigrant_background", "urbanity", "disability", "chronic_cond", 
                     "xparent_education", "xparent_employment", "xparent_occupation", "xliving_situation",
                     "g_parent_relat", "g_parent_confl", "g_ncrr1", "e_friend_support", "g_ypnpal", 
                     "c_big5a_dv", "c_big5n_dv", "c_big5e_dv", "f_selfesteem", "g_scghq1_dv", "g_sf12mcs_dv", "g_sclfsato")

mediate_imp_ukhp_dataset <- imp_ukhp_dataset %>% 
  pivot_longer(names_to = "mediator",
               values_to = "mediator_value",
               cols = c(j_ncrr1, k_friend_support, j_ypnpal,
                        j_selfesteem, j_scghq1_dv, j_sf12mcs_dv, j_sclfsato, 
                        j_fimnlabgrs_dv, k_labor_market_excl))

mediate_ukhp_models <- mediate_imp_ukhp_dataset %>% 
  group_by(.imp, event_type, mediator) %>% 
  nest() %>% 
  filter(event_type %in% c("evercoh_dv", "evermar_dv")) %>% 
  mutate(cmest = map2(.x = data,
                      .y = mediator,
                      ~ cmest(data = .x,
                              model = "rb", # regression-based method
                              outcome = "time", 
                              event = "event",
                              exposure = "loneliness",
                              mediator = "mediator_value", 
                              basec = confounders_ext, 
                              EMint = FALSE,
                              mreg = ifelse(.y %in% c("j_ncrr1", "k_labor_market_excl"), list("logistic"), list("linear")), 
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

mediate_ukhp_est <- select(mediate_ukhp_models, pm, pm_se) %>% 
  group_by(event_type, mediator) %>% 
  nest() %>% 
  mutate(mediator = factor(case_when(mediator == "j_ncrr1" ~ "Romantic relationship",
                                     mediator == "k_friend_support" ~ "Support from friends",
                                     mediator == "j_ypnpal" ~ "Number of close friendships",
                                     mediator == "j_sf12mcs_dv" ~ "Mental functioning (SF-12)",
                                     mediator == "j_scghq1_dv" ~ "Mental distress (GHQ-12)",
                                     mediator == "j_selfesteem" ~ "Self-esteem",
                                     mediator == "j_sclfsato" ~ "Life satisfaction",
                                     mediator == "k_labor_market_excl" ~ "Labor market exclusion",
                                     mediator == "j_fimnlabgrs_dv" ~ "Earnings (income)"),
                           levels = rev(c("Romantic relationship","Support from friends","Number of close friendships",
                                          "Labor market exclusion","Earnings (income)",
                                          "Mental functioning (SF-12)","Mental distress (GHQ-12)","Self-esteem","Life satisfaction")),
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
write.csv(mediate_ukhp_est, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/mediate_ukhp_est")

prop_med_plot_ukhp_data <- mediate_ukhp_est %>% 
  ungroup() %>% 
  mutate(pm = as.numeric(formatC(round(pm, 1), format = "f", digits = 1)),
         event_type = factor(case_when(event_type == "evercoh_dv" ~ "Cohabitation")))

windowsFonts(Times = windowsFont("Times New Roman"))
plot_ukhp_prop_mediated <- ggplot(prop_med_plot_ukhp_data, 
                             aes(x = event_type, 
                                 y = mediator,
                                 fill = pm)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_hline(yintercept = c(0.5, 4.5, 6.5, 9.5), colour = "black", linewidth = 1)+
  geom_text(aes(label = sprintf("%.1f", pm)), size = 4) +
  scale_fill_gradient2(low = "#2166AC",
                       mid = "white",
                       high = "#B2182B",
                       midpoint = 1,
                       name = "Proportion mediated (%)") +
  theme_minimal(base_size = 15, base_family = "Times New Roman") +
  labs(title = "UK Household Panel \n(Understanding Society)") +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        plot.margin = margin(r = 45, t = 5),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        axis.text = element_text(face = "bold", color = "black"),
        legend.text = element_text(size = 12), 
        legend.title =  element_text(size = 12),
        legend.position = "bottom")

ggsave(filename = "plot_ukhp_prop_mediated.jpeg",
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP", 
       width = 4.6, 
       height = 8,  
       bg="white",
       dpi=700)

