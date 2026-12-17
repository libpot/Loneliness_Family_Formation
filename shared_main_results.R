library(tidyverse)
library(mice)
library(survival)
library(splines)
library(marginaleffects)
library(mice)
library(contsurvplot)
library(cowplot)


#############
### SOEP ###
############

# data loading
imp_soep_dataset_raw <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/imp_soep_dataset")
soep_dataset <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/soep_dataset")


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


# loneliness distribution
loneliness_soep <- ggplot(imp_soep_dataset_raw[imp_soep_dataset_raw$.imp == 1,], 
       aes(x = loneliness_2013)) +
  geom_density(fill = "lightgray", alpha = 0.3, adjust = 2.5) +
  geom_vline(aes(xintercept = 25, color = "Low"), linewidth = 1) +
  geom_vline(aes(xintercept = 75, color = "Elevated"), linewidth = 1) +
  scale_color_manual(name = "", values = c("Low" = "#F8766D", "Elevated" = "#00BFC4")) +
  theme_classic() +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels = c("0", "25\nLow", "50", "75\nElevated", "100")) +
  labs(title = "SOEP (Germany)",
       x = "",
       y = "") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(t = 40, r = 5, b = 5, l = 5),
        axis.text.x = element_text(size = 14),
        text = element_text(size = 14, family = "Times"),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

# fitting simple, unadjusted survival models
nonadj_models_soep <- imp_soep_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  filter(.imp == 1) %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ loneliness_2013,
                                   robust = T, data = .x)), 
         hazard_ratio_unadj = map(.x = unadj_model, 
                                  ~ avg_comparisons(.x, type = "lp", # log-HR
                                                    variables = list(loneliness_2013 = c(25,75)))),
         surv_prob_diff_unadj = map2(.x = unadj_model, 
                                     .y = data,
                                     ~ avg_comparisons(.x, type = "survival", # survival (non-event) probability
                                                       variables = list(loneliness_2013 = c(25,75)),
                                                       newdata = datagrid(time = 10,
                                                                          grid_type = "counterfactual",
                                                                          loneliness_2013 = c(25,75),
                                                                          newdata = .y))))

# visualizing unadjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

cox_cohab_soep <- coxph(Surv(time, event) ~ loneliness_2013,
                   data = nonadj_models_soep[nonadj_models_soep$event_type == "cohabitation",]$data[[1]], x = TRUE)
cox_marriage_soep <- coxph(Surv(time, event) ~ loneliness_2013,
                      data = nonadj_models_soep[nonadj_models_soep$event_type == "marriage",]$data[[1]], x = TRUE)
cox_child_soep <- coxph(Surv(time, event) ~ loneliness_2013,
                   data = nonadj_models_soep[nonadj_models_soep$event_type == "childbirth",]$data[[1]], x = TRUE)

surv_curve_cohab_soep <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2013", 
                                    data = nonadj_models_soep[nonadj_models_soep$event_type == "cohabitation",]$data[[1]],
                                    model = cox_cohab_soep, 
                                    horizon=c(25, 75)) +
  #scale_y_continuous(limits = c(0.45, 1.00)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        plot.margin = margin(r = 40, t = 25, b = 44),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

surv_curve_marriage_soep <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2013", 
                                       data = nonadj_models_soep[nonadj_models_soep$event_type == "marriage",]$data[[1]],
                                       model = cox_marriage_soep, 
                                       horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness",
       title = "Marriage") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 25, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15, margin = margin(r = 15)),
        legend.box.margin = margin(t = -10),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low", "Elevated"))
#guides(color = guide_legend(title.position = "top"))


surv_curve_child_soep <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2013", 
                                    data = nonadj_models_soep[nonadj_models_soep$event_type == "childbirth",]$data[[1]],
                                    model = cox_child_soep, 
                                    horizon=c(25, 75)) +
  #scale_x_continuous(limits = c(0, 9.83)) +
  #scale_y_continuous(limits = c(0.70, 1.00)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        panel.grid = element_blank(),
        plot.margin = margin(r = 40, t = 25, b = 44),
        legend.position = "none",
        text = element_text(size = 14, family = "Times"))

combined_unadj_surv_curves_soep <- plot_grid(surv_curve_cohab_soep, surv_curve_marriage_soep, surv_curve_child_soep,
                                        ncol = 3) +
  draw_label("SOEP (Germany)", 
             fontface = "bold",
             x = 0.5, hjust = 0.5,   
             y = 0.995, vjust = 0.995,
             size = 16, fontfamily = "Times") +
  theme(plot.margin = margin(t = 40))





################
### PAIRFAM ###
###############

# data loading
imp_freda_dataset_raw <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/imp_freda_dataset")
freda_dataset <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/freda_dataset")

# loneliness distribution
loneliness_pairfam <- ggplot(imp_freda_dataset_raw[imp_freda_dataset_raw$.imp == 1,], 
       aes(x = loneliness_4)) +
  geom_density(fill = "lightgray", alpha = 0.3, adjust = 2.5) +
  geom_vline(aes(xintercept = 25, color = "Low"), linewidth = 1) +
  geom_vline(aes(xintercept = 75, color = "Elevated"), linewidth = 1) +
  scale_color_manual(name = "", values = c("Low" = "#F8766D", "Elevated" = "#00BFC4")) +
  theme_classic() +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels = c("0", "25\nLow", "50", "75\nElevated", "100")) +
  labs(title = "Pairfam (Germany)",
       x = "",
       y = "") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(t = 40, r = 5, b = 5, l = 5),
        text = element_text(size = 14, family = "Times"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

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
nonadj_models_pairfam <- imp_freda_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  filter(.imp == 1) %>%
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
# visualizing unadjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

cox_cohab_pairfam <- coxph(Surv(time, event) ~ loneliness_4,
                   data = nonadj_models_pairfam[nonadj_models_pairfam$event_type == "coh",]$data[[1]], x = TRUE)
cox_marriage_pairfam <- coxph(Surv(time, event) ~ loneliness_4,
                      data = nonadj_models_pairfam[nonadj_models_pairfam$event_type == "mar",]$data[[1]], x = TRUE)
cox_child_pairfam <- coxph(Surv(time, event) ~ loneliness_4,
                   data = nonadj_models_pairfam[nonadj_models_pairfam$event_type == "child",]$data[[1]], x = TRUE)

surv_curve_cohab_pairfam <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                    data = nonadj_models_pairfam[nonadj_models_pairfam$event_type == "coh",]$data[[1]],
                                    model = cox_cohab_pairfam, 
                                    horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        plot.margin = margin(r = 40, t = 30, b = 44),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

surv_curve_marriage_pairfam <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                       data = nonadj_models_pairfam[nonadj_models_pairfam$event_type == "mar",]$data[[1]],
                                       model = cox_marriage_pairfam, 
                                       horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness",
       title = "Marriage") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 30, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15, margin = margin(r = 15)),
        legend.box.margin = margin(t = -10),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low", "Elevated"))
#guides(color = guide_legend(title.position = "top"))


surv_curve_child_pairfam <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_4", 
                                    data = nonadj_models_pairfam[nonadj_models_pairfam$event_type == "child",]$data[[1]],
                                    model = cox_child_pairfam, 
                                    horizon=c(25, 75)) +
  #scale_x_continuous(limits = c(0, 9.83)) +
  #scale_y_continuous(limits = c(0.70, 1.00)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        panel.grid = element_blank(),
        plot.margin = margin(r = 40, t = 30, b = 44),
        legend.position = "none",
        text = element_text(size = 14, family = "Times"))

combined_unadj_surv_curves_pairfam <- plot_grid(surv_curve_cohab_pairfam, surv_curve_marriage_pairfam, surv_curve_child_pairfam,
                                        ncol = 3) +
  draw_label("Pairfam (Germany)", 
             fontface = "bold",
             x = 0.5, hjust = 0.5,   
             y = 0.995, vjust = 0.995,
             size = 16, fontfamily = "Times") +
  theme(plot.margin = margin(t = 30))





#############
### UKHP ###
############

# data loading
imp_ukhp_dataset_raw <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/imp_ukhp_dataset")
ukhp_dataset <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/ukhp_dataset")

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
loneliness_ukhp <- ggplot(imp_ukhp_dataset_raw[imp_ukhp_dataset_raw$.imp == 1,], 
       aes(x = loneliness)) +
  geom_density(fill = "lightgray", alpha = 0.3, adjust = 2.5) +
  geom_vline(aes(xintercept = 25, color = "Low"), linewidth = 1) +
  geom_vline(aes(xintercept = 75, color = "Elevated"), linewidth = 1) +
  scale_color_manual(name = "", values = c("Low" = "#F8766D", "Elevated" = "#00BFC4")) +
  theme_classic() +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels = c("0", "25\nLow", "50", "75\nElevated", "100")) +
  labs(title = "Understanding Society (UK)",
       x = "",
       y = "") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(t = 20, r = 5, b = 5, l = 5),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())


# fitting simple, unadjusted survival models
nonadj_models_ukhp <- imp_ukhp_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  filter(.imp == 1) %>% 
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

# visualizing unadjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

cox_cohab_ukhp <- coxph(Surv(time, event) ~ loneliness, 
                   data = nonadj_models_ukhp[nonadj_models_ukhp$event_type == "evercoh_dv",]$data[[1]], x = TRUE)
cox_marriage_ukhp <- coxph(Surv(time, event) ~ loneliness, 
                      data = nonadj_models_ukhp[nonadj_models_ukhp$event_type == "evermar_dv",]$data[[1]], x = TRUE)
cox_child_ukhp <- coxph(Surv(time, event) ~ loneliness,
                   data = nonadj_models_ukhp[nonadj_models_ukhp$event_type == "anychild_dv",]$data[[1]], x = TRUE)

surv_curve_cohab_ukhp <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                    data = nonadj_models_ukhp[nonadj_models_ukhp$event_type == "evercoh_dv",]$data[[1]],
                                    model = cox_cohab_ukhp, 
                                    horizon=c(25, 75)) +
  #scale_y_continuous(limits = c(0.45, 1.00)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        plot.margin = margin(r = 40, t = 30, b = 44),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

surv_curve_marriage_ukhp <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                       data = nonadj_models_ukhp[nonadj_models_ukhp$event_type == "evermar_dv",]$data[[1]],
                                       model = cox_marriage_ukhp, 
                                       horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness",
       title = "Marriage") +
  scale_x_continuous(limits = c(0, 5.9)) +
  scale_y_continuous(limits = c(0.75, 1.00), breaks = c(0.8, 0.9, 1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 30, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15, margin = margin(r = 15)),
        legend.box.margin = margin(t = -10),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low", "Elevated"))
#guides(color = guide_legend(title.position = "top"))


surv_curve_child_ukhp <- plot_surv_lines(time ="time", status = "event", variable = "loneliness", 
                                    data = nonadj_models_ukhp[nonadj_models_ukhp$event_type == "anychild_dv",]$data[[1]],
                                    model = cox_child_ukhp, 
                                    horizon=c(25, 75)) +
  scale_y_continuous(limits = c(0.88, 1.00), breaks = c(0.9, 0.95, 1.0)) +
  scale_x_continuous(limits = c(0, 5.9)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        panel.grid = element_blank(),
        plot.margin = margin(r = 40, t = 30, b = 44),
        legend.position = "none",
        text = element_text(size = 14, family = "Times"))

combined_unadj_surv_curves_ukhp <- plot_grid(surv_curve_cohab_ukhp, surv_curve_marriage_ukhp, surv_curve_child_ukhp,
                                        ncol = 3) +
  draw_label("Understanding Society (UK)", 
             fontface = "bold",
             x = 0.5, hjust = 0.5,   
             y = 0.995, vjust = 0.995,
             size = 16, fontfamily = "Times") +
  theme(plot.margin = margin(t = 30))



#######################
### YOUNG IN NORWAY ###
#######################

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

# loneliness distribution
loneliness_yin <- ggplot(imp_family_form_dataset_raw[imp_family_form_dataset_raw$.imp == 1,], 
       aes(x = loneliness_2)) +
  geom_density(fill = "lightgray", alpha = 0.3, adjust = 2.5) +
  geom_vline(aes(xintercept = 25, color = "Low"), linewidth = 1) +
  geom_vline(aes(xintercept = 75, color = "Elevated"), linewidth = 1) +
  scale_color_manual(name = "", values = c("Low" = "#F8766D", "Elevated" = "#00BFC4")) +
  theme_classic() +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels = c("0", "25\nLow", "50", "75\nElevated", "100")) +
  labs(title = "Young in Norway",
       x = "",
       y = "") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(t = 20, r = 5, b = 5, l = 5),
        text = element_text(size = 14, family = "Times"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

# fitting simple, unadjusted survival models
nonadj_models_yin <- imp_family_form_dataset %>%
  group_by(.imp, event_type) %>% 
  nest() %>% 
  filter(.imp == 1) %>% 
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
# visualizing unadjusted survival curves
windowsFonts(Times = windowsFont("Times New Roman"))

cox_cohab_yin <- coxph(Surv(time, event) ~ loneliness_2, 
                   data = nonadj_models_yin[nonadj_models_yin$event_type == "cohab",]$data[[1]], x = TRUE)
cox_marriage_yin <- coxph(Surv(time, event) ~ loneliness_2, 
                      data = nonadj_models_yin[nonadj_models_yin$event_type == "marr",]$data[[1]], x = TRUE)
cox_child_yin <- coxph(Surv(time, event) ~ loneliness_2, 
                   data = nonadj_models_yin[nonadj_models_yin$event_type == "child",]$data[[1]], x = TRUE)

surv_curve_cohab_yin <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                    data = nonadj_models_yin[nonadj_models_yin$event_type == "cohab",]$data[[1]],
                                    model = cox_cohab_yin, 
                                    horizon=c(25, 75)) +
  scale_y_continuous(limits = c(0.18, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining non-cohabitating", 
       title = "Cohabitation") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        plot.margin = margin(r = 40, t = 30, b = 44),
        text = element_text(size = 14, family = "Times"),
        panel.grid = element_blank(),
        legend.position = "none")

surv_curve_marriage_yin <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                       data = nonadj_models_yin[nonadj_models_yin$event_type == "marr",]$data[[1]],
                                       model = cox_marriage_yin, 
                                       horizon=c(25, 75)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining unmarried",
       color = "Loneliness",
       title = "Marriage") +
  scale_x_continuous(limits = c(0, 25.9)) +
  scale_y_continuous(limits = c(0.37, 1.00), breaks = c(0.5,0.75,1.0)) +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        text = element_text(size = 14, family = "Times"),
        plot.margin = margin(r = 40, t = 30, b = 11),
        panel.grid = element_blank(),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15, margin = margin(r = 15)),
        legend.box.margin = margin(t = -10),
        legend.position = "bottom") +
  scale_color_discrete(labels = c("Low", "Elevated"))
#guides(color = guide_legend(title.position = "top"))


surv_curve_child_yin <- plot_surv_lines(time ="time", status = "event", variable = "loneliness_2", 
                                    data = nonadj_models_yin[nonadj_models_yin$event_type == "child",]$data[[1]],
                                    model = cox_child_yin, 
                                    horizon=c(25, 75)) +
  scale_y_continuous(limits = c(0.08, 1.00), breaks = c(0.25,0.5,0.75,1.0)) +
  scale_x_continuous(limits = c(0, 25.45)) +
  labs(x = "Time (in years)", 
       y = "Probability of remaining childless", 
       title = "Parenthood") +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        panel.grid = element_blank(),
        plot.margin = margin(r = 40, t = 30, b = 44),
        legend.position = "none",
        text = element_text(size = 14, family = "Times"))

combined_unadj_surv_curves_yin <- plot_grid(surv_curve_cohab_yin, surv_curve_marriage_yin, surv_curve_child_yin,
                                        ncol = 3) +
  draw_label("Young In Norway", 
             fontface = "bold",
             x = 0.5, hjust = 0.5,   
             y = 0.995, vjust = 0.995,
             size = 16, fontfamily = "Times") +
  theme(plot.margin = margin(t = 30))


####################
### ALL COMBINED ###
####################
combined_unadj_curves <- plot_grid(combined_unadj_surv_curves_soep,
                                   combined_unadj_surv_curves_pairfam,
                                   combined_unadj_surv_curves_ukhp,
                                   combined_unadj_surv_curves_yin,
                                   ncol = 1, nrow = 4) #+
  #draw_label("Crude Survival Curves of Family Transitions by Loneliness Levels", 
  #           fontface = "bold",
  #           x = 0.5, hjust = 0.5,   
  #           y = 0.995, vjust = 0.995,
  #           size = 18, fontfamily = "Times")

ggsave(filename = "combined_unadj_curves.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 10, 
       height = 18,  
       bg="white",
       dpi=700)

combined_histos <- plot_grid(loneliness_soep,
                             loneliness_pairfam,
                             loneliness_ukhp,
                             loneliness_yin,
                             ncol = 2, nrow = 2) #+
  #draw_label("Sample Distributions of Loneliness", 
   #          fontface = "bold",
    #         x = 0.5, hjust = 0.5,   
    #         y = 0.995, vjust = 0.995,
     #        size = 18, fontfamily = "Times")

ggsave(filename = "combined_histos.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 7, 
       height = 7,  
       bg="white",
       dpi=700)

