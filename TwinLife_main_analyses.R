####################################################
### TwinLife: The German Twin Family Panel Study ###
###################################################
################ MAIN ANALYSES ####################
###################################################


library(tidyverse)
library(mice)
library(survival)
library(splines)
library(marginaleffects)
library(mice)


# data loading
twindata <- read.csv("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/twindata")

# data re-formatting 
twindata_long <- twindata %>% 
  pivot_longer(names_to = "event_type",
               values_to = "event",
               cols = c(marr_event, fam_event, child_event)) %>% 
  mutate(time = case_when(event_type == "marr_event" ~ marr_time,
                          event_type == "fam_event" ~ fam_time,
                          event_type == "child_event" ~ child_time)) %>% 
  select(-c(marr_time, fam_time, child_time))

# stratified cox models: estimating effects from within-twin pair differences
adj_models <- twindata_long  %>%
  group_by(event_type) %>%
  nest() %>% 
  mutate(unadj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ I(loneliness / 50) + 
                                   strata(fid) + cluster(fid), data = .x)),
         hazard_ratio_unadj = map(.x = unadj_model, 
                    ~ avg_comparisons(.x, type = "lp", # log-HR
                                      variables = list(loneliness = c(0,50)))), 
         adj_model = map(.x = data,
                           ~ coxph(Surv(time, event) ~ I(loneliness / 50) + chronic_condition +  
                                     strata(fid) + cluster(fid), data = .x)),
         hazard_ratio_adj = map(.x = adj_model, 
                        ~ avg_comparisons(.x, type = "lp", # log-HR
                                          variables = list(loneliness = c(0,50)))))

adj_results <- select(adj_models, hazard_ratio_unadj, hazard_ratio_adj) %>% 
  pivot_longer(cols = c(hazard_ratio_unadj, hazard_ratio_adj), names_to = "effect") %>% 
  unnest() %>% 
  mutate(across(c(estimate, conf.low, conf.high), ~ exp(.x))) %>% 
  select(event_type, effect, estimate, conf.low, conf.high)

table_adj_results <- adj_results %>% 
  mutate(est = paste0(formatC(round(estimate, 2), format = "f", digits = 2), " (", 
                      formatC(round(conf.low, 2), format = "f", digits = 2), ", ", 
                      formatC(round(conf.high, 2), format = "f", digits = 2), ")")) %>% 
  select(event_type, effect, est) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "est") 

spec_colors <- palette.colors(palette = "Okabe-Ito")[c(1,7)]

plot_twin_results <- adj_results %>% 
  mutate(event_type = factor(event_type,
                             levels = c("marr_event", "child_event", "fam_event"),
                             labels = c("Marriage", "Parenthood", "Family Formation \n(Marriage/Parenthood)"),
                             ordered = TRUE),
         effect = factor(effect,
                         levels = c("hazard_ratio_adj", "hazard_ratio_unadj"),
                         labels = c("Co-twin control, adjusted", "Co-twin control"),
                         ordered = TRUE)) %>% 
  ggplot(aes(x = estimate, y = effect, color = effect)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  facet_wrap(~ event_type, ncol = 3) +
  scale_color_manual(values = c("Co-twin control" = spec_colors[[1]], 
                                "Co-twin control, adjusted" = spec_colors[[2]])) +
  scale_x_continuous(trans = "log", breaks = c(0.4, 0.7, 1.0)) +
  theme_classic() +
  labs(x = "Hazard ratio (95% CI)", y = "", color = "Estimation") +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        legend.position = "right") +
  guides(color = guide_legend(reverse = TRUE))

ggsave(filename = "plot_twin_results.jpeg",
       path = "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/TwinLife", 
       width = 8, 
       height = 3,  
       bg="white",
       dpi=300)
  
