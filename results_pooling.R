################################
####### RESULTS POOLING ########
################################

library(patchwork)
library(cowplot) 
library(ggpubr)
library(tidyverse)
library(meta)
library(ggtext)
library(readxl)

# main results
results_yin <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/combined_results_raw_yin") %>% mutate(dataset = "Young in Norway")
results_soep <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/combined_results_raw_soep") %>% mutate(dataset = "SOEP  (GER)")
results_freda <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/combined_results_raw_freda") %>% mutate(dataset = "Pairfam  (GER)")
results_ukhp <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/combined_results_raw_ukhp") %>% mutate(dataset = "Understanding<br>Society (UK)")

# mediation results
yin_med_data <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/mediate_yin_est")
soep_med_data <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/mediate_soep_est")
freda_med_data <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/mediate_freda_est")
ukhp_med_data <- read.csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/mediate_ukhp_est")



### META-ANALYSIS ###
# pooling effect estimates across datasets/countries into one overall estimate

effect_estimates <- rbind(results_yin, results_soep, results_freda, results_ukhp) %>% 
  mutate(event_type = case_when(event_type %in% c("marr", "marriage", "mar", "evermar_dv") ~ "Marriage",
                                event_type %in% c("cohab", "coh", "evercoh_dv", "cohabitation") ~ "Cohabitation",
                                event_type %in% c("childbirth", "child", "anychild_dv") ~ "Parenthood"),
         adjustment = factor(adjustment, levels = c("none", "basic", "full"), ordered = T))
effect_estimates_HR <- filter(effect_estimates, effect == "hazard_ratio")
effect_estimates_surv_prob <- filter(effect_estimates, effect == "surv_prob_diff")


meta_HR <- effect_estimates_HR %>% 
  group_by(effect, event_type, adjustment) %>% 
  nest() %>% 
  mutate(meta = map(.x = data,
                    ~ metagen(TE = log(estimate), 
                              lower = log(`X2.5..`), 
                              upper = log(`X97.5..`),
                              studlab = dataset, data = .x,
                              sm = "HR")),
         meta_results = map(.x = meta,
                            ~ tibble(estimate = exp(.x$TE.random), 
                                     `2.5 %` = exp(.x$lower.random), 
                                     `97.5 %` = exp(.x$upper.random)))) %>% 
  select(meta_results) %>% 
  unnest() 

meta_surv_prob <- effect_estimates_surv_prob %>%  
  group_by(effect, event_type, adjustment) %>% 
  nest() %>% 
  mutate(meta = map(.x = data,
                    ~ metagen(TE = estimate, 
                              lower = `X2.5..`, 
                              upper = `X97.5..`,
                              studlab = dataset, data = .x,
                              sm = "MD")),
         meta_results = map(.x = meta,
                            ~ tibble(estimate = .x$TE.random, 
                                     `2.5 %` = .x$lower.random, 
                                     `97.5 %` = .x$upper.random))) %>%  
  select(meta_results) %>% 
  unnest()

meta_effect_estimates <- rbind(meta_HR, meta_surv_prob) %>% 
  arrange(effect, event_type, adjustment)
write.csv(meta_effect_estimates, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/meta_effect_estimates_raw.csv")

meta_effect_estimates_table <- meta_effect_estimates %>% 
  mutate(across(c(estimate, `2.5 %`, `97.5 %`),
                ~ formatC(round(.x, 2), format = "f", digits = 2)),
         estimate = paste0(estimate, " (", `2.5 %`, ", ", `97.5 %`, ")")) %>% 
  select(effect, event_type, adjustment, estimate) %>% 
  pivot_wider(names_from = event_type,
              values_from = estimate) 
write.csv(meta_effect_estimates_table, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/meta_effect_estimates_table.csv")

windowsFonts(Times = windowsFont("Times New Roman"))
grey_country <- c("Pairfam  (GER)", "Young in Norway")
spec_colors <- palette.colors(palette = "Okabe-Ito")[c(1,6,7)]

meta_effect_estimates <- read_csv("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/meta_effect_estimates_raw.csv")[,-1]
plot_meta_HR <- filter(meta_effect_estimates, effect == "hazard_ratio") %>% 
  mutate(dataset = "**POOLED<br>ESTIMATE**", `X2.5..` = `2.5 %`, `X97.5..` = `97.5 %`) %>% 
  select(event_type, adjustment, estimate, `X2.5..`, `X97.5..`, dataset) %>% 
  rbind(., select(effect_estimates_HR, event_type, adjustment, estimate, `X2.5..`, `X97.5..`, dataset)) %>% 
  mutate(dataset = factor(dataset, levels = c("SOEP  (GER)", "Pairfam  (GER)", "Understanding<br>Society (UK)", "Young in Norway", "**POOLED<br>ESTIMATE**"),
                          ordered = TRUE),
         adjustment = factor(adjustment, 
                             levels = c("full", "basic", "none"),
                             labels = c("full-IPTW", "basic-IPTW", "none"), ordered = TRUE)) %>% 
  arrange(dataset) %>% 
  ggplot(aes(x = estimate, y = dataset, group = adjustment, color = adjustment)) +
  scale_y_discrete(limits=rev) +
  geom_hline(yintercept = grey_country, color = "lightgrey", size = 44, alpha = 0.4) +
  geom_hline(yintercept = "**POOLED<br>ESTIMATE**", color = "red", size = 44, alpha = 0.10) +
  geom_point(position = position_dodge(width = 0.55),
             size = 4) +
  geom_errorbar(aes(xmin = `X2.5..`,
                    xmax = `X97.5..`),
                position = position_dodge(width = 0.55),
                linewidth = 1,
                width = 0.4) +
  scale_color_manual(values = c("none" = spec_colors[[1]], 
                                "basic-IPTW" = spec_colors[[2]], 
                                "full-IPTW" = spec_colors[[3]])) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
  theme_classic() +
  facet_wrap(~ event_type, ncol = 3) + 
  scale_x_continuous(trans = "log", breaks = c(0.125, 0.25, 0.5, 1)) +
  theme(axis.text = element_text(size = 14, family = "Times"),
        plot.margin = margin(b = 30, t = 10),
        panel.spacing = unit(1, "cm"),
        axis.title.x = element_text(size = 14, family = "Times"),
        axis.text.y = element_markdown(size = 14, family = "Times", color = "black", lineheight = 1.2, margin = margin(r = 10)),
        axis.ticks.y = element_blank(),
        strip.text = element_text(family = "Times", face = "bold", size = 14),
        legend.text = element_text(size = 14, family = "Times"),
        legend.title = element_text(size = 14, family = "Times")) +
  guides(color = guide_legend(ncol = 1, reverse = TRUE)) +
  labs(x = "Hazard ratio (95% CI)",
       y = "",
       color = "Adjustment")

ggsave(filename = "plot_meta_HR.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)


plot_meta_MD <- filter(meta_effect_estimates, effect == "surv_prob_diff") %>% 
  mutate(dataset = "**POOLED<br>ESTIMATE**", `X2.5..` = `2.5 %`, `X97.5..` = `97.5 %`) %>% 
  select(event_type, adjustment, estimate, `X2.5..`, `X97.5..`, dataset) %>% 
  rbind(., select(effect_estimates_surv_prob, event_type, adjustment, estimate, `X2.5..`, `X97.5..`, dataset)) %>% 
  mutate(dataset = factor(dataset, levels = c("SOEP  (GER)", "Pairfam  (GER)", "Understanding<br>Society (UK)", "Young in Norway", "**POOLED<br>ESTIMATE**"),
                          ordered = TRUE),
         adjustment = factor(adjustment, 
                             levels = c("full", "basic", "none"),
                             labels = c("full-IPTW", "basic-IPTW", "none"), ordered = TRUE)) %>% 
  arrange(dataset) %>% 
  ggplot(aes(x = estimate, y = dataset, group = adjustment, color = adjustment)) +
  scale_y_discrete(limits=rev) +
  geom_hline(yintercept = grey_country, color = "lightgrey", size = 44, alpha = 0.4) +
  geom_hline(yintercept = "**POOLED<br>ESTIMATE**", color = "red", size = 44, alpha = 0.10) +
  geom_point(position = position_dodge(width = 0.55),
             size = 4) +
  geom_errorbar(aes(xmin = `X2.5..`,
                    xmax = `X97.5..`),
                position = position_dodge(width = 0.55),
                linewidth = 1,
                width = 0.4) +
  scale_color_manual(values = c("none" = spec_colors[[1]], 
                                "basic-IPTW" = spec_colors[[2]], 
                                "full-IPTW" = spec_colors[[3]])) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  theme_classic() +
  facet_wrap(~ event_type, ncol = 3) + 
  scale_x_continuous(breaks = c(0, 10, 20)) +
  theme(axis.text = element_text(size = 14, family = "Times"),
        plot.margin = margin(b = 30, t = 10),
        panel.spacing = unit(1, "cm"),
        axis.title.x = element_text(size = 14, family = "Times"),
        axis.text.y = element_markdown(size = 14, family = "Times", color = "black", lineheight = 1.2, margin = margin(r = 10)),
        axis.ticks.y = element_blank(),
        strip.text = element_text(family = "Times", face = "bold", size = 14),
        legend.text = element_text(size = 14, family = "Times"),
        legend.title = element_text(size = 14, family = "Times")) +
  guides(color = guide_legend(ncol = 1, reverse = TRUE)) +
  labs(x = "Mean difference, probability of non-event (95% CI)",
       y = "",
       color = "Adjustment")

ggsave(filename = "plot_meta_MD.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 14, 
       height = 8,  
       bg="white",
       dpi=700)

combined_plot_meta <- plot_grid(plot_meta_MD, plot_meta_HR, ncol = 1) 
ggsave(filename = "combined_plot_meta.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 14, 
       height = 16,  
       bg="white",
       dpi=500)



### MEDIATION ANALYSES ###

yin_med_data <- yin_med_data %>% 
  mutate(pm = as.numeric(formatC(round(pm, 1), format = "f", digits = 1)),
         event_type = factor(case_when(event_type == "child" ~ "Parenthood",
                                       event_type == "marr" ~ "Marriage")),
         mediator = factor(mediator, levels = rev(c("Romantic relationship","Support from friends","Close friendships",
                                          "Labor market exclusion","Earnings (income)",
                                          "Depressive symptoms","Anxiety symptoms","Self-esteem")),
                           ordered = TRUE)) %>% 
  extract(pm_full, into = c("ci_lower", "ci_upper"), regex = ".*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\).*", convert = TRUE, remove = FALSE)

soep_med_data <- soep_med_data %>% 
  mutate(pm = as.numeric(formatC(round(pm, 1), format = "f", digits = 1)),
         event_type = factor(case_when(event_type == "marriage" ~ "Marriage",
                                       event_type == "cohabitation" ~ "Cohabitation")),
         mediator = factor(mediator, levels = rev(c("Romantic relationship","Satisfaction with friendships","Number of close friendships",
                                          "Labor market exclusion","Earnings (income)",
                                          "Depressive symptoms","Anxiety symptoms","Self-esteem","Life satisfaction")),
                           ordered = TRUE)) %>% 
  extract(pm_full, into = c("ci_lower", "ci_upper"), regex = ".*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\).*", convert = TRUE, remove = FALSE)

freda_med_data <- freda_med_data %>% 
  mutate(pm = as.numeric(formatC(round(pm, 1), format = "f", digits = 1)),
         event_type = factor(case_when(event_type == "child" ~ "Parenthood",
                                       event_type == "coh" ~ "Cohabitation")),
         mediator = factor(mediator, levels = rev(c("Romantic relationship","Satisfaction with friendships","Number of close friendships",
                                                    "Labor market exclusion","Earnings (income)",
                                                    "Depressive symptoms","Psychological distress","Self-esteem","Life satisfaction")),
                           ordered = TRUE)) %>% 
  extract(pm_full, into = c("ci_lower", "ci_upper"), regex = ".*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\).*", convert = TRUE, remove = FALSE)

ukhp_med_data <- ukhp_med_data %>% 
  mutate(pm = as.numeric(formatC(round(pm, 1), format = "f", digits = 1)),
         event_type = factor(case_when(event_type == "evercoh_dv" ~ "Cohabitation",
                                       event_type == "evermar_dv" ~ "Marriage")),
         mediator = factor(mediator, levels = rev(c("Romantic relationship","Support from friends","Number of close friendships",
                                          "Labor market exclusion","Earnings (income)",
                                          "Mental functioning (SF-12)","Mental distress (GHQ-12)","Self-esteem","Life satisfaction")),
                           ordered = TRUE)) %>% 
  extract(pm_full, into = c("ci_lower", "ci_upper"), regex = ".*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\).*", convert = TRUE, remove = FALSE)

combined_mediation <- rbind(mutate(soep_med_data, dataset = "SOEP (Germany)"), 
                            mutate(freda_med_data, dataset = "Pairfam (Germany)"), 
                            mutate(ukhp_med_data, dataset = "Understanding Society (UK)"),
                            mutate(yin_med_data, dataset = "Young in Norway")) %>% 
  select(dataset, event_type, mediator, pm_full) %>% 
  pivot_wider(names_from = "event_type",
              values_from = "pm_full") %>% 
  select(dataset, mediator, Cohabitation, Marriage, Parenthood)
write.csv(combined_mediation, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/combined_mediation.csv")

windowsFonts(Times = windowsFont("TT Times New Roman"))
soep_plot_med <- ggplot(soep_med_data, 
                                  aes(x = event_type, 
                                      y = mediator,
                                      fill = pm)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_hline(yintercept = c(0.5, 4.5, 6.5, 9.5), colour = "black", linewidth = 1)+
  geom_text(aes(label = ifelse(ci_lower > 0 | ci_upper < 0, sprintf("%.1f*", pm), sprintf("%.1f", pm)), fontface = ifelse(ci_lower > 0 | ci_upper < 0, "bold", "plain")), size = 4) +
  scale_fill_gradient2(low = "#2166AC",
                       mid = "white",
                       high = "#B2182B",
                       midpoint = 1,
                       name = "Proportion mediated (%)") +
  theme_minimal(base_size = 14, base_family = "Times New Roman") +
  labs(title = "SOEP (Germany)") +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        plot.margin = margin(r = 15, t = 30),
        plot.title = element_text(hjust = 0.5, size = 15),
        axis.text = element_text(color = "black", size = 14),
        legend.text = element_text(size = 14), 
        legend.title =  element_text(size = 14),
        legend.position = "bottom")

freda_plot_med <- ggplot(freda_med_data, 
                        aes(x = event_type, 
                            y = mediator,
                            fill = pm)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_hline(yintercept = c(0.5, 4.5, 6.5, 9.5), colour = "black", linewidth = 1)+
  geom_text(aes(label = ifelse(ci_lower > 0 | ci_upper < 0, sprintf("%.1f*", pm), sprintf("%.1f", pm)), fontface = ifelse(ci_lower > 0 | ci_upper < 0, "bold", "plain")), size = 4) +
  scale_fill_gradient2(low = "#2166AC",
                       mid = "white",
                       high = "#B2182B",
                       midpoint = 1,
                       name = "Proportion mediated (%)") +
  theme_minimal(base_size = 14, base_family = "Times New Roman") +
  labs(title = "Pairfam (Germany)") +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        plot.margin = margin(r = 20, t = 30),
        plot.title = element_text(hjust = 0.5, size = 15),
        axis.text = element_text(color = "black", size = 14),
        legend.text = element_text(size = 14), 
        legend.title =  element_text(size = 14),
        legend.position = "bottom")

ukhp_plot_med <- ggplot(ukhp_med_data, 
                                  aes(x = event_type, 
                                      y = mediator,
                                      fill = pm)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_hline(yintercept = c(0.5, 4.5, 6.5, 9.5), colour = "black", linewidth = 1)+
  geom_text(aes(label = ifelse(ci_lower > 0 | ci_upper < 0, sprintf("%.1f*", pm), sprintf("%.1f", pm)), fontface = ifelse(ci_lower > 0 | ci_upper < 0, "bold", "plain")), size = 4) +
  scale_fill_gradient2(low = "#2166AC",
                       mid = "white",
                       high = "#B2182B",
                       midpoint = 1,
                       breaks = c(0, 15, 30, 45),
                       name = "Proportion mediated (%)") +
  theme_minimal(base_size = 14, base_family = "Times New Roman") +
  labs(title = "Understanding Society (UK)") +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        plot.margin = margin(r = 20, t = 30),
        plot.title = element_text(hjust = 0.5, size = 15),
        axis.text = element_text(color = "black", size = 14),
        legend.text = element_text(size = 14), 
        legend.title =  element_text(size = 14),
        legend.position = "bottom")

yin_plot_med <- ggplot(yin_med_data, 
                             aes(x = event_type, 
                                 y = mediator,
                                 fill = pm)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_hline(yintercept = c(0.5, 3.5, 5.5, 8.5), colour = "black", linewidth = 1)+
  geom_text(aes(label = ifelse(ci_lower > 0 | ci_upper < 0, sprintf("%.1f*", pm), sprintf("%.1f", pm)), fontface = ifelse(ci_lower > 0 | ci_upper < 0, "bold", "plain")), size = 4) +
  scale_fill_gradient2(low = "#2166AC",
                       mid = "white",
                       high = "#B2182B",
                       midpoint = 1,
                       name = "Proportion mediated (%)") +
  theme_minimal(base_size = 14, base_family = "Times New Roman") +
  labs(title = "Young In Norway") +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        plot.margin = margin(r = 30, t = 30),
        plot.title = element_text(hjust = 0.5, size = 15),
        axis.text = element_text(color = "black", size = 14),
        legend.text = element_text(size = 14), 
        legend.title =  element_text(size = 14),
        legend.position = "bottom")

plot_mediation <- plot_grid(soep_plot_med, freda_plot_med, ukhp_plot_med, yin_plot_med, 
                            ncol = 4, rel_widths = c(1,1,1,0.93), rel_heights = c(1.2,1.2,1))

plot_mediation <- ggdraw() +
  draw_plot(plot_mediation, x = 0, y = 0, width = 0.96, height = 1) +
  theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(filename = "plot_mediation.jpeg",
       path = "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Graphs", 
       width = 22, 
       height = 10,  
       bg="white",
       dpi=600)
