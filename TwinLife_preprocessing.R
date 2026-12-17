####################################################
### TwinLife: The German Twin Family Panel Study ###
####################################################
############### DATA PRE-PROCESSING ################
####################################################

library(data.table)
library(haven) 
library(tidyverse)
library(mice)

# data loading
master_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_master_v9-0-0.sav") 
w1_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid1_v9-0-0.sav") %>% mutate(sdate_1 = yea_pq + (mon_pq - 1) / 12)
w2_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid2_v9-0-0.sav") %>% mutate(lev1100_2 = lev1100, lev0500_2 = lev0500, sdate_2 = yea_pq + (mon_pq - 1) / 12)
w3_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid3_v9-0-0.sav") %>% mutate(lev1100_3 = lev1100, lev0500_3 = lev0500, tra0600_3 = tra0600, sdate_3 = yea_pq + (mon_pq - 1) / 12)
w4_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid4_v9-0-0.sav") %>% mutate(lev1100_4 = lev1100, lev0500_4 = lev0500, sdate_4 = yea_pq + (mon_pq - 1) / 12)
w5_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid5_v9-0-0.sav") %>% mutate(lev1100_5 = lev1100, lev0500_5 = lev0500, tra0600_5 = tra0600, sdate_5 = yea_pq + (mon_pq - 1) / 12)
w6_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid6_v9-0-0.sav") %>% mutate(tra0600_6 = tra0600, sdate_6 = yea_pq + (mon_pq - 1) / 12)
w7_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid7_v9-0-0.sav") %>% mutate(lev1100_7 = lev1100, lev0500_7 = lev0500, tra0600_7 = tra0600, sdate_7 = yea_pq + (mon_pq - 1) / 12)
w8_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid8_v9-0-0.sav") %>% mutate(tra0600_8 = tra0600, sdate_8 = yea_pq + (mon_pq - 1) / 12)
w9_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_person_wid9_v9-0-0.sav") %>% mutate(lev1100_9 = lev1100, lev0500_9 = lev0500, tra0600_9 = tra0600, sdate_9 = yea_pq + (mon_pq - 1) / 12)
cot_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/TwinLife/ZA6701_cot_v9-0-0.sav")

longi_partici <- master_raw %>% 
  filter(ptyp_1 %in% c(1,2),  # twins
         cgr %in% c(3,4)) %>%  # born 1997-1998 or 1990-1993
  select(pid, res0600_1:res0600_9) %>% 
  mutate(across(c(res0600_1:res0600_9), ~ case_when(.x == 10 ~ 1,
                                                    TRUE ~ 0))) %>% 
  pivot_longer(cols = res0600_1:res0600_9,
               names_to = "wave",
               values_to = "response") %>% 
  mutate(wave = str_extract(wave, ".$")) %>% 
  group_by(pid) %>% 
  summarise(last_wave = max(wave[response == 1]))
  

w1 <- w1_raw %>% 
  filter(ptyp %in% c(1,2),  # twins
         cgr %in% c(3,4), # born 1997-1998 or 1990-1993
         fam0100 == 5) %>%  # single/unmarried
  group_by(fid) %>%
  filter(n() == 2) %>% # only full twin pairs (both twins)
  ungroup() %>% 
  select(pid, fid,
         age0101, sex, fam0200,
         zyg0112, # zygosity
         net0600, # loneliness
         mon_pq, yea_pq, mon_fq, yea_fq, # survey date
         dia0200, dia0300, dia0400, dia0800, dia0700, dia1200, dia1400) %>%  # diabetes, asthma, heart disease, high blood pressure, migraine, joint disease, physical
  mutate(syear = ifelse(is.na(yea_pq), yea_fq, yea_pq),
         smon = ifelse(is.na(mon_pq), mon_fq, mon_pq),
         sdate_base = syear + (smon - 1) / 12,
         loneliness =  (net0600 - 1)/(4 - 1) * 100,
         age = age0101/12,
         relationship = case_when(fam0200 == 2 ~ 0, fam0200 == 1 ~ 1),
         zygosity = ifelse(zyg0112 == 1, "monozygotic", "dizygotic"),
         sex = case_when(sex == 2 ~ "female", sex == 1 ~ "male"),
         chronic_condition = case_when(rowSums(across(c(dia0200, dia0300, dia0400, dia0800, dia0700, dia1200, dia1400)) == 1, na.rm = TRUE) > 0 ~ 1,
                                       rowSums(across(c(dia0200, dia0300, dia0400, dia0800, dia0700, dia1200, dia1400)) == 0, na.rm = TRUE) == 7 ~ 0)) %>% 
  select(pid, fid, age, sex, relationship, zygosity, sdate_base, loneliness, chronic_condition)

w3 <- mutate(w3_raw, pid, sexual_orientation = case_when(seo0300 == 1 ~ "hetero",
                                                    seo0300 %in% c(2,3,4) ~ "diverse")) %>% 
  select(pid, sexual_orientation)

w1 <- left_join(w1, w3, by = "pid")

resp_date <- Reduce(function(x, y) merge(x, y, by = "pid", all = TRUE),
                        list(w1_raw[,c("pid", "sdate_1")], w2_raw[,c("pid", "sdate_2")], w3_raw[,c("pid", "sdate_3")], w4_raw[,c("pid", "sdate_4")], w5_raw[,c("pid", "sdate_5")], w6_raw[,c("pid", "sdate_6")], w7_raw[,c("pid", "sdate_7")], w8_raw[,c("pid", "sdate_8")], w9_raw[,c("pid", "sdate_9")])) %>%
  left_join(w1[,"pid"], ., by = "pid") %>% 
  pivot_longer(values_to = "sdate",
               names_to = "wave",
               cols = sdate_1:sdate_9) %>% 
  mutate(event_wave = str_extract(wave, ".$")) %>% 
  select(pid, event_wave, sdate)

# marriage
marriage_history <- Reduce(function(x, y) merge(x, y, by = "pid", all = TRUE),
                             list(w2_raw[,c("pid", "lev0500_2")], w3_raw[,c("pid", "lev0500_3")], w4_raw[,c("pid", "lev0500_4")], w5_raw[,c("pid", "lev0500_5")], w7_raw[,c("pid", "lev0500_7")], w9_raw[,c("pid", "lev0500_9")])) %>%
  left_join(w1[,"pid"], ., by = "pid") %>% 
  mutate(across(c(lev0500_2:lev0500_9), ~ case_when(.x %in% c(3,4) ~ 1,
                                                    .x %in% c(1,2,5) ~ 0))) %>% 
  pivot_longer(values_to = "report",
               names_to = "wave",
               cols = lev0500_2:lev0500_9) %>% 
  mutate(wave = str_extract(wave, ".$")) %>% 
  group_by(pid) %>% 
  summarise(event = as.numeric(mean(report, na.rm = T) > 0),
            time_family_event = min(wave[report == 1], na.rm = T),
            time_last = max(wave[!is.na(report)], na.rm = T),
            all_NA = all(is.na(report))) %>% 
  mutate(marr_event = ifelse(all_NA == TRUE, 0, event),
         event_wave = case_when(event == 1 ~ time_family_event,
                          all_NA == TRUE ~ "1",
                          event == 0 ~ time_last)) %>% 
  select(pid, marr_event, event_wave) %>% 
  left_join(., resp_date, by = c("pid", "event_wave")) %>% 
  left_join(w1[,c("pid", "sdate_base")], ., by = "pid") %>%  
  mutate(sdate = ifelse(is.na(sdate), sdate_base + (as.numeric(event_wave) - 1), sdate),
         marr_time = sdate - sdate_base) %>%
  select(pid, marr_event, marr_time)

# family formation (child/marriage)
family_form_history <- Reduce(function(x, y) merge(x, y, by = "pid", all = TRUE),
                              list(w3_raw[,c("pid", "tra0600_3")], w5_raw[,c("pid", "tra0600_5")], w6_raw[,c("pid", "tra0600_6")], w7_raw[,c("pid", "tra0600_7")], w8_raw[,c("pid", "tra0600_8")], w9_raw[,c("pid", "tra0600_9")])) %>%
  left_join(w1[,"pid"], ., by = "pid") %>% 
mutate(across(c(tra0600_3:tra0600_9), ~ case_when(.x == 2 ~ 0,
                                                      .x == 1  ~ 1))) %>% 
  pivot_longer(values_to = "report",
               names_to = "wave",
               cols = tra0600_3:tra0600_9) %>% 
  mutate(wave = str_extract(wave, ".$")) %>% 
  group_by(pid) %>% 
  summarise(event = as.numeric(mean(report, na.rm = T) > 0),
            time_family_event = min(wave[report == 1], na.rm = T),
            time_last = max(wave[!is.na(report)], na.rm = T),
            all_NA = all(is.na(report))) %>% 
  mutate(fam_event = ifelse(all_NA == TRUE, 0, event),
         event_wave = case_when(event == 1 ~ time_family_event,
                                all_NA == TRUE ~ "1",
                                event == 0 ~ time_last)) %>% 
  select(pid, fam_event, event_wave) %>% 
  left_join(., resp_date, by = c("pid", "event_wave")) %>% 
  left_join(w1[,c("pid", "sdate_base")], ., by = "pid") %>%  
  mutate(sdate = ifelse(is.na(sdate), sdate_base + (as.numeric(event_wave) - 1), sdate),
         fam_time = sdate - sdate_base) %>%
  select(pid, fam_event, fam_time)

# childbirth/pregnancy
child_history <- Reduce(function(x, y) merge(x, y, by = "pid", all = TRUE),
                              list(w2_raw[,c("pid", "lev1100_2")], w3_raw[,c("pid", "lev1100_3")], w4_raw[,c("pid", "lev1100_4")], w5_raw[,c("pid", "lev1100_5")], w7_raw[,c("pid", "lev1100_7")], w9_raw[,c("pid", "lev1100_9")])) %>%
  left_join(w1[,"pid"], ., by = "pid") %>% 
  mutate(across(c(lev1100_2:lev1100_9), ~ case_when(.x == 5 ~ 0,
                                                    .x %in% c(1,2,3,4) ~ 1))) %>% 
  pivot_longer(values_to = "report",
               names_to = "wave",
               cols = lev1100_2:lev1100_9) %>% 
  mutate(wave = str_extract(wave, ".$")) %>% 
  group_by(pid) %>% 
  summarise(event = as.numeric(mean(report, na.rm = T) > 0),
            time_family_event = min(wave[report == 1], na.rm = T),
            time_last = max(wave[!is.na(report)], na.rm = T),
            all_NA = all(is.na(report))) %>% 
  mutate(child_event = ifelse(all_NA == TRUE, 0, event),
         event_wave = case_when(event == 1 ~ time_family_event,
                                all_NA == TRUE ~ "1",
                                event == 0 ~ time_last)) %>% 
  select(pid, child_event, event_wave) %>% 
  left_join(., resp_date, by = c("pid", "event_wave")) %>% 
  left_join(w1[,c("pid", "sdate_base")], ., by = "pid") %>%  
  mutate(sdate = ifelse(is.na(sdate), sdate_base + (as.numeric(event_wave) - 1), sdate),
         child_time = sdate - sdate_base) %>%
  select(pid, child_event, child_time)

# merging the datasets
twindata <- Reduce(function(x, y) merge(x, y, by = "pid", all = TRUE),
                   list(marriage_history, family_form_history, child_history)) %>% 
  left_join(w1, ., by = "pid") 
write.csv(twindata, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/twindata")


# socio-demographics
mean_age <- twindata %>% 
  summarise(mean_age = paste0(formatC(round(mean(age, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                              formatC(round(sd(age, na.rm = TRUE), 2), format = "f", digits = 2), ")"))
gender_prop <- twindata %>% 
count(sex) %>% 
  mutate(stat = paste(n, paste0("(", formatC(round(n/sum(n)*100, 2), format = "f", digits = 2), ")")))

# family outcomes
family_event <- twindata %>% 
  select(marr_event, child_event, fam_event) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  filter(value != 0) %>% 
  select(name, stat)

family_time <- twindata %>% 
  select(marr_time, child_time, fam_time) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"))

family_outcome_stats <- rbind(family_event, family_time) 
write.csv(family_outcome_stats, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/TwinLife/twinlife_family_stats")


# missing data exploration
missing_props <- twindata %>% 
  select(-pid) %>% 
  summarise(across(everything(), ~ round(mean(is.na(.))*100))) %>% 
  pivot_longer(cols = everything(),
               names_to = "variable",
               values_to = "value") %>% 
  arrange(desc(value))
            
                                       
                                       


