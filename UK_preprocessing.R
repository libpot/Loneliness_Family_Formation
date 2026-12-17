##################################################
### UNDERSTANDING SOCIETY (UK HOUSEHOLD PANEL) ###
##################################################
############# DATA PRE-PROCESSING ################
##################################################

library(data.table)
library(haven) 
library(tidyverse)
library(mice)


# data loading
ukhp_3_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/c_indresp.sav") 
ukhp_5_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/e_indresp.sav") 
ukhp_6_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/f_indresp.sav") 
ukhp_7_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/g_indresp.sav") 
ukhp_8_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/h_indresp.sav") 
ukhp_9_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/i_indresp.sav") # col_select = c("pidp", "i_dvage", "i_intdaty_dv", "i_scisolate", "i_sclackcom", "i_scleftout", "i_sclonely")) #%>% mutate(wave = 9) %>% rename_with(~ str_remove(.x, "^i_|^j_|^k_|^l_|^m_|^n_|^o_")) 
ukhp_10_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/j_indresp.sav")
ukhp_11_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/k_indresp.sav")
ukhp_12_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/l_indresp.sav")
ukhp_13_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/m_indresp.sav")
ukhp_14_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/n_indresp.sav")
ukhp_15_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/o_indresp.sav") 
xwavedat_raw <- read_sav("C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/UKHP/xwavedat.sav")
ukhp_longi_partici <- Reduce(function(x, y) merge(x, y, by = "pidp", all = TRUE),
                             list(ukhp_9_raw[,c("pidp", "i_intdaty_dv")], ukhp_10_raw[,c("pidp", "j_intdaty_dv")], ukhp_11_raw[,c("pidp", "k_intdaty_dv")], ukhp_12_raw[,c("pidp", "l_intdaty_dv")], ukhp_13_raw[,c("pidp", "m_intdaty_dv")], ukhp_14_raw[,c("pidp", "n_intdaty_dv")], ukhp_15_raw[,c("pidp", "o_intdaty_dv")])) %>% 
  pivot_longer(values_to = "year",
               names_to = "wave",
               cols = i_intdaty_dv:o_intdaty_dv) %>% 
  mutate(year = as.numeric(year)) 

xwavedat <- xwavedat_raw %>% 
 # CONFOUNDERS
  select(pidp,
         lwintvd_dv, lwenum_dv,
         sex,
         birthy, 
         dcsedfl_dv, dcsedw_dv, # death
         lvag16, # living situation
         macob, pacob, # migration background
         maju, paju,  # parents' activity status
         masoc10_cc, pasoc10_cc, # parents' occupation
         maedqf, paedqf,  # parents' education
  # FAMILY FORMATION
         coh1y_dv, coh1m_dv, evercoh_dv, # cohabitation
         lmar1y_dv, lmar1m_dv, evermar_dv, # marriage
         ch1by_dv, anychild_dv) %>% # childbirth
  mutate(xgender = case_when(sex == 1 ~ "male",
                            sex == 2 ~ "female"),
         across(c(ch1by_dv, coh1y_dv, lmar1y_dv), ~ ifelse(.x %in% c(-9,0), NA, .x)),
         xbirth_year = ifelse(birthy %in% c(-9,-8,-2,-1), NA, birthy),
         xdied = case_when(dcsedfl_dv %in% c(-9,-8,-2,-1) ~ NA,
                          dcsedfl_dv %in% c(1,2) ~ 1,
                          dcsedfl_dv == 3 ~ 0),
         xdied_year = dcsedw_dv,
         coh1y_dv = ifelse(coh1y_dv > 1900, coh1y_dv + (coh1m_dv-0.5)/12, coh1y_dv),
         lmar1y_dv = ifelse(lmar1y_dv > 1900, lmar1y_dv + (lmar1m_dv-0.5)/12, lmar1y_dv),
         xparent_education = case_when(maedqf == 5 | paedqf == 5 ~ "high education",
                                       maedqf %in% c(1,2,3,4,97) & paedqf %in% c(1,2,3,4,97) ~ "lower"),
         xliving_situation = case_when(lvag16 == 1 ~ "both biological parents",
                                      lvag16 == 2 ~ "diverse"),
         xmigrant_background = case_when(macob %in% c(1,2,3,4,5) | pacob %in% c(1,2,3,4,5) ~ "native-born",
                                        macob %in% c(6:97) & pacob %in% c(6:97) ~ "both foreign-born"),
         xparent_employment = case_when(maju == 1 | paju == 1 ~ "employed",
                                       maju == 2 & paju == 2 ~ "both unemployed"),
         across(c(pasoc10_cc, masoc10_cc), ~ ifelse(.x %in% c(-21,-20,-9,-8,-7,-2,-1), NA, (1038 - .x)/100)),
         xparent_occupation = case_when(pasoc10_cc >= masoc10_cc ~ pasoc10_cc,
                                      masoc10_cc >= pasoc10_cc ~ masoc10_cc,
                                      is.na(masoc10_cc) ~ pasoc10_cc,
                                      is.na(pasoc10_cc) ~ masoc10_cc),
         across(c(anychild_dv, evercoh_dv, evermar_dv), ~ case_when(.x == 1 ~ 1,
                                                                    .x == 2 ~ 0,
                                                                    .x %in% c(-9,-8,-2,-1) ~ NA))) %>% 
  select(pidp, lwintvd_dv, lwenum_dv,
         ch1by_dv, anychild_dv, lmar1y_dv, evermar_dv, coh1y_dv, evercoh_dv, 
         xgender, xparent_education, xmigrant_background, xparent_employment, xparent_occupation, xliving_situation)
         
ukhp_3 <- ukhp_3_raw %>% 
  select(pidp, c_big5a_dv, c_big5n_dv, c_big5e_dv) %>% 
  mutate(across(c(c_big5a_dv, c_big5n_dv, c_big5e_dv), ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x))) 

ukhp_5 <- ukhp_5_raw %>% 
  select(pidp, 
         e_scfrendany, e_scfcritic, e_scfletdwn, e_scfrely, e_scfundstnd, e_scfopenup) %>%  # friend support  
  mutate(across(starts_with("e_scf"), ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x)),
         across(c(e_scfrely, e_scfundstnd, e_scfopenup), ~ 5 - .x)) %>% 
  mutate(e_scf = rowMeans(select(., c(e_scfcritic, e_scfletdwn, e_scfrely, e_scfundstnd, e_scfopenup)), na.rm = T),
         e_friend_support = ifelse(e_scfrendany == 2|e_scf < 2, 2, e_scf)) %>% 
  select(pidp, e_friend_support)

ukhp_6 <- ukhp_6_raw %>% 
  select(pidp, starts_with("f_ypest")) %>% # mental health & wellbeing
  mutate(across(c(starts_with("f_ypest")), ~ ifelse(.x %in% c(-11,-10,-9,-8,-7,-2,-1), NA, .x)),
         across(c(f_ypesta, f_ypestc, f_ypestj, f_ypestk), ~ 5 - .x)) %>% 
  mutate(f_selfesteem = rowMeans(select(., starts_with("f_ypest")), na.rm = T)) %>% 
  select(pidp, f_selfesteem)


ukhp_7 <- ukhp_7_raw %>% 
  select(pidp, g_dvage,
         g_paju, g_pacob, g_parmar, g_panssec8_dv,
         g_urban_dv,
         g_argm, g_argf, g_tlkm, g_tlkf, g_eatlivu, g_famsup, # parent-child relationship
         g_ypnpal,  # friendships 
         g_ncrr1, # current non co-resident relationship
         g_scghq1_dv, g_sf12mcs_dv, g_swemwbs_dv, g_sclfsato, # mental health and well-being,
         g_health, g_hcondn17, g_hcond1, g_hcond14, g_hcond15, g_hcond19, g_hcond16, g_hcond9, g_hcond10, g_hcond18,  # chronic health conditions: asthma, diabetes, epilepsy, multiple sclerosis, high blood pressure, hyper-/hypo-hypothyroidism, other
         g_disdif1, g_disdif5, g_disdif6) %>%  # disability: mobility, hearing, sight
  mutate(urbanity = case_when(g_urban_dv == 1 ~ "urban", g_urban_dv == 2 ~ "rural"),
         g_ncrr1 = case_when(g_ncrr1 == 1 ~ "in a relationship", g_ncrr1 == 2 ~ "single"),
         across(c(g_scghq1_dv, g_sf12mcs_dv, g_swemwbs_dv, g_sclfsato, g_argm, g_argf, g_tlkm, g_tlkf, g_eatlivu, g_ypnpal), ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x)),
         across(c(g_argm, g_argf), ~ ifelse(.x == 5, NA, .x)),
         across(c(g_tlkm, g_tlkf), ~ 5 - .x),
         g_ypnpal = ifelse(g_ypnpal > 10, 11, g_ypnpal),
         g_famsup = case_when(g_famsup == 3 ~ 1, g_famsup == 2 ~ 2.5, g_famsup == 1 ~ 4),
         disability = case_when((g_disdif1 == 1 | g_disdif5 == 1 | g_disdif6 == 1) ~ 1,
                                g_disdif1 %in% c(-8,0) & g_disdif5 %in% c(-8,0) & g_disdif6 %in% c(-8,0) ~ 0),
         health_diag = as.numeric(if_any(all_of(c("g_hcond1", "g_hcond14", "g_hcond15", "g_hcond19", "g_hcond16", "g_hcond9", "g_hcond10", "g_hcond18")), ~ . == 1)),
         chronic_cond = case_when(g_health == 1 & g_hcondn17 != 1 ~ 1,
                                  g_health %in% c(-9, -8, -2, -1) ~ NA,
                                  TRUE ~ 0)) %>% 
  mutate(g_parent_relat = rowMeans(select(., g_tlkm, g_tlkf, g_eatlivu, g_famsup), na.rm = T), 
         g_parent_confl = 5 - rowMeans(select(., g_argm, g_argf), na.rm = T)) %>% 
  select(pidp, urbanity, g_ncrr1, disability, chronic_cond, g_scghq1_dv, g_sf12mcs_dv, g_swemwbs_dv, g_sclfsato, g_parent_relat, g_parent_confl, g_ypnpal)

ukhp_10 <- ukhp_10_raw %>% 
  select(pidp, 
         j_ypnpal, # friendships
         j_ncrr1, j_mastat_dv, # relationship
         j_fimnlabgrs_dv,  # income/earnings
         j_scghq1_dv, j_sf12mcs_dv, j_swemwbs_dv, j_sclfsato, starts_with("j_ypest")) %>%  # mental health & wellbeing
  mutate(across(c(j_scghq1_dv, j_sf12mcs_dv, j_swemwbs_dv, j_sclfsato, starts_with("j_ypest"), j_ypnpal, j_ncrr1, j_fimnlabgrs_dv),
                ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x)),
         across(c(j_ypesta, j_ypestc, j_ypestj, j_ypestk), ~ 5 - .x),
         j_ypnpal = ifelse(j_ypnpal > 6, 7, j_ypnpal),
         j_fimnlabgrs_dv = ifelse(j_fimnlabgrs_dv < 0, 0, j_fimnlabgrs_dv),
         j_ncrr1 = case_when(j_ncrr1 == 1|j_mastat_dv %in% c(2,3,10) ~ 1, j_ncrr1|j_mastat_dv %in% c(1,4:9) == 2 ~ 0)) %>% 
  mutate(j_selfesteem = rowMeans(select(., starts_with("j_ypest")), na.rm = T)) %>% 
  select(pidp, j_selfesteem, j_ypnpal, j_ncrr1, j_fimnlabgrs_dv, j_scghq1_dv, j_sf12mcs_dv, j_swemwbs_dv, j_sclfsato)

ukhp_11 <- ukhp_11_raw %>% 
  select(pidp, 
         k_ncrr1, k_mastat_dv, # relationship
         k_ypnpal, # close friendships
         k_fimnlabgrs_dv,  # earnings
         k_jbstat, k_bendis1, k_bendis2, k_bendis3, k_bendis4, # disability pension, unemployment benefits, social assistance
         k_scfrendany, k_scfcritic, k_scfletdwn, k_scfrely, k_scfundstnd, k_scfopenup, # friend support  
         k_scghq1_dv, k_sf12mcs_dv, k_sclfsato) %>%  # mental health & wellbeing
  mutate(across(c(k_scghq1_dv, k_sf12mcs_dv, k_sclfsato, k_ypnpal, k_ncrr1, k_fimnlabgrs_dv, k_jbstat, k_bendis1:k_bendis4), ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x)),
         k_ypnpal = ifelse(k_ypnpal > 10, 11, k_ypnpal),
         k_labor_market_excl = case_when(k_jbstat %in% c(3,8) | k_bendis1 == 1 | k_bendis2 == 1 | k_bendis3 == 1 | k_bendis4 == 1 ~ 1,
                                       k_jbstat %in% c(1,2,4,5,6,7,9:97) & (k_bendis1 == 0 & k_bendis2 == 0 & k_bendis3 == 0 & k_bendis4 == 0) ~ 0),
         k_fimnlabgrs_dv = log(ifelse(k_fimnlabgrs_dv < 0, 0, k_fimnlabgrs_dv)),
         k_ncrr1 = case_when(k_ncrr1 == 1|k_mastat_dv %in% c(2,3,10) ~ 1, k_ncrr1 == 2|k_mastat_dv %in% c(1,4:9) ~ 0),
         across(starts_with("k_scf"), ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x)),
         across(c(k_scfrely, k_scfundstnd, k_scfopenup), ~ 5 - .x)) %>% 
  mutate(k_scf = rowMeans(select(., c(k_scfcritic, k_scfletdwn, k_scfrely, k_scfundstnd, k_scfopenup)), na.rm = T),
         k_friend_support = ifelse(k_scfrendany == 2|k_scf < 2, 1.8, k_scf)) %>% 
  select(pidp, k_friend_support, k_labor_market_excl)

ukhp_14 <- ukhp_14_raw %>% 
  select(pidp, 
         n_mastat_dv, starts_with("n_scp")) %>% # relationship support
  mutate(across(c(n_mastat_dv, starts_with("n_scp")), ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x)),
         across(c(n_scprely, n_scpundstnd, n_scpopenup), ~ 5 - .x)) %>% 
  mutate(n_scp = rowMeans(select(., c(n_scpcritic, n_scpletdwn, n_scprely, n_scpundstnd, n_scpopenup)), na.rm = T),
         n_scp = ifelse(n_mastat_dv %in% c(1,4:9)|n_scp < 2, 1.8, n_scp))

ukhp_15 <- ukhp_15_raw %>% 
  select(pidp, 
         o_mastat_dv, o_scdascoh_dv, o_scdassat_dv) %>% # relationship functioning and satisfaction
  mutate(across(c(o_mastat_dv, starts_with("o_scdas")), ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x))) %>% 
  mutate(o_scdassat_dv = ifelse(o_mastat_dv %in% c(1,4:9)|o_scdassat_dv < 12, 11, o_scdassat_dv),
         o_scdascoh_dv = ifelse(o_mastat_dv %in% c(1,4:9), 0, o_scdascoh_dv))

# WAVE when LONELINESS measured
ukhp_9_mezzo <- ukhp_9_raw %>% 
  filter(i_dvage >= 18 & i_dvage <= 39, i_mastat_dv == 1, i_nchild_dv == 0) %>%  # young adults (18-39y), who were never married/in civil partnership and have no own children
  select(pidp, i_dvage, i_intdaty_dv, i_intdatm_dv, i_mastat_dv, i_nchild_dv,
         i_scisolate, i_sclackcom, i_scleftout, i_sclonely) %>%   # UCLA Loneliness Scale
  mutate(across(c("i_scisolate", "i_sclackcom", "i_scleftout", "i_sclonely"), 
                ~ ifelse(.x %in% c(-9,-8,-7,-2,-1), NA, .x))) %>% 
  mutate(loneliness = rowMeans(select(., i_scisolate, i_sclackcom, i_scleftout), na.rm = T), # a 3-point response scale
         dir_lonely = factor(i_sclonely, ordered = T),
         i_intdaty_dv = i_intdaty_dv + (i_intdatm_dv-0.5)/12) %>% 
  mutate(loneliness = (loneliness - 1)/(3 - 1) * 100) %>% # POMP-standardization (0-100 scale)
  select(pidp, i_dvage, i_mastat_dv, i_nchild_dv, i_intdaty_dv, loneliness, dir_lonely) %>% 
  left_join(., xwavedat, by = "pidp")

# coding right-censoring
right_censy <- left_join(ukhp_9_mezzo[,c("pidp", "lwintvd_dv")], ukhp_longi_partici, by = "pidp") %>% 
  group_by(pidp) %>%
  mutate(lasty = max(year, na.rm = TRUE)) %>%
  slice(1) %>% 
  ungroup() %>% 
  select(pidp, lwintvd_dv, lasty)

ukhp_9 <- left_join(ukhp_9_mezzo, right_censy, by = "pidp")  %>% 
  mutate(ch1by_dv = case_when(anychild_dv == 0 ~ lasty,
                              TRUE ~ ch1by_dv),
         coh1y_dv = case_when(evercoh_dv == 0 ~ lasty,
                              TRUE ~ coh1y_dv),
         lmar1y_dv = case_when(evermar_dv == 0 ~ lasty,
                              TRUE ~ lmar1y_dv),
         across(c(ch1by_dv, coh1y_dv, lmar1y_dv), ~ .x - i_intdaty_dv)) %>% 
  filter(!if_any(c(ch1by_dv, coh1y_dv, lmar1y_dv), ~ !is.na(.) & . < 0)) # only observations who experience family event after baseline (incident cases)




# CREATING ANALYTICAL DATASET

ukhp_dataset <- Reduce(function(x, y) merge(x, y, by = "pidp", all = TRUE),
                       list(ukhp_3, ukhp_5, ukhp_6, ukhp_7, ukhp_10, ukhp_11)) %>% 
  right_join(., ukhp_9, by = "pidp") %>%  
  mutate(across(c(xparent_occupation, 
                  g_parent_relat, g_parent_confl, 
                  e_friend_support, k_friend_support, j_ypnpal,
                  c_big5a_dv, c_big5n_dv, c_big5e_dv, 
                  f_selfesteem, g_scghq1_dv, g_sf12mcs_dv, g_sclfsato, 
                  j_selfesteem, j_scghq1_dv, j_sf12mcs_dv, j_sclfsato), 
                ~ (.x - min(.x, na.rm = T))/(max(.x, na.rm = T) - min(.x, na.rm = T)) * 100),
         across(c(anychild_dv, evermar_dv, evercoh_dv,
                  xgender, xmigrant_background, urbanity,
                  xparent_education, xparent_employment, xliving_situation,
                  disability, chronic_cond,
                  g_ncrr1, j_ncrr1, k_labor_market_excl),
                ~ as.factor(.x)),
         across(c(loneliness, dir_lonely,
                  ch1by_dv, lmar1y_dv, coh1y_dv,
                  xparent_occupation, g_parent_relat, g_parent_confl,
                  e_friend_support, g_ypnpal, k_friend_support, j_ypnpal,
                  c_big5a_dv, c_big5n_dv, c_big5e_dv, 
                  f_selfesteem, g_scghq1_dv, g_sf12mcs_dv, g_sclfsato, j_selfesteem, j_scghq1_dv, j_sf12mcs_dv, j_sclfsato,
                  j_fimnlabgrs_dv),
                ~ as.numeric(.x))) %>% 
  select(pidp, 
         loneliness, dir_lonely,
         ch1by_dv, anychild_dv, lmar1y_dv, evermar_dv, coh1y_dv, evercoh_dv,
         # CONFOUNDERS:
         xgender, i_dvage, xmigrant_background, urbanity, #sexual_min,
         xparent_education, xparent_employment, xparent_occupation, xliving_situation,
         disability, chronic_cond,
         g_parent_relat, g_parent_confl,
         g_ncrr1, e_friend_support, g_ypnpal,
         c_big5a_dv, c_big5n_dv, c_big5e_dv,
         f_selfesteem, g_scghq1_dv, g_sf12mcs_dv, g_sclfsato,
         # MEDIATORS:
         j_ncrr1, k_friend_support, j_ypnpal,
         j_selfesteem, j_scghq1_dv, j_sf12mcs_dv, j_sclfsato, 
         j_fimnlabgrs_dv, k_labor_market_excl)
write.csv(ukhp_dataset, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/ukhp_dataset")




### SAMPLE CHARACTERISTICS ###

sample_charact_cat <- ukhp_dataset %>% 
  select(xgender, xmigrant_background, urbanity,
         xparent_education, xparent_employment, xliving_situation,
         disability, chronic_cond,
         g_ncrr1) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  select(name, value, stat) %>% 
  filter(value != 0)

sample_charact_conti <- ukhp_dataset %>% 
  select(loneliness,
         i_dvage, xparent_occupation,
         g_parent_relat, g_parent_confl, 
         e_friend_support, g_ypnpal,
         c_big5a_dv, c_big5n_dv, c_big5e_dv,
         f_selfesteem, g_scghq1_dv, g_sf12mcs_dv, g_sclfsato) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"),
            min_max = paste0(formatC(round(min(value, na.rm = TRUE), 0), format = "f", digits = 0), " to ", 
                             formatC(round(max(value, na.rm = TRUE), 0), format = "f", digits = 0)))

sample_charact <- rbind(sample_charact_cat, sample_charact_conti) %>% 
  mutate(name = factor(name, levels = c("loneliness", 
                                        "i_dvage", "xgender", "xmigrant_background", "urbanity",
                                        "xparent_education", "xparent_employment", "xparent_occupation", "xliving_situation",
                                        "disability", "chronic_cond",
                                        "g_parent_relat", "g_parent_confl",
                                        "g_ncrr1", "e_friend_support", "g_ypnpal",
                                        "c_big5a_dv", "c_big5n_dv", "c_big5e_dv",
                                        "f_selfesteem", "g_scghq1_dv", "g_sf12mcs_dv", "g_sclfsato"), 
                       ordered = TRUE)) %>% 
  arrange(name)
write.csv(sample_charact, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/ukhp_sample_charact")

# FAMILY OUTCOMES
family_event <- ukhp_dataset %>% 
  select(anychild_dv, evermar_dv, evercoh_dv) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  filter(value != 0) %>% 
  select(name, stat)

family_time <- ukhp_dataset %>% 
  select(ch1by_dv, lmar1y_dv, coh1y_dv) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"))

family_outcome_stats <- rbind(family_event, family_time) 
write.csv(family_outcome_stats, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/ukhp_family_outcome_stats")






### MULTIPLE IMPUTATION ###

# missing data exploration
missing_props <- ukhp_dataset %>% 
  select(-pidp) %>% 
  summarise(across(everything(), ~ round(mean(is.na(.))*100))) %>% 
  pivot_longer(cols = everything(),
               names_to = "variable",
               values_to = "value") %>% 
  arrange(desc(value))
write.csv(missing_props, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Results/UKHP/missing_props")


# dry run for specifying predictors and imputation methods
init_imp <- mice(ukhp_dataset, maxit = 0)

# predictor matrix
predictor_matrix <- init_imp$predictorMatrix
predictor_matrix[,"pidp"] <- 0
predictor_matrix["pidp",] <- 0
# we are including all variables in imputation models

# imputation methods
imp_method <- init_imp$method
# predictive mean matching (pmm) for continuous data,
# logistic regression (logreg) for binary, and
# polytomous regression (polyreg) for un-ordered categorical, 

# MULTIPLE IMPUTATION
set.seed(12345)
Imp1 <- mice(ukhp_dataset, 
             m = 20, # number of imputed datasets
             maxit = 5, # number of iterations
             method = imp_method, 
             predictorMatrix = predictor_matrix)

plot(Imp1) 

imp_ukhp_dataset <-  complete(Imp1, "long") 
write.csv(imp_ukhp_dataset, "C:/Users/hp/Desktop/PhD_Oslo/Research/Loneliness_Social_Transitions/Data/imp_ukhp_dataset")

          
         
# LONELINESS SCORES & HISTOGRAMS
lonely_stats <- ukhp_dataset %>% 
  summarise(mean = mean(loneliness, na.rm = TRUE), 
            sd   = sd(loneliness, na.rm = TRUE))

ggplot(ukhp_dataset) +
  geom_histogram(aes(x = loneliness)) +
  geom_vline(xintercept = lonely_stats$mean, linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = lonely_stats$mean + lonely_stats$sd, linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = lonely_stats$mean - lonely_stats$sd, linetype = "dashed", linewidth = 0.5) +
  theme_classic()
table(ukhp_dataset$loneliness)

