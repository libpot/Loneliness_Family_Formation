###################################################
###### YOUNG IN NORWAY (YOUTH COHORT STUDY) ######
##################################################
############## DATA PREPROCESSING ################
##################################################

library(haven)
library(tidyverse)
library(mice)

UiN_data_orig <- read_sav("N:/durable/Data_analyses/Libor/data/UiN_regfile_030124.sav") 
demo_siv_orig <- read_sas("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/w21_0246_f_demo_siv.sas7bdat") 
barnetr_mot <- read_sas("N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/w21_0246_f_barnetr_mot.sas7bdat") 


############################
### DATA PRE-PROCESSING ###
###########################

UiN_data_t345 <- filter(UiN_data_orig, partici3 == 1|partici4 == 1|partici5 == 1)
schools_followed <- unique(UiN_data_t345$School1)
classes_followed <- unique(UiN_data_t345$Class1)

UiN_data <- UiN_data_orig %>% 
  # selecting participants
  filter(!is.na(id), # 0 observations without ID
         (Type2_1 %in% c(1:8) & (School1 %in% schools_followed & Class1 %in% classes_followed)) | partici3 == 1 | partici4 == 1)  %>% 
  mutate(age_birth = 94 - birth3,
         age = case_when(!is.na(Age2_1) ~ Age2_1, 
                         is.na(Age2_1) ~ Age1_1 + 2, 
                         is.na(Age1_1) & is.na(Age2_1) ~ age_birth)) %>% 
  filter(age %in% c(14,15,16,17,18,19), # adolescents
         rela2 == -0.5) # hasn't cohabitated

demo_siv_orig <- select(demo_siv_orig, w21_0246_lopenr_person, kode, sivstand, regdato)  %>% 
  mutate(id = as.numeric(w21_0246_lopenr_person),
         regy = as.numeric(str_sub(regdato, 1, 4)),
         regm = (as.numeric(str_sub(regdato, 5, 6))-0.5)/12,
         regy = regy + regm,
         marriage = case_when(sivstand %in% c(2,6) ~ 1,
                              sivstand %in% c(1,3,4,5,7,8,9) ~ 0)) %>% 
  select(id, kode, regy, marriage)

censoring <- demo_siv_orig %>% 
  mutate(censor = case_when(kode == 0 ~ 1,
                            kode != 0 ~ 0)) %>% 
  group_by(id) %>% 
  summarise(year_censor = case_when(any(censor == 1) ~ max(regy[censor == 1], na.rm = T),
                                    TRUE ~ NA),
          year_censor = case_when(any(max(regy[kode == 1], na.rm = T) > year_censor) ~ 2020,
                                 TRUE ~ year_censor),
          censor = case_when(any(censor == 1) ~ 1,
                              any(censor != 1) ~ 0)) 
  
demo_siv <- demo_siv_orig %>% 
  group_by(id) %>% 
  summarise(marry_reg = case_when(any(marriage == 1) ~ min(regy[marriage == 1], na.rm = T),
                                  !any(marriage == 1) & any(kode) == 0 ~ min(regy[kode == 0], na.rm = T), # emigration/death
                                  all(marriage == 0) ~ 2020.5),
             marr_reg = case_when(any(marriage == 1) ~ 1,
                                  any(marriage != 1) ~ 0)) %>% 
  select(id, marr_reg, marry_reg)

cohab_history <- select(UiN_data, id, partici3, partici4, partici5, RelaS3y1:RelaS3y4, RelaS3m1:RelaS3m4, Rela3t1:Rela3t4, RelaS4y1:RelaS4y4, RelaS4m1:RelaS4m4, Rela4t1:Rela4t4, Rela5_2) %>% 
  mutate(RelaS3y1 = (RelaS3y1 + 1900) +  (RelaS3m1-0.5)/12,
         RelaS3y2 = (RelaS3y2 + 1900) +  (RelaS3m2-0.5)/12,
         RelaS3y3 = (RelaS3y3 + 1900) +  (RelaS3m3-0.5)/12,
         RelaS3y4 = (RelaS3y4 + 1900) +  (RelaS3m4-0.5)/12,
         RelaS4y1 = RelaS4y1 +  (RelaS4m1-0.5)/12,
         RelaS4y2 = RelaS4y2 +  (RelaS4m2-0.5)/12,
         RelaS4y3 = RelaS4y3 +  (RelaS4m3-0.5)/12,
         RelaS4y4 = RelaS4y4 +  (RelaS4m4-0.5)/12,
         cohab_rep_5 = case_when(Rela5_2 == -1 ~ 0,
                                 Rela5_2 %in% 0:15 ~ 1),
         cohaby_rep_5 = case_when(Rela5_2 == -1 ~ 2020,
                                  Rela5_2 %in% 0:15 ~ 2020 - Rela5_2),
         across(c(Rela3t1, Rela3t2, Rela3t3, Rela3t4, Rela4t1, Rela4t2, Rela4t3, Rela4t4), 
                ~ case_when(.x == 1 ~ 1, # cohabitation
                            .x == 2 ~ 0,
                            TRUE ~ NA)),
         cohab_rep_3 = case_when(rowSums(across(c(Rela3t1, Rela3t2, Rela3t3, Rela3t4)) == 1, na.rm = TRUE) > 0 ~ 1,
                                 partici3 == 0 ~ NA,
                                 TRUE ~ 0),
         cohaby_rep_3 = case_when(Rela3t1 == 1 ~ RelaS3y1,
                                  Rela3t1 == 0| (is.na(Rela3t1) & Rela3t2 == 1) ~ RelaS3y2,
                                  TRUE ~ NA),
         cohab_rep_4 = case_when(rowSums(across(c(Rela4t1, Rela4t2, Rela4t3, Rela4t4)) == 1, na.rm = TRUE) > 0 ~ 1,
                                 partici4 == 0 ~ NA,
                                 TRUE ~ 0),
         cohaby_rep_4 = case_when(Rela4t1 == 1 ~ RelaS4y1,
                                  Rela4t1 == 0| (is.na(Rela4t1) & Rela4t2 == 1) ~ RelaS4y2,
                                  TRUE ~ NA)) %>% 
  mutate(cohab_rep = case_when(rowSums(across(c(cohab_rep_3, cohab_rep_4, cohab_rep_5)) == 1, na.rm = TRUE) >= 1 ~ 1,
                               rowSums(across(c(partici3, partici4, partici5)) == 1, na.rm = TRUE) >= 1 ~ 0, 
                               TRUE ~ NA),
         cohaby_rep = case_when(cohab_rep == 1 ~ pmin(cohaby_rep_3, cohaby_rep_4, cohaby_rep_5, na.rm = TRUE),
                                cohab_rep == 0 & partici5 == 1 ~ 2020, 
                                cohab_rep == 0 &  partici5 == 0 & partici4 == 1 ~ 2005,
                                cohab_rep == 0 &  partici5 == 0 & partici4 == 0 & partici3 == 1 ~ 1999)) %>% 
  select(id, cohab_rep, cohaby_rep) 

marr_history <- select(UiN_data, id, partici3, partici4, partici5, RelaS3y1:RelaS3y4, RelaS3m1:RelaS3m4, Rela3t1:Rela3t4, RelaS4y1:RelaS4y4, RelaS4m1:RelaS4m4, Rela4t1:Rela4t4, Rela5_1) %>% 
  mutate(RelaS3y1 = (RelaS3y1 + 1900) +  (RelaS3m1-0.5)/12,
         RelaS3y2 = (RelaS3y2 + 1900) +  (RelaS3m2-0.5)/12,
         RelaS3y3 = (RelaS3y3 + 1900) +  (RelaS3m3-0.5)/12,
         RelaS3y4 = (RelaS3y4 + 1900) +  (RelaS3m4-0.5)/12,
         RelaS4y1 = RelaS4y1 +  (RelaS4m1-0.5)/12,
         RelaS4y2 = RelaS4y2 +  (RelaS4m2-0.5)/12,
         RelaS4y3 = RelaS4y3 +  (RelaS4m3-0.5)/12,
         RelaS4y4 = RelaS4y4 +  (RelaS4m4-0.5)/12,
         marr_rep_5 = case_when(Rela5_1 == -1 ~ 0,
                                Rela5_1 %in% 0:15 ~ 1),
         marry_rep_5 = case_when(Rela5_1 == -1 ~ 2020,
                                 Rela5_1 %in% 0:15 ~ 2020 - Rela5_1),
         across(c(Rela3t1, Rela3t2, Rela3t3, Rela3t4, Rela4t1, Rela4t2, Rela4t3, Rela4t4), 
                ~ case_when(.x == 2 ~ 1, # cohabitation
                            .x == 1 ~ 0,
                            TRUE ~ NA)),
         marr_rep_3 = case_when(rowSums(across(c(Rela3t1, Rela3t2, Rela3t3, Rela3t4)) == 1, na.rm = TRUE) > 0 ~ 1,
                                 partici3 == 0 ~ NA,
                                 TRUE ~ 0),
         marry_rep_3 = case_when(Rela3t1 == 1 ~ RelaS3y1,
                                 Rela3t1 == 0 & Rela3t2 == 1 ~ RelaS3y2,
                                 Rela3t1 == 0 & Rela3t2 == 0 & Rela3t3 == 1 ~ RelaS3y3,
                                 Rela3t1 == 0 & Rela3t2 == 0 & Rela3t3 == 0 & Rela3t4 == 1 ~ RelaS3y4,
                                  TRUE ~ NA),
         marr_rep_4 = case_when(rowSums(across(c(Rela4t1, Rela4t2, Rela4t3, Rela4t4)) == 1, na.rm = TRUE) > 0 ~ 1,
                                 partici4 == 0 ~ NA,
                                 TRUE ~ 0),
         marry_rep_4 = case_when(Rela4t1 == 1 ~ RelaS4y1,
                                 Rela4t1 == 0 & Rela4t2 == 1 ~ RelaS4y2,
                                 Rela4t1 == 0 & Rela4t2 == 0 & Rela4t3 == 1 ~ RelaS4y3,
                                 Rela4t1 == 0 & Rela4t2 == 0 & Rela4t3 == 0 & Rela4t4 == 1 ~ RelaS4y4,
                                  TRUE ~ NA)) %>% 
  mutate(marr_rep = case_when(rowSums(across(c(marr_rep_3, marr_rep_4, marr_rep_5)) == 1, na.rm = TRUE) >= 1 ~ 1,
                               rowSums(across(c(partici3, partici4, partici5)) == 1, na.rm = TRUE) >= 1 ~ 0, 
                               TRUE ~ NA),
         marry_rep = case_when(marr_rep == 1 ~ pmin(marry_rep_3, marry_rep_4, marry_rep_5, na.rm = TRUE),
                               marr_rep == 0 & partici5 == 1 ~ 2020, 
                               marr_rep == 0 &  partici5 == 0 & partici4 == 1 ~ 2005,
                               marr_rep == 0 &  partici5 == 0 & partici4 == 0 & partici3 == 1 ~ 1999)) %>% 
  select(id, marr_rep, marry_rep) 

relationship_history <- Reduce(function(x, y) merge(x, y, by = "id", all = TRUE),
                               list(marr_history, cohab_history, demo_siv)) 

family_form_data <- UiN_data %>% 
  left_join(., relationship_history, by = "id") %>% # marital status from registers
  left_join(., censoring, by = "id") %>% # register-based information on administrative right-censoring
  select(id, Conse4_1, partici3, partici4,partici5,
         age,
         Gende1_1, gende, # gender (self-reported and register-based)
         Disa1_03, Disa1_05, Disa2_09, Disa2_10, Disa2_11, Disa2_12, # asthma/lung disease, physical disability, diabetes (mellitus), impared hearing, vision, other disease/injury
         Origi1p1, Origi1p2, Origi1p3, Origi1p4, # mother's and father's ethnic background
         SexOr3_2, # sexual orientation
         Girlf1_1, # relationship status 
         House1_1, # living situation
         Sibli1_1, # number of siblings
         ParEd1_1:ParEd1_9, SOSBAK, # parents' education 
         ParJo1_1, ParJo1_2,  # father's and mother's work status
         ParJo1_7, ParJo1_8,  # father's and mother's occupation
         Urban1_1, # urbanity
         Rela5_1, Rela5_2, # cumulative length of committed relationships
  # EXTENDED ADJUSTMENT SET
         PBI1_01:PBI1_10, # parental warmth/care, over-control
         Subst1p1:Subst1p3, # parental alcohol use
         SCL1_01:SCL1_12, # pre-existing depression and anxiety symptoms
  # OUTCOMES
         Child3_1, Child4_1, Child5_1, Child3y1, Child4y1, Child3m1, Child4m1, Child5y1, antbarn, Fodselsdato_barn_01, # children
         marry_reg, marr_reg, cohab_rep, cohaby_rep, marr_rep, marry_rep,  # cohabitation and marriage
         year_censor, censor, # register-based information on right-censoring
  # MEDIATORS
         Trust4_1, SPPA1cf4, # social trust 
         SPPA1cf1:SPPA1cf5, SPPA4cf1:SPPA4cf5, # close friendships
         SPPA1sa1:SPPA1sa5, SPPA4sa1:SPPA4sa5, # social acceptance
         SS1b06, SS1b07, SS4b06, SS1c06, SS1c07, SS4c06,  SS1d06, SS1d07, SS4d06, SS4e06, SS4f06, # friend support
         Partn4_1, Marit4_1, # steady partnerships
         SS1b08, SS4b08, SS1c08, SS4c08, SS1d08, SS4d08, SS4e04, SS4f04, # partner support
         Heal4f09, Heal4l09, CTS3y3, CTS3y4, CTS3y5, Partn3_1,   # partner conflict
         SCL4_01:SCL4_12, # later depression and anxiety symptoms
         SPPA1sw1:SPPA1sw5, # pre-existing self-esteem 
         SPPA4sw1:SPPA4sw5, # later self-esteem 
         iesk2005:iesk2015, # net yearly income 
         uft2005:uft2014, # disability pension (ufC8rhetstrygd)
         sykd2005:sykd2014, # days of sickness benefits
         aap2010:aap2015, ledi2005:ledi2015, shji2005:shji2015, # social benefits/unemployment benefits (arbeidsavklaringspenger/sosialhjelp)
         UCLA2_1:UCLA2_5, UCLA3_1:UCLA3_5) %>% # loneliness
  mutate(gender = ifelse(is.na(Gende1_1), gende, Gende1_1),
         gender = ifelse(gender == 1, "female", "male"),
         disability = case_when(Disa1_05 == 1 | Disa2_10 == 1 | Disa2_11 == 1 ~ 1, 
                                       is.na(Disa1_05) & is.na(Disa2_10) & is.na(Disa2_11) ~ NA, 
                                       TRUE ~ 0),
         chronic_disease = case_when(Disa1_03 == 1 | Disa2_09 == 1 | Disa2_12 == 1 ~ 1, 
                                       is.na(Disa1_03) & is.na(Disa2_09) & is.na(Disa2_12) ~ NA,
                                       TRUE ~ 0),
         migrant_backgr = case_when(Origi1p1 == 1 | Origi1p2 == 1 ~ "Norway-born parent",
                                   Origi1p1 == 2 & Origi1p2 == 2 ~ "migrant"),
         sexual_orientation = case_when(SexOr3_2 %in% c(1,2,3) ~ "heterosexual",
                                        SexOr3_2 %in% c(4,5,6,7) ~ "diverse"),
         relationship_1 = case_when(Girlf1_1 %in% c(1) ~ "yes",
                                    Girlf1_1 %in% c(2,3) ~ "not"),
         living_situation = case_when(House1_1 %in% c(2,3,4,5,6,7,8) ~ "other",
                                      House1_1 == 1 ~ "with parents"),
         siblings = case_when(Sibli1_1 == 0 ~ "0",
                              Sibli1_1 == 1 ~ "1", 
                              Sibli1_1 >= 2 ~ "2+"),
         urbanity = case_when(Urban1_1 %in% c(1,2) ~ "rural",
                              Urban1_1 %in% c(3,4) ~ "urban"),
         education_sr = case_when(ParEd1_7 %in% c(1,2,3) | ParEd1_6 %in% c(1,2,3) ~ "college/university",
                                  ParEd1_3 %in% c(1,2,3) | ParEd1_4 %in% c(1,2,3) | ParEd1_5 %in% c(1,2,3) | ParEd1_1 %in% c(1,2,3) | ParEd1_2 %in% c(1,2,3) ~ "lower",
                                  TRUE ~ NA),
         education_reg = case_when(SOSBAK %in% c(4,3) ~ "college/university",
                                   SOSBAK  %in% c(2,1) ~ "lower",
                                   SOSBAK == 9 ~ NA),
         parental_education = ifelse(is.na(education_reg), education_sr, education_reg),
         work_status_1f = case_when(ParJo1_1 %in% c(1,2) ~ "employed",
                                    ParJo1_1 %in% c(3,4,5,6) ~ "unemployed",
                                    TRUE ~ NA),
         work_status_1m = case_when(ParJo1_2 %in% c(1,2) ~ "employed",
                                    ParJo1_2 %in% c(3,4,5,6) ~ "unemployed",
                                    TRUE ~ NA),
         parental_occupation = case_when(ParJo1_7 < ParJo1_8 ~ ParJo1_7,
                                         ParJo1_8 < ParJo1_7 ~ ParJo1_8,
                                         is.na(ParJo1_8) & is.na(ParJo1_7) ~ NA),
         parental_employment = case_when(work_status_1f == "employed"| work_status_1m == "employed" ~ "employed",
                                         is.na(work_status_1f) ~ work_status_1m,
                                         is.na(work_status_1m) ~ work_status_1f,
                                         work_status_1f == "unemployed" & work_status_1m == "unemployed" ~ "unemployed"),
         parental_alcoholuse = case_when(Subst1p1 %in% c(4,5) | Subst1p2 %in% c(4,5) | Subst1p3 %in% c(4,5)  ~ "heavy use",
                                         Subst1p1 == 1 & Subst1p2 == 1 & Subst1p3 == 1 ~ "abstinence",
                                         Subst1p1 %in% c(2,3) | Subst1p2 %in% c(2,3) | Subst1p3 %in% c(1,2,3)  ~ "moderate use",
                                         TRUE ~ NA),
        child_rep_3 = case_when(Child3_1 == 2 ~ 1, Child3_1 == 1 ~ 0),
        child_rep_4 = case_when(Child4_1 == 2 ~ 1, Child4_1 == 1 ~ 0),
        child_rep_5 = case_when(Child5_1 == 2 ~ 1, Child5_1 == 1 ~ 0),
        antbarn = ifelse(antbarn > 1, 1, antbarn),
        Fodselsdato_barn_01 = case_when(antbarn == 0 & censor == 1 ~ year_censor,
                                        antbarn == 0 & censor == 0 ~ 2016,
                                        antbarn >= 1 ~ Fodselsdato_barn_01),
        childy_rep_3 = (Child3y1+1900) + (Child3m1-0.5)/12,
        childy_rep_4 = Child4y1 + (Child3m1-0.5)/12,
        childy_rep_5 = Child5y1+1998,
        child_rep = case_when(rowSums(across(c(child_rep_3, child_rep_4, child_rep_5)) == 1, na.rm = TRUE) >= 1 ~ 1,
                              child_rep_5 == 0 | (child_rep_4 == 0 & is.na(child_rep_5)) | (child_rep_3 == 0 & is.na(child_rep_5) & is.na(child_rep_4)) ~ 0,
                              TRUE ~ NA),
        last_child_rep = case_when(!is.na(child_rep_5) ~ 2020,
                                   !is.na(child_rep_4) & is.na(child_rep_5) ~ 2005,
                                   !is.na(child_rep_3) & is.na(child_rep_4) & is.na(child_rep_5) ~ 1999),
        childy_rep = case_when(child_rep == 1 ~ pmin(childy_rep_3, childy_rep_4, childy_rep_5, na.rm = TRUE),
                               child_rep == 0 & partici5 == 1 ~ 2020, 
                               child_rep == 0 &  partici5 == 0 & partici4 == 1 ~ 2005,
                               child_rep == 0 &  partici5 == 0 & partici4 == 0 & partici3 == 1 ~ 1999)) %>% 
  # re-coding  & reverse-coding some variables
  mutate(across(c(UCLA2_1, UCLA2_2, UCLA3_1, UCLA3_2,
                  ends_with(c("sw1", "sw2", "cf4", "cf5", "sa1", "sa3")),
                  PBI1_03, PBI1_04, PBI1_05, PBI1_07, PBI1_08),
                ~ 5 - .x),   # re-coding reverse items
         across(c(SS1b06,SS1b07,SS1c06,SS1c07,SS1d06,SS1d07,SS1b08,SS1c08,SS1d08),
                ~ ifelse(.x %in% c(1,2,3), 1, .x)),
         across(c(Rela5_1, Rela5_2),
                ~ ifelse(.x == -1, 0, .x)),
         parental_occupation = 10 - parental_occupation)  %>% 
# calculating scores for psychological scales and composite indicators
  mutate(friend_support_1 = rowMeans(select(., c(SS1b06,SS1b07,SS1c06,SS1c07,SS1d06,SS1d07)), na.rm = T)*6,
         friend_support_4 = rowMeans(select(., c(SS4b06,SS4c06,SS4d06,SS4e06,SS4f06)), na.rm = T)*5,
         close_friends_1 = rowMeans(select(., c(SPPA1cf1:SPPA1cf5)), na.rm = T), 
         close_friends_4 = rowMeans(select(., c(SPPA4cf1:SPPA4cf5)), na.rm = T),
         social_trust_1 = as.numeric(SPPA1cf4),
         social_trust_4 = as.numeric(Trust4_1),
         relationship_4 = case_when(Marit4_1 == 1 ~ 0, Partn4_1 %in% c(2,3,4) ~ 1),
         soc_acceptance_1 = rowMeans(select(., c(SPPA1sa1:SPPA1sa5)), na.rm = T), 
         soc_acceptance_4 = rowMeans(select(., c(SPPA4sa1:SPPA4sa5)), na.rm = T),
         partner_support_1 = rowMeans(select(., c(SS1b08,SS1c08,SS1d08)), na.rm = T)*3, 
         partner_support_4 = rowMeans(select(., c(SS4b08,SS4c08,SS4d08,SS4e04,SS4f04))*5, na.rm = T),
         partner_conflict_4 = as.numeric(rowMeans(select(., c(Heal4f09, Heal4l09)), na.rm = T) > 0),
         partner_conflict_3 = rowMeans(select(., c(CTS3y3,CTS3y4,CTS3y5)), na.rm = T), 
         partner_conflict_3 = ifelse(Partn3_1 == 1, 0, partner_conflict_3),
         cum_length_rela = Rela5_1 + Rela5_2,
         cum_length_rela = ifelse(cum_length_rela > 15, 15, cum_length_rela),
         warmth_care = rowMeans(select(., PBI1_06:PBI1_10), na.rm = T),
         overcontrol = rowMeans(select(., PBI1_01:PBI1_05), na.rm = T),
         anxiety_1 = rowMeans(select(., SCL1_01:SCL1_06), na.rm = T), 
         depression_1 = rowMeans(select(., SCL1_07:SCL1_12), na.rm = T),
         selfesteem_1 = rowMeans(select(., SPPA1sw1:SPPA1sw5), na.rm = T),
         anxiety_4 = rowMeans(select(., SCL4_01:SCL4_06), na.rm = T), 
         depression_4 = rowMeans(select(., SCL4_07:SCL4_12), na.rm = T),
         selfesteem_4 = rowMeans(select(., SPPA4sw1:SPPA4sw5), na.rm = T),
         income_4 = rowMeans(select(., iesk2005:iesk2015), na.rm = T),
         income_4 = case_when(Conse4_1 == 2 ~ NA, 
                              Conse4_1 == 1 & is.na(income_4) ~ 0,
                              TRUE ~ income_4),
         disab_pension_4 = as.numeric(rowSums(select(., uft2005:uft2010), na.rm = T) > 0),
         #longterm_sick_4 = as.numeric(rowSums(across(c(sykd2005:sykd2009), ~ . >= 90), na.rm = TRUE) > 0),
         soc_benefits_4 = as.numeric(rowSums(select(., aap2010), na.rm = T) > 0),
         unemploy_benefits_4 = as.numeric(rowSums(across(c(ledi2005:ledi2010, shji2005:shji2010), ~ . >= 6000), na.rm = TRUE) > 0),
         across(c(income_4, disab_pension_4, unemploy_benefits_4, soc_benefits_4), ~ ifelse(Conse4_1 == 1, .x, NA)),
         #disability_LTSA_4 = case_when(disab_pension_4 == 1 | longterm_sick_4 == 1 ~ 1,
         #                            is.na(disab_pension_4 == 1) & is.na(longterm_sick_4 == 1) ~ NA,
         #                            TRUE ~ 0),
         benefits_4 = case_when(unemploy_benefits_4 == 1 | soc_benefits_4 == 1 ~ 1,
                                     is.na(unemploy_benefits_4 == 1) & is.na(soc_benefits_4 == 1) ~ NA,
                                     TRUE ~ 0),
         labor_mark_excl_4 = case_when(disab_pension_4 == 1 | benefits_4 == 1 ~ 1,
                                       Conse4_1 == 1 ~ NA,
                                       TRUE ~ 0),
         child = case_when(child_rep == 1 & antbarn == 0 | is.na(antbarn) ~ child_rep,
                           TRUE ~ antbarn),
         childy = case_when(child_rep == 1 & antbarn == 0 | is.na(antbarn)  ~ childy_rep,
                            TRUE ~ Fodselsdato_barn_01),
         cohab = cohab_rep,
         cohaby = cohaby_rep,
         marr = case_when((marr_rep == 1 & marr_reg == 0) | is.na(marr_reg) ~ marr_rep,
                          TRUE ~ marr_reg),
         marry = case_when((marr_rep == 1 & marr_reg == 0) | is.na(marry_reg) ~ marry_rep,
                          TRUE ~ marry_reg),
         partici34 = case_when(partici3 == 1|partici4 == 1 ~ 1,
                               TRUE ~ 0),
         loneliness_2 = rowMeans(select(., UCLA2_1:UCLA2_4), na.rm = T),
         loneliness_3 = rowMeans(select(., UCLA3_1:UCLA3_4), na.rm = T),
         loneli_dir_2 = UCLA2_5,
         loneli_dir_3 = UCLA3_5) %>% 
  filter(is.na(childy) | childy >= 1995, is.na(cohaby) | cohaby >= 1995, is.na(marry) | marry >= 1995) %>% 
  # standardization: calculating a POMP (percentage of maximum possible) scores
  mutate(across(starts_with("loneli"),
                ~ (.x - 1)/(4 - 1) * 100),
         across(c(childy, cohaby, marry), ~ .x - 1994.5)) %>% 
  # selecting final variables
  mutate(across(c(id, partici34,
                  gender, migrant_backgr, sexual_orientation, urbanity, 
                  chronic_disease, disability,  
                  child, marr, cohab,
                  relationship_1, relationship_4, labor_mark_excl_4,
                  living_situation, parental_education, parental_employment),
                ~ as.factor(.x)),
         across(c(parental_occupation,
                  warmth_care, overcontrol,
                  friend_support_1, close_friends_1, friend_support_4, close_friends_4,
                  depression_1, anxiety_1, selfesteem_1, depression_4, anxiety_4, selfesteem_4), 
                ~ (.x - min(.x, na.rm = T))/(max(.x, na.rm = T) - min(.x, na.rm = T)) * 100),
         across(c(age, parental_occupation, income_4, starts_with("loneli"), childy, marry, cohaby,
                  depression_1, anxiety_1, selfesteem_1, depression_4, anxiety_4, selfesteem_4,
                  friend_support_1, close_friends_1, friend_support_4, close_friends_4, warmth_care, overcontrol),
                ~ as.numeric(.x))) %>% 
  select(id, partici34,
         child, childy, marr, marry, cohab, cohaby,
         age, gender, migrant_backgr, sexual_orientation,  urbanity,
         chronic_disease, disability,   
         parental_education, parental_employment, parental_occupation, living_situation,
         warmth_care, overcontrol,
         depression_1, anxiety_1, selfesteem_1, depression_4, anxiety_4, selfesteem_4,
         income_4, labor_mark_excl_4,
         relationship_1, relationship_4, friend_support_1, close_friends_1, friend_support_4, close_friends_4, 
         starts_with("loneli"))
write.csv(family_form_data, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/family_form_data")


# loneliness scores
YiN_adol <- family_form_data %>% 
  summarise(mean = mean(loneliness_2, na.rm = TRUE), 
            sd = sd(loneliness_2, na.rm = TRUE))

ggplot(data = family_form_data) +
  geom_histogram(aes(x = loneliness_2)) +
  geom_vline(xintercept = YiN_adol$mean, linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = YiN_adol$mean + YiN_adol$sd, linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = YiN_adol$mean - YiN_adol$sd, linetype = "dashed", linewidth = 0.5) +
  theme_classic()
table(family_form_data$loneliness_2)




##############################
### SAMPLE CHARACTERISTICS ###
##############################

sample_charact_cat <- family_form_data %>% 
  select(gender, sexual_orientation, migrant_backgr, urbanity, chronic_disease, disability,
         parental_education, parental_employment, living_situation, relationship_1) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  select(name, value, stat) 

sample_charact_conti <- family_form_data %>% 
  select(age, parental_occupation,
         warmth_care, overcontrol, 
         depression_1, anxiety_1, selfesteem_1, 
         friend_support_1, close_friends_1) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"),
            median = formatC(round(median(value, na.rm = TRUE), 2), format = "f", digits = 2),
            min_max = paste0(formatC(round(min(value, na.rm = TRUE), 0), format = "f", digits = 0), " to ", 
                             formatC(round(max(value, na.rm = TRUE), 0), format = "f", digits = 0)))

sample_characteristics <- rbind(sample_charact_cat, sample_charact_conti) %>%
  mutate(name = factor(name, levels = c("age", "gender", "migrant_backgr",  "sexual_orientation", "urbanity", 
                                        "parental_education", "parental_employment", "parental_occupation", "living_situation", 
                                        "chronic_disease", "disability",
                                        "warmth_care", "overcontrol", 
                                        "relationship_1", "friend_support_1", "close_friends_1",
                                        "depression_1", "anxiety_1", "selfesteem_1"), 
                       ordered = TRUE)) %>%
  arrange(name) %>% 
  select(-median) 
write.csv(sample_characteristics, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/sample_characteristics")


# EXTENDED CONTROLS AND MEDIATORS
contr_med_cat <- family_form_data %>% 
  select(labor_mark_excl_4, relationship_4) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  select(name, value, stat) 

contr_med_conti <- family_form_data %>% 
  select(depression_4, anxiety_4, selfesteem_4, income_4, friend_support_4, close_friends_4) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"),
            median = formatC(round(median(value, na.rm = TRUE), 2), format = "f", digits = 2),
            min_max = paste0(formatC(round(min(value, na.rm = TRUE), 0), format = "f", digits = 0), " to ", 
                             formatC(round(max(value, na.rm = TRUE), 0), format = "f", digits = 0)))

contr_med_stats <- rbind(contr_med_cat, contr_med_conti) %>%
  mutate(name = factor(name, levels = c("depression_4", "anxiety_4", "selfesteem_4", 
                                        "income_4", "labor_mark_excl_4",
                                        "relationship_4", "friend_support_4", "close_friends_4"), 
                       ordered = TRUE)) %>%
  arrange(name) %>% 
  select(-median) 
write.csv(contr_med_stats , "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/contr_med_stats ")

# FAMILY OUTCOMES
family_event <- family_form_data %>% 
  select(marr, cohab, child) %>% 
  mutate(across(everything(), as.factor)) %>% 
  pivot_longer(everything()) %>% 
  filter(!is.na(value)) %>% 
  count(name, value) %>% 
  group_by(name) %>% 
  mutate(prop = formatC(round(n/sum(n)*100, 2), format = "f", digits = 2),
         stat = paste(n, paste0("(", prop, ")"))) %>% 
  filter(value != 0) %>% 
  select(name, stat)

family_time <- family_form_data %>% 
  select(marry, cohaby, childy) %>% 
  pivot_longer(everything()) %>% 
  group_by(name) %>% 
  summarise(stat = paste0(formatC(round(mean(value, na.rm = TRUE), 2), format = "f", digits = 2), " (", 
                          formatC(round(sd(value, na.rm = TRUE), 2), format = "f", digits = 2), ")"))

family_outcome_stats <- rbind(family_event, family_time) 
write.csv(family_outcome_stats, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/family_outcome_stats")


### MULTIPLE IMPUTATION ###

# missing data exploration
missing_props <- family_form_data %>% 
  select(-id) %>% 
  summarise(across(everything(), ~ round(mean(is.na(.))*100))) %>% 
  pivot_longer(cols = everything(),
               names_to = "variable",
               values_to = "value") %>% 
  arrange(desc(value))
write.csv(missing_props, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Results/Tables/missing_props")


# dry run for specifying predictors and imputation methods
init_imp <- mice(family_form_data, maxit = 0)

# predictor matrix
predictor_matrix <- init_imp$predictorMatrix
predictor_matrix[,"id"] <- 0
predictor_matrix["id",] <- 0
# we are including all variables in imputation models

# imputation methods
imp_method <- init_imp$method
# predictive mean matching (pmm) for continuous data,
# logistic regression (logreg) for binary, and
# polytomous regression (polyreg) for un-ordered categorical, 

# MULTIPLE IMPUTATION
set.seed(12345)
Imp1 <- mice(family_form_data, 
             m = 20, # number of imputed datasets
             maxit = 5, # number of iterations
             method = imp_method, 
             predictorMatrix = predictor_matrix)

plot(Imp1) 

imp_family_form_dataset <-  complete(Imp1, "long") 
write.csv(imp_family_form_dataset, "N:/durable/Data_analyses/Libor/Loneliness_Family_Transitions/Data/imp_family_form_dataset")


