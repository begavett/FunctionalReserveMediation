pacman::p_load(brms, performance, tidyr, dplyr, ggplot2, posterior, hablar, 
               readr, sjlabelled, lme4, psych, brms, lavaan, janitor, data.table,
               WeightIt, posterior, broom.mixed, officer)
source('/Users/brandon/Dropbox/Projects/APPROX-CR Kaiser/src/merge_akls_mri_pet.R')
source("~/Dropbox/Research/Code/box_dir.R")
source("~/Dropbox/Research/Code/blom_transform.R")
source("src/summarize_mediation.R")
SPPB <- read_csv("~/Library/CloudStorage/Box-Box/Local Data/UC Davis/SPPB.csv")
LEAF <- read_csv("~/Library/CloudStorage/Box-Box/Local Data/UC Davis/LEAF.csv")

n_draws <- 100 # how many times to randomly sample from the posterior distributions

options(max.print = 10000)

dat_merge

dat_adrc <- dat_merge %>%
  filter(study == "ADC") %>%
  mutate(id = parse_number(id)) %>%
  left_join(SPPB %>% 
              select(id = SubjectStudyID, wave = ClinAssessN, SCRTOT) %>%
              set_na(SCRTOT, na = c(-9, -7, -6)), by = c("id", "wave")) %>%
  left_join(LEAF %>%
              select(id = SubjectStudyID, wave = ClinAssessN, AG60RAREAD:AG60PAEXHV) %>%
              set_na(AG60RAREAD:AG60PAEXHV, na = c(-88, -9, -6)) %>%
              mutate(PA60 = AG60PAWKLT + AG60PAWKHV + AG60PAHSLT + AG60PAHSHV + AG60PAEXLT + AG60PAEXHV), by = c("id", "wave")) %>%
  mutate(female = case_when(gender == 2 ~ 1,
                            gender == 1 ~ 0,
                            TRUE ~ NA),
         age70 = aget89_bl - 70,
         edu12 = education - 12,
         ecog = (ecogmem + ecoglangsem + ecogvssp + ecogplan + ecogorg + ecogdivatt)/6,
         ecog01 = (ecog - 1)/3,
         ecog01 = case_when(ecog01 == 0 ~ .0001,
                            ecog01 == 1 ~ .9999,
                            TRUE ~ ecog01),
         ecog01r = 1 - ecog01,
         cdr01 = cdrsum/18,
         cdr01 = case_when(cdr01 == 0 ~ .0001,
                           cdr01 == 1 ~ .9999,
                           TRUE ~ cdr01),
         sppb01 = SCRTOT/16,
         sppb01 = case_when(sppb01 == 0 ~ .0001,
                            sppb01 == 1 ~ .9999,
                            TRUE ~ cdr01)) %>%
  select(id, time, aget89_bl, age70, education, edu12, female, cdrsum, cdr01, cdrglob, dxbl, study, wave, race, 
         unionsignature, vrmem, sem, exec, ecog, ecog01, ecog01r, sppb = SCRTOT, sppb01, AG60RAREAD:AG60PAEXHV, PA60) %>%
  arrange(id, time) %>%
  group_by(id) %>%
  fill(c(AG60RAREAD:AG60PAEXHV, PA60), .direction = "updown") %>%
  mutate(hasUS = case_when(any(!is.na(unionsignature)) ~ TRUE,
                           TRUE ~ FALSE),
         hasVRMEM = case_when(any(!is.na(vrmem)) ~ TRUE,
                              TRUE ~ FALSE),
         hasECOG = case_when(any(!is.na(ecog)) ~ TRUE,
                             TRUE ~ FALSE),
         hasSPPB = case_when(any(!is.na(sppb)) ~ TRUE,
                             TRUE ~ FALSE),
         over60 = case_when(aget89_bl > 60 ~ TRUE,
                            aget89_bl <= 60 ~ FALSE),
         firstSPPB = cumsum(!is.na(sppb)) == 1 & !is.na(sppb),
         firstECOG = cumsum(!is.na(ecog)) == 1 & !is.na(ecog),
         firstVRMEM = cumsum(!is.na(vrmem)) == 1 & !is.na(vrmem),
         firstUS = cumsum(!is.na(unionsignature)) == 1 & !is.na(unionsignature)) %>%
  ungroup() %>%
  rowwise() %>%
  mutate(firstSPPBtime = if(firstSPPB) time else NA,
         firstECOGtime = if(firstECOG) time else NA,
         firstVRMEMtime = if(firstVRMEM) time else NA,
         firstUStime = if(firstUS) time else NA,
         firstSPPBwave = if(firstSPPB) wave else NA,
         firstECOGwave = if(firstECOG) wave else NA,
         firstVRMEMwave = if(firstVRMEM) wave else NA,
         firstUSwave = if(firstUS) wave else NA) %>%
  ungroup() %>%
  group_by(id) %>%
  fill(c(firstSPPBtime:firstUStime, firstSPPBwave:firstUSwave), .direction = "downup") %>%
  mutate(time_c_SPPB1 = time - firstSPPBtime,
         time_c_ECOG1 = time - firstECOGtime,
         time_c_VRMEM1 = time - firstVRMEMtime,
         time_c_US1 = time - firstUStime,
         wave_c_SPPB1 = wave - firstSPPBwave,
         wave_c_ECOG1 = wave - firstECOGwave,
         wave_c_VRMEM1 = wave - firstVRMEMwave,
         wave_c_US1 = wave - firstUSwave,
         wave_c_US_Tneg1 = lead(wave_c_US1),
         wave_c_US_Tpos1 = lag(wave_c_US1, 1),
         wave_c_US_Tpos2 = lag(wave_c_US1, 2),
         T0 = time_c_US1, # Union Signature intercept
         T1 = lag(time_c_US1, 1), # SENAS intercepts
         T2 = lag(time_c_US1, 2), # ECog intercept
         T3 = lag(time_c_US1, 3)) %>% # CDR intercept
  ungroup()

describe(dat_adrc)

bl_senas <- dat_adrc %>%
  filter(time_c_VRMEM1 == 0) %>%
  summarise(across(c(vrmem, sem, exec), mean_, .names = "{col}_m"),
            across(c(vrmem, sem, exec), sd_, .names = "{col}_sd"))

dat_adrc$vrmem_st <- (dat_adrc$vrmem - bl_senas$vrmem_m) / bl_senas$vrmem_sd
dat_adrc$exec_st <- (dat_adrc$exec - bl_senas$exec_m) / bl_senas$exec_sd
dat_adrc$sem_st <- (dat_adrc$sem - bl_senas$sem_m) / bl_senas$sem_sd

bl_us <- dat_adrc %>%
  filter(time_c_US1 == 0) %>%
  summarise(across(c(unionsignature), mean_, .names = "{col}_m"),
            across(c(unionsignature), sd_, .names = "{col}_sd"))

dat_adrc$unionsignature_st <- (dat_adrc$unionsignature - bl_us$unionsignature_m) / bl_us$unionsignature_sd


dat_adrc <- dat_adrc %>%
  group_by(id) %>%
  mutate(vrmem_st_bl = vrmem_st[which(!is.na(vrmem_st))[1]],
         exec_st_bl = exec_st[which(!is.na(exec_st))[1]],
         sem_st_bl = sem_st[which(!is.na(sem_st))[1]],
         unionsignature_st_bl = unionsignature_st[which(!is.na(unionsignature_st))[1]]) %>%
  ungroup() %>%
  mutate(vrmem_st_chg = vrmem_st - vrmem_st_bl,
         exec_st_chg = exec_st - exec_st_bl,
         sem_st_chg = sem_st - sem_st_bl,
         unionsignature_st_chg = unionsignature_st - unionsignature_st_bl) %>%
  filter(!race == "Native American")

data.frame(dat_adrc)

describe(dat_adrc)



# Time 0: UnionSignature ------------------------------------------------------------------


us_T0_int_mod <- brm(unionsignature_st ~ T0 + (1 | id),
                     data = dat_adrc,
                     init = 0,
                     chains = 4,
                     cores = 4,
                     iter = 8000,
                     backend = "cmdstanr",
                     file = "Analysis/us_T0_int_mod",
                     file_refit = "on_change")

us_T0_int_mod
pp_check(us_T0_int_mod, ndraws = 200)
#conditional_effects(us_T0_int_mod)


# Extract random intercepts
post_US0 <- as_draws_df(us_T0_int_mod) %>% 
  select(starts_with("r_id["))
US0_intercepts <- post_US0[, grepl("r_id\\[.*Intercept\\]", colnames(post_US0))]
colnames(US0_intercepts) <- paste0("id", parse_number(colnames(US0_intercepts)))



# Time 1: SENAS ------------------------------------------------------------------



vrmem_T1_int_mod <- brm(vrmem_st ~ T1 + (1 | id),
                        data = dat_adrc,
                        init = 0,
                        chains = 4,
                        cores = 4,
                        iter = 8000,
                        backend = "cmdstanr",
                        file = "Analysis/vrmem_T1_int_mod",
                        file_refit = "on_change")

vrmem_T1_int_mod
pp_check(vrmem_T1_int_mod, ndraws = 200)
#conditional_effects(vrmem_T1_int_mod)

# Extract random intercepts
post_VRMEM <- as_draws_df(vrmem_T1_int_mod) %>% 
  select(starts_with("r_id["))
VRMEM_intercepts <- post_VRMEM[, grepl("r_id\\[.*Intercept\\]", colnames(post_VRMEM))]
colnames(VRMEM_intercepts) <- paste0("id", parse_number(colnames(VRMEM_intercepts)))


exec_T1_int_mod <- brm(exec_st ~ T1 + (1 | id),
                       data = dat_adrc,
                       init = 0,
                       chains = 4,
                       cores = 4,
                       iter = 8000,
                       backend = "cmdstanr",
                       file = "Analysis/exec_T1_int_mod",
                       file_refit = "on_change")

exec_T1_int_mod
pp_check(exec_T1_int_mod, ndraws = 200)
#conditional_effects(exec_T1_int_mod)

# Extract random intercepts
post_EXEC <- as_draws_df(exec_T1_int_mod) %>% 
  select(starts_with("r_id["))
EXEC_intercepts <- post_EXEC[, grepl("r_id\\[.*Intercept\\]", colnames(post_EXEC))]
colnames(EXEC_intercepts) <- paste0("id", parse_number(colnames(EXEC_intercepts)))


sem_T1_int_mod <- brm(sem_st ~ T1 + (1 | id),
                      data = dat_adrc,
                      init = 0,
                      chains = 4,
                      cores = 4,
                      iter = 8000,
                      backend = "cmdstanr",
                      file = "Analysis/sem_T1_int_mod",
                      file_refit = "on_change")

sem_T1_int_mod
pp_check(sem_T1_int_mod, ndraws = 200)
#conditional_effects(sem_T1_int_mod)

# Extract random intercepts
post_SEM <- as_draws_df(sem_T1_int_mod) %>% 
  select(starts_with("r_id["))
SEM_intercepts <- post_SEM[, grepl("r_id\\[.*Intercept\\]", colnames(post_SEM))]
colnames(SEM_intercepts) <- paste0("id", parse_number(colnames(SEM_intercepts)))


# Time 2: ECog ------------------------------------------------------------------


ecog_mod <- brm(ecog01 ~ T2 + (1 | id), 
                data = dat_adrc,
                family = Beta(),
                init = 0,
                chains = 4,
                cores = 4,
                iter = 8000,
                backend = "cmdstanr",
                file = "Analysis/ecog_mod",
                file_refit = "on_change")

ecog_mod
pp_check(ecog_mod, ndraws = 200)
#conditional_effects(ecog_mod)

# Extract random intercepts
post_ECOG <- as_draws_df(ecog_mod) %>% 
  select(starts_with("r_id["))
ECOG_intercepts <- post_ECOG[, grepl("r_id\\[.*Intercept\\]", colnames(post_ECOG))]
colnames(ECOG_intercepts) <- paste0("id", parse_number(colnames(ECOG_intercepts)))


# Mediation Analysis ------------------------------------------------------



dat_adrc_use <- dat_adrc %>%
  select(id, age70, edu12, female, race, cdr01, T3, PA60)


df_list <- vector("list", n_draws)

ids <- unique(dat_adrc_use$id)


set.seed(90210)
for (i in 1:n_draws) {
  
  # Sample a posterior draw
  draw_df <- VRMEM_intercepts[sample(1:nrow(VRMEM_intercepts), 1), ] %>%
    data.frame() %>%
    t() %>%
    data.frame() %>%
    magrittr::set_names("VRMEMIntT1") %>%
    mutate(id = rownames(.)) %>%
    left_join(EXEC_intercepts[sample(1:nrow(EXEC_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("EXECIntT1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(SEM_intercepts[sample(1:nrow(SEM_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("SEMIntT1") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(ECOG_intercepts[sample(1:nrow(ECOG_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("ECogIntT2") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    left_join(US0_intercepts[sample(1:nrow(US0_intercepts), 1), ] %>%
                data.frame() %>%
                t() %>%
                data.frame() %>%
                magrittr::set_names("USIntT0") %>%
                mutate(id = rownames(.)),
              by = "id") %>%
    mutate(id = parse_number(id),
           CogIntT1 = rowMeans(across(c(VRMEMIntT1, EXECIntT1, SEMIntT1)), na.rm = TRUE),
           across(c(ECogIntT2, VRMEMIntT1, EXECIntT1, SEMIntT1, CogIntT1, USIntT0), blom_transform, .names = "{.col}blom"))
  
  # Merge with original dataset
  df_list[[i]] <- dat_adrc_use %>% left_join(draw_df, by = "id")
}

rbindlist(df_list, idcol = "draw") %>%
  distinct(id, draw, .keep_all = TRUE) %>%
  select(ECogIntT2blom:USIntT0blom, cdr01) %>%
  cor(use = "pairwise")

med_mod1 <- bf(CogIntT1blom ~ USIntT0blom + age70 + edu12 + female + race) + 
  bf(ECogIntT2blom ~ CogIntT1blom + USIntT0blom + age70 + edu12 + female + race) +
  bf(cdr01 ~ T3*(USIntT0blom * CogIntT1blom + CogIntT1blom * ECogIntT2blom + USIntT0blom * ECogIntT2blom + age70 + edu12 + female + race) + (1 + T3 | id),
     family = Beta()) +
  set_rescor(FALSE)  # separate residuals

med_mod2 <- bf(VRMEMIntT1blom ~ USIntT0blom + age70 + edu12 + female + race) + 
  bf(ECogIntT2blom ~ VRMEMIntT1blom + USIntT0blom + age70 + edu12 + female + race) +
  bf(cdr01 ~ T3*(USIntT0blom * VRMEMIntT1blom + VRMEMIntT1blom * ECogIntT2blom + USIntT0blom * ECogIntT2blom + age70 + edu12 + female + race) + (1 + T3 | id),
     family = Beta()) +
  set_rescor(FALSE)  # separate residuals

test_med <- brm(med_mod1,
                data = df_list[[1]],
                backend = "cmdstanr",
                chains = 4,
                cores = 4,
                init = 0,
                file = "Analysis/test_med",
                file_refit = "on_change")
test_med
pp_check(test_med, ndraws = 200, resp = "cdr01")
summarize_mediation(test_med,
                    X = "USIntT0blom",
                    M1 = "CogIntT1blom",
                    M2 = "ECogIntT2blom",
                    Y = "cdr01")

# Cognitive reserve effects on CDR slope
conditional_effects(test_med, effects = "T3:CogIntT1blom", conditions = data.frame(USIntT0blom = c(-1, 0, 1)), resp = "cdr01")

# Functional reserve effects on CDR slope
conditional_effects(test_med, effects = "T3:ECogIntT2blom", conditions = data.frame(CogIntT1blom = c(-1, 0, 1)), resp = "cdr01")


# Cognitive reserve effects on CDR intercept
conditional_effects(test_med, effects = "USIntT0blom:CogIntT1blom", resp = "cdr01")

# Functional reserve effects on CDR intercept
conditional_effects(test_med, effects = "CogIntT1blom:ECogIntT2blom", resp = "cdr01")




if(!file.exists("Analysis/multi_med.rds")) {
  multi_med <- brm_multiple(med_mod1,
                            data = df_list,
                            chains = 4,
                            cores = 4,
                            init = 0,
                            file = "Analysis/multi_med",
                            file_refit = "always")
} else {
  multi_med <- readRDS("Analysis/multi_med.rds")
}



if(!file.exists("Analysis/multi_med_mem.rds")) {
  multi_med_mem <- brm_multiple(med_mod2,
                            data = df_list,
                            chains = 4,
                            cores = 4,
                            init = 0,
                            file = "Analysis/multi_med_mem",
                            file_refit = "always")
} else {
  multi_med_mem <- readRDS("Analysis/multi_med_mem.rds")
}


multi_med
pp_check(multi_med, ndraws = 200, resp = "cdr01")

read_docx() %>%  # a new, empty document
  body_add_table(data.frame(tidy(multi_med)) %>% mutate(across(estimate:conf.high, \(x) round(x, 3))), style = "table_template") %>% 
  print(target="Manuscript/Tables/Table2.docx")





# Cognitive reserve effects on CDR slope
conditional_effects(multi_med, effects = "T3:CogIntT1blom", conditions = data.frame(USIntT0blom = c(-1, 0, 1)), resp = "cdr01")

# Functional reserve effects on CDR slope
conditional_effects(multi_med, effects = "T3:ECogIntT2blom", conditions = make_conditions(data.frame(CogIntT1blom = c(-1, 0, 1),
                                                                                                     USIntT0blom = c(-1, 0, 1)),
                                                                                          vars = c("CogIntT1blom", "USIntT0blom")), 
                    resp = "cdr01")


# Cognitive reserve effects on CDR intercept
conditional_effects(multi_med, effects = "USIntT0blom:CogIntT1blom", resp = "cdr01")

# Functional reserve effects on CDR intercept
conditional_effects(multi_med, effects = "CogIntT1blom:ECogIntT2blom", conditions = data.frame(USIntT0blom = c(-1, 0, 1)), 
                    resp = "cdr01")


# Counterfactuals

draws <- as_draws_df(multi_med)


# Run mediation
results <- run_serial_mediation_scaled(
  draws = draws,
  ref = list(age70 = 15, edu12 = -4, female = 0),
  A = "USIntT0blom",
  M1 = "CogIntT1blom",
  M2 = "ECogIntT2blom",
  Y = "cdr01",
  time_var = "T3",
  T3_val = 0
)


data.frame(
  TE = quantile(results$TE, c(.025, .5, .975)),
  NDE = quantile(results$NDE, c(.025, .5, .975)),
  NIE = quantile(results$NIE_total, c(.025, .5, .975)),
  NIE_M1_Y = quantile(results$NIE_M1_Y, c(.025, .5, .975)),
  NIE_M1_M2_Y = quantile(results$NIE_M1_M2_Y, c(.025, .5, .975))
) %>%
  t() %>%
  data.frame()

plot_mediation_colored(results)

results_mod <- compute_moderated_effects(
  draws = draws,
  Y  = "cdr01",
  X1 = "USIntT0blom",
  X2 = "CogIntT1blom",
  M1 = "CogIntT1blom",
  M2 = "ECogIntT2blom",
  M1_levels = c(-1, 0, 1),
  M2_levels = c(-1, 0, 1)
)

plot_moderated_effects(results_mod, scale = "response", rescale_by = 18)



