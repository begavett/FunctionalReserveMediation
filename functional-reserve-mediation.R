# ============================================================================
# Pathways: full pipeline, start to finish
#
# PART 1   Data prep and anchors
# PART 2   Stage one: measurement model
# PART 3   Extract person-level intercepts
# PART 4   Plausible-value datasets
# PART 4a  Selection weights          (sources src/selection-weights.R)
# PART 5   Models A and B
# PART 6   Priors
# PART 7   Prior predictive check
# PART 8   Fit and diagnostics
# PART 9   Reference profiles at levels of brain health; the beta for
#          Model B's reserve cells
# PART 10  Counterfactual mediation   (uses src/helper.R)
# PART 11  Figures and tables
# PART 12  Sensitivity: modelled baseline ECog (sources
#          src/sensitivity-extended-ecog.R)
# PART 13  Sensitivity: ECog ceiling (sources src/sensitivity-ecog-ceiling.R)
# PART 14  Sensitivity: Model A with imputed baseline ECog (sources
#          src/sensitivity-imputed-ecog.R)
# PART 15  Sensitivity: reserve held fixed along the exposure (sources
#          src/sensitivity-baseline-shift.R)
#
# Needs the src/helper.R that has the fr_on_cr argument.
#
# Two models, not one:
#   A (cognitive reserve)  376 people, moderator = VMEFT0blom
#   B (functional reserve) 225 people, moderators = VMEFT0blom + ECogT0blom
# Baseline ECog is missing for 43% because the measure entered the protocol
# partway through. Both are weighted to the same target so the A-vs-B contrast
# is interpretable.
#
# src/summarize_mediation.R is NOT sourced. It implements the
# product-of-coefficients approach, which (a) co-authors asked to drop in
# favour of a single counterfactual framing, and (b) is invalid here anyway:
# with a logit link a*b is not an effect on the CDR-SB scale, and with
# USIntT0blom * VMEFT0blom in the model there is no single a-path coefficient
# to pull.
# ============================================================================
library(pacman)
pacman::p_load(brms, cmdstanr, tidyr, dplyr, ggplot2, posterior, hablar,
               readr, sjlabelled, psych, janitor, data.table, forcats,
               WeightIt, cobalt, broom.mixed, readxl, purrr, tibble)

source("~/Dropbox/Research/Code/blom_transform.R")
source("src/helper.R")

n_draws <- 100
options(max.print = 10000)


# PART 1: Data prep and anchors ------------------------------------------------

akls <- readRDS("~/Library/CloudStorage/OneDrive-UCDavisHealth/Research/Data/Merged ADC KHANDLE LA90 STAR Data/adc_khan_la90_star_if_l2.rds")
mri  <- readRDS("~/OneDrive - UC Davis Health/Research/Data/Merged ADC KHANDLE LA90 STAR Data/adc_mri_dx_longit_combat.rds") %>%
  clean_names() %>%
  rename(first_mri = first_senas_scan)

dat_merge <- akls %>%
  arrange(id, time) %>%
  group_by(id) %>% mutate(dxbl = first(dx)) %>% ungroup() %>%
  select(id, study, wave, time, education, gender, aget89_bl, race, dxbl, dx,
         vrmem, sem, exec,
         ecogmem, ecoglangsem, ecogvssp, ecogplan, ecogorg, ecogdivatt,
         cdrsum, cdrglob, e4) %>%
  left_join(mri %>% select(id, time, unsig_fsc_st, first_mri),
            by = c("id", "time")) %>%
  group_by(id) %>% mutate(dxmri1 = dx[which(first_mri == 1)[1]]) %>% ungroup()

dat_adrc <- dat_merge %>%
  filter(study == "ADC") %>%
  mutate(id = parse_number(id)) %>%
  mutate(
    female = case_when(gender == 2 ~ 1, gender == 1 ~ 0, TRUE ~ NA),
    age70  = aget89_bl - 70,
    edu12  = education - 12,
    ecog   = (ecogmem + ecoglangsem + ecogvssp + ecogplan + ecogorg + ecogdivatt) / 6,
    # reversed so higher = better functioning, matching brain and cognition.
    # NOTE for the Methods: this flips the sign of every ECog coefficient
    # relative to conventional ECog reporting.
    ecogr  = 5 - ecog,
    # ecog = 1 (no difficulty) becomes ecogr = 4, the scale MAXIMUM, so the
    # latent value is at or ABOVE it: RIGHT censoring. 11.5% of observations,
    # concentrated at 17% among cognitively normal participants.
    ecogr_cens = case_when(ecogr >= 4 - 1e-8 ~ "right",
                           ecogr <= 1 + 1e-8 ~ "left",
                           is.na(ecogr)      ~ NA_character_,
                           TRUE              ~ "none"),
    # half-point steps -> integers 0-36. Replaces cdr01, where 44% of
    # observations were exact zeros recoded to .0001 (logit -9.2).
    cdr36    = cdrsum * 2,
    cdr36_tr = 36L
  ) %>%
  select(id, time, wave, aget89_bl, age70, education, edu12, female, e4,
         cdrsum, cdr36, cdr36_tr, cdrglob, dxbl, dxmri1, dx, study, race,
         unsig_fsc_st, vrmem, sem, exec, ecog, ecogr, ecogr_cens) %>%
  filter(race != "Native American" | is.na(race)) %>%   # != drops NA silently
  arrange(id, time)

## Merge near-duplicate visits -------------------------------------------------
# Visits are roughly annual. Rows less than merge_window apart are one visit
# entered as two (e.g. cognition on one row, ECog and CDR on the next), so
# they are collapsed into a single row: earliest time, and the first
# non-missing value of each measure. This must happen BEFORE the anchors are
# built, because anchors are defined by visit order.

merge_window <- 0.25   # years
max_gap      <- 3      # years; longest allowed interval between anchors

dat_adrc <- dat_adrc %>%
  arrange(id, time) %>%
  group_by(id) %>%
  mutate(visit = cumsum(is.na(lag(time)) | (time - lag(time)) >= merge_window)) %>%
  group_by(id, visit) %>%
  mutate(n_merged = n()) %>%
  summarise(across(everything(), \(x) x[!is.na(x)][1]), .groups = "drop") %>%
  select(-visit) %>%
  arrange(id, time)

dat_adrc %>% count(n_merged)                      # rows built from 1, 2, ... originals
dat_adrc %>% filter(n_merged > 1) %>% select(id, wave, time, n_merged)

## Anchors ---------------------------------------------------------------------
# Each anchor is the actual time of a specific visit, indexed relative to the
# first MRI. T_k = 0 at the visit k positions after the scan, and every T_k is
# defined on every row (negative before the anchor) so rows are not dropped
# from sub-models that do not use that anchor.
#
# The previous lag()-based coding made T1[i] = time[i-1] - t0_time, so the
# time metric was the PREVIOUS visit's clock, and T = 0 was never reached for
# anyone scanned late in their sequence -- silently extrapolating their
# intercepts past their last observation.

dat_adrc <- dat_adrc %>%
  group_by(id) %>%
  mutate(
    us_pos  = if (any(!is.na(unsig_fsc_st))) which(!is.na(unsig_fsc_st))[1] else NA_integer_,
    n_after = n() - us_pos,
    T0 = if (any(!is.na(us_pos)))                      time - time[us_pos]     else NA_real_,
    T1 = if (any(!is.na(us_pos)) && any(n_after >= 1)) time - time[us_pos + 1] else NA_real_,
    T2 = if (any(!is.na(us_pos)) && any(n_after >= 2)) time - time[us_pos + 2] else NA_real_,
    T3 = if (any(!is.na(us_pos)) && any(n_after >= 3)) time - time[us_pos + 3] else NA_real_
  ) %>%
  ungroup()

## Spacing eligibility ---------------------------------------------------------
# The design is "the scan visit and the three visits after it, about a year
# apart". Someone whose next visit is many years later does not fit that, so
# every interval between anchors must be no longer than max_gap. People who
# fail lose their T1-T3 anchors and are treated like anyone else without
# enough follow-up. `eligible` is the single definition of the design-eligible
# cohort used downstream (including the selection-weight target).

spacing_bad <- dat_adrc %>%
  filter(!is.na(T3)) %>%
  group_by(id) %>%
  summarise(scan_to_T1 = -first(T1[T0 == 0]),
            T1_to_T2   =  first(T1[T2 == 0]),
            T2_to_T3   =  first(T2[T3 == 0]), .groups = "drop") %>%
  filter(if_any(-id, \(x) x > max_gap)) %>%
  pull(id)

dat_adrc <- dat_adrc %>%
  mutate(spacing_excluded = id %in% spacing_bad,
         across(c(T1, T2, T3), \(x) ifelse(spacing_excluded, NA_real_, x)),
         eligible = !is.na(T3))

dat_adrc %>% distinct(id, eligible, spacing_excluded) %>%
  count(eligible, spacing_excluded)

# Inclusion is now explicit: three visits AFTER the scan for all four anchors
# to fall on real visits.
dat_adrc %>%
  distinct(id, us_pos, n_after) %>%
  summarise(n_total       = n(),
            no_mri        = sum(is.na(us_pos)),
            mri_only      = sum(!is.na(us_pos) & n_after < 1),
            enough_for_T1 = sum(!is.na(us_pos) & n_after >= 1),
            enough_for_T2 = sum(!is.na(us_pos) & n_after >= 2),
            enough_for_T3 = sum(!is.na(us_pos) & n_after >= 3))

# Every anchor should sit on a real visit
dat_adrc %>% filter(!is.na(T3)) %>% group_by(id) %>%
  summarise(closest = min(abs(T3))) %>% count(closest < 1e-8)

## Visit-spacing checks --------------------------------------------------------
# Visits are meant to be roughly annual. Gaps of a few weeks should not
# exist, and they matter here because the anchors are defined by visit ORDER:
# a stray near-duplicate row becomes T1, T2 or T3. Very long gaps matter too,
# because the "next visit" anchor can then be many years after the scan.
#
# This block reports; it does not change the data. Set strict_spacing to TRUE
# once a handling rule is in place, so the script stops if a bad anchor
# interval ever reappears.

min_gap        <- merge_window   # anything shorter should already be merged
strict_spacing <- TRUE           # max_gap is set above, with merge_window

# 1. Exact duplicates and ordering
dat_adrc %>% count(id, time) %>% filter(n > 1) %>% nrow()          # want 0
dat_adrc %>% group_by(id) %>%
  summarise(wave_ordered = !is.unsorted(wave), .groups = "drop") %>%
  count(wave_ordered)                                               # want all TRUE

# 2. Every gap between consecutive visits
visit_gaps <- dat_adrc %>%
  arrange(id, time) %>%
  group_by(id) %>%
  mutate(gap_prev = time - lag(time),
         gap_next = lead(time) - time) %>%
  ungroup() %>%
  mutate(has_cog  = !is.na(vrmem) | !is.na(exec),
         has_ecog = !is.na(ecogr),
         has_cdr  = !is.na(cdr36),
         has_mri  = !is.na(unsig_fsc_st))

visit_gaps %>%
  summarise(gaps         = sum(!is.na(gap_prev)),
            short_gaps   = sum(gap_prev < min_gap, na.rm = TRUE),
            people_short = n_distinct(id[which(gap_prev < min_gap)]),
            long_gaps    = sum(gap_prev > max_gap, na.rm = TRUE),
            people_long  = n_distinct(id[which(gap_prev > max_gap)]))

# 3. What is on the rows either side of a short gap? If one row of each pair
#    holds only part of an assessment, the pair is one visit entered twice.
short_rows <- visit_gaps %>%
  filter((!is.na(gap_prev) & gap_prev < min_gap) |
           (!is.na(gap_next) & gap_next < min_gap)) %>%
  select(id, wave, time, gap_prev, has_cog, has_ecog, has_cdr, has_mri,
         T0, T1, T2, T3)
print(short_rows, n = 60)

short_rows %>% count(has_cog, has_ecog, has_cdr, has_mri, sort = TRUE)

# 4. The intervals that define the design
anchor_gaps <- dat_adrc %>%
  filter(!is.na(T3)) %>%
  group_by(id) %>%
  summarise(scan_to_T1 = -first(T1[T0 == 0]),
            T1_to_T2   =  first(T1[T2 == 0]),
            T2_to_T3   =  first(T2[T3 == 0]), .groups = "drop")

bad_anchor <- anchor_gaps %>%
  filter(if_any(-id, \(x) x < min_gap | x > max_gap))

anchor_gaps %>%
  summarise(across(-id, list(short = \(x) sum(x < min_gap),
                             long  = \(x) sum(x > max_gap))))
nrow(bad_anchor)            # people with at least one suspect anchor interval
print(bad_anchor, n = 60)

if (nrow(bad_anchor) > 0) {
  msg <- sprintf("%d participants have an anchor interval under %.1f or over %.1f years.",
                 nrow(bad_anchor), min_gap, max_gap)
  if (strict_spacing) stop(msg) else warning(msg)
}

# Interval descriptives for Table 1 (answers the timing comments)
dat_adrc %>% filter(!is.na(T3)) %>% group_by(id) %>%
  summarise(mri_to_T1 = -first(T1[T0 == 0]),
            T1_to_T2  =  first(T1[T2 == 0]),
            T2_to_T3  =  first(T2[T3 == 0]),
            mri_to_T3 = -first(T3[T0 == 0]), .groups = "drop") %>%
  summarise(across(everything(), list(med = \(x) median(x, na.rm = TRUE),
                                      q25 = \(x) quantile(x, .25, na.rm = TRUE),
                                      q75 = \(x) quantile(x, .75, na.rm = TRUE))))

## Standardisation -------------------------------------------------------------

bl_senas <- dat_adrc %>%
  group_by(id) %>% filter(row_number() == which(!is.na(vrmem))[1]) %>% ungroup() %>%
  summarise(across(c(vrmem, sem, exec), list(m = mean_, sd = sd_)))

dat_adrc <- dat_adrc %>%
  mutate(vrmem_st = (vrmem - bl_senas$vrmem_m) / bl_senas$vrmem_sd,
         exec_st  = (exec  - bl_senas$exec_m)  / bl_senas$exec_sd,
         sem_st   = (sem   - bl_senas$sem_m)   / bl_senas$sem_sd)

bl_us <- dat_adrc %>% filter(T0 == 0) %>%
  summarise(m = mean_(unsig_fsc_st), sd = sd_(unsig_fsc_st))

dat_adrc <- dat_adrc %>%
  mutate(unionsignature_st = (unsig_fsc_st - bl_us$m) / bl_us$sd,
         obs_vrmem = !is.na(vrmem_st), obs_exec = !is.na(exec_st),
         obs_sem   = !is.na(sem_st),   obs_us   = !is.na(unionsignature_st),
         obs_ecog  = !is.na(ecogr),    cdr_obs  = !is.na(cdr36) & !is.na(T3))

saveRDS(dat_adrc, "Data/dat_adrc.Rds")


# PART 2: Stage one measurement model ------------------------------------------
# Per-response subset() so each outcome uses its own available visits rather
# than the intersection of all six -- the intersection was costing ~90% of the
# rows (360 of 5,859, across 221 people). Union signature is intercept-only:
# 56% of participants have a single scan, so a random slope there would be
# estimated from the prior and from the |p| correlation with the other
# outcomes, letting cognitive and CDR trajectories inform the exposure.

allint_int_mod <- brm(
  bf(vrmem_st | subset(obs_vrmem) ~ age70 + edu12 + female + race + e4 + T1 + (1 + T1 | p | id)) +
    bf(exec_st  | subset(obs_exec)  ~ age70 + edu12 + female + race + e4 + T1 + (1 + T1 | p | id)) +
    bf(sem_st   | subset(obs_sem)   ~ age70 + edu12 + female + race + e4 + T1 + (1 + T1 | p | id)) +
    bf(unionsignature_st | subset(obs_us) ~ age70 + edu12 + female + race + e4 + T0 + (1 | p | id)) +
    bf(ecogr | cens(ecogr_cens) + subset(obs_ecog) ~ age70 + edu12 + female + race + e4 + T2 + (1 + T2 | p | id)) +
    bf(cdr36 | trials(cdr36_tr) + subset(cdr_obs) ~ age70 + edu12 + female + race + e4 + T3 + (1 + T3 | p | id),
       family = beta_binomial()) +
    set_rescor(FALSE),
  data = dat_adrc,
  init = 0, chains = 4, cores = 4, iter = 8000,
  backend = "cmdstanr",
  file = "Analysis/allint_int_mod5", file_refit = "never")

allint_int_mod

# Sample actually used, and confirmation it is not an intersection
n_distinct(allint_int_mod$data$id); nrow(allint_int_mod$data)
allint_int_mod$data %>%
  summarise(across(c(vrmem_st, exec_st, sem_st, unionsignature_st, ecogr, cdr36),
                   ~ sum(!is.na(.x))))
allint_int_mod$data %>% count(id, name = "visits") %>% count(visits)

walk(c("vrmemst", "execst", "semst", "unionsignaturest", "cdr36"),
     ~ print(pp_check(allint_int_mod, ndraws = 200, resp = .x)))
# pp_check on a censored response errors in brms; skip ecogr


# PART 3: Extract person-level intercepts --------------------------------------
# With covariates in stage one, a person's expected level at their anchor is
# b_Intercept + X_i*beta + r_i, not r_i alone. Extracting r_i would give the
# residual from the demographic prediction, and the demographic paths in stage
# two would collapse toward zero.

used_ids <- allint_int_mod$data %>%
  filter(obs_vrmem | obs_exec | obs_sem | obs_us | obs_ecog | cdr_obs) %>%
  distinct(id) %>% pull(id)

anchor <- allint_int_mod$data %>%
  filter(id %in% used_ids) %>%
  distinct(id, .keep_all = TRUE) %>%
  select(id, age70, edu12, female, race, e4) %>%
  arrange(id)

X <- model.matrix(~ age70 + edu12 + female + race + e4, data = anchor)
colnames(X)[1] <- "Intercept"

draws <- as_draws_df(allint_int_mod)

person_intercepts <- function(resp, ids = anchor$id) {
  rcols <- grep(sprintf("^r_id__%s\\[.*,Intercept\\]$", resp), names(draws), value = TRUE)
  rid   <- as.numeric(sub("^.*\\[(\\-?[0-9.]+),Intercept\\]$", "\\1", rcols))
  r     <- as.matrix(draws[, rcols])[, match(ids, rid), drop = FALSE]
  bcols <- paste0("b_", resp, "_", colnames(X))
  stopifnot(all(bcols %in% names(draws)))
  fixed <- as.matrix(draws[, bcols]) %*% t(X)      # draws x persons
  out <- r + fixed
  colnames(out) <- ids
  out
}

VRMEM_int <- person_intercepts("vrmemst")
EXEC_int  <- person_intercepts("execst")
SEM_int   <- person_intercepts("semst")
US_int    <- person_intercepts("unionsignaturest")
ECOG_int  <- person_intercepts("ecogr")
CDR_int   <- person_intercepts("cdr36")

VMEF_int  <- (VRMEM_int + EXEC_int) / 2
COG_int   <- (VRMEM_int + EXEC_int + SEM_int) / 3

stopifnot(!anyNA(colMeans(US_int)), !anyNA(colMeans(VMEF_int)))


# PART 4: Plausible-value datasets ---------------------------------------------
# t0_vals uses the STANDARDISED scores so the T0 composite is the equally
# weighted average of vrmem_st and exec_st, matching VMEFIntT1.

t0_vals <- dat_adrc %>%
  filter(T0 == 0, id %in% anchor$id) %>%
  distinct(id, .keep_all = TRUE) %>%
  transmute(id,
            VMEFT0 = rowMeans(cbind(vrmem_st, exec_st), na.rm = FALSE),
            ECogT0 = ecogr,
            CDRT0  = cdr36)

persons <- anchor %>% left_join(t0_vals, by = "id")

# One monotone map built from the posterior means, applied to every draw.
# Re-ranking within each draw forces an identical marginal distribution on all
# 100 datasets and discards level and scale uncertainty.
fixed_blom <- function(reference) {
  ref <- sort(reference[is.finite(reference)]); n <- length(ref)
  eps <- 0.5 / (n + 0.25)
  function(v) {
    p <- (findInterval(v, ref) - 0.375) / (n + 0.25)
    qnorm(pmin(pmax(p, eps), 1 - eps))
  }
}

map_US   <- fixed_blom(colMeans(US_int))
map_VMEF <- fixed_blom(colMeans(VMEF_int))
map_ECOG <- fixed_blom(colMeans(ECOG_int))
map_CDR  <- fixed_blom(colMeans(CDR_int))
# T0 moderators stay observed, not modelled: one map each, from the data
map_VMEFT0 <- fixed_blom(persons$VMEFT0)
map_ECogT0 <- fixed_blom(persons$ECogT0)
map_CDRT0  <- fixed_blom(persons$CDRT0)

persons <- persons %>%
  mutate(VMEFT0blom = map_VMEFT0(VMEFT0),
         ECogT0blom = map_ECogT0(ECogT0),
         CDRT0blom  = map_CDRT0(CDRT0))

# Long frame: one row per visit, with a flag marking the single row per person
# that the person-level sub-models use. Without this the join replicates
# person-level values ~9x and their standard errors shrink by ~3x.
long_base <- dat_adrc %>%
  filter(id %in% anchor$id) %>%
  select(id, time, T0, T1, T2, T3, cdr36, cdr36_tr, cdr_obs,
         age70, edu12, female, race, e4, dxmri1) %>%
  left_join(persons %>% select(id, VMEFT0blom, ECogT0blom, CDRT0blom),
            by = "id") %>%
  arrange(id, time) %>%
  mutate(is_prow = !duplicated(id))

set.seed(90210)
ran_draws <- sample(seq_len(nrow(ECOG_int)), n_draws)

df_list <- map(ran_draws, function(d) {
  pv <- tibble(id            = anchor$id,
               USIntT0blom   = map_US(US_int[d, ]),
               VMEFIntT1blom = map_VMEF(VMEF_int[d, ]),
               ECogIntT2blom = map_ECOG(ECOG_int[d, ]),
               CDRIntT3blom  = map_CDR(CDR_int[d, ]))
  long_base %>% left_join(pv, by = "id")
})

df_list[[1]] %>% filter(is_prow) %>% summarise(rows = n(), people = n_distinct(id))

# Does the fixed map preserve across-draw uncertainty?
across_sd <- map_dfc(df_list, ~ .x$USIntT0blom[.x$is_prow]) %>% apply(1, sd)
summary(across_sd); summary(apply(US_int, 2, sd))

# Missingness on the T0 variables decides whether splitting into A and B is
# necessary. ECogT0blom ~43% is why it is.
persons %>% summarise(across(c(VMEFT0blom, ECogT0blom, CDRT0blom),
                             ~ mean(is.na(.x))))


# PART 4a: Selection weights ---------------------------------------------------
# Adds wA, wB and the subset flags to df_list. Re-source after any df_list
# rebuild, since it modifies df_list in place.

source("src/selection-weights.R")


# PART 5: Models A and B -------------------------------------------------------
# mi() is not used: the extracted intercepts are complete for everyone in the
# model, and the T0 variables are observed covariates/moderators rather than
# quantities to impute. Dropping it removes the idx bookkeeping and makes
# sample_prior = "only" usable.
#
# NOTE for the Methods: with set_rescor(FALSE) and no mi() links, fitting the
# three equations jointly is statistically equivalent to fitting them
# separately. What joint fitting provides is aligned posterior draws across
# equations, which the counterfactual simulation needs.
#
# Model A drops ECogT0blom as a MODERATOR but keeps ECogIntT2blom as a
# MEDIATOR -- the mediator exists for everyone, only the baseline moderator is
# scarce.

med_mod_A <-
  bf(VMEFIntT1blom | subset(is_prow_A) + weights(wA) ~
       USIntT0blom * VMEFT0blom + age70 + edu12 + female + race + e4) +
  bf(ECogIntT2blom | subset(is_prow_A) + weights(wA) ~
       USIntT0blom * VMEFT0blom + VMEFIntT1blom +
       age70 + edu12 + female + race + e4) +
  bf(cdr36 | trials(cdr36_tr) + subset(cdr_obs_A) + weights(wA) ~
       CDRT0blom + USIntT0blom * VMEFT0blom +
       VMEFIntT1blom + ECogIntT2blom +
       T3 + age70 + edu12 + female + race + e4 + (1 + T3 | id),
     family = beta_binomial()) +
  set_rescor(FALSE)

med_mod_B <-
  bf(VMEFIntT1blom | subset(is_prow_B) + weights(wB) ~
       USIntT0blom * (ECogT0blom + VMEFT0blom) +
       age70 + edu12 + female + race + e4) +
  bf(ECogIntT2blom | subset(is_prow_B) + weights(wB) ~
       USIntT0blom * (ECogT0blom + VMEFT0blom) + VMEFIntT1blom +
       age70 + edu12 + female + race + e4) +
  bf(cdr36 | trials(cdr36_tr) + subset(cdr_obs_B) + weights(wB) ~
       CDRT0blom + USIntT0blom * (ECogT0blom + VMEFT0blom) +
       VMEFIntT1blom + ECogIntT2blom +
       T3 + age70 + edu12 + female + race + e4 + (1 + T3 | id),
     family = beta_binomial()) +
  set_rescor(FALSE)


# PART 6: Priors ---------------------------------------------------------------
# Per-year scales are set so each contributes roughly 0.5 on the logit scale
# given that predictor's SD (age ~6.9 years, education ~4.4).
# is_logit tests "cdr36" -- it previously tested "cdr01", so every logit-scale
# branch was unreachable and those coefficients silently took 0.50.

gauss_resp     <- c("VMEFIntT1blom", "ECogIntT2blom")
per_unit_logit <- c(age70 = 0.07, edu12 = 0.12, T3 = 0.20)

make_b_prior <- function(coef, resp) {
  is_logit       <- resp == "cdr36"
  is_interaction <- grepl(":", coef, fixed = TRUE)
  scale <- dplyr::case_when(
    is_logit & coef %in% names(per_unit_logit) ~ per_unit_logit[coef],
    coef %in% c("age70", "edu12")              ~ 0.10,
    is_interaction &  is_logit                 ~ 0.50,
    is_interaction & !is_logit                 ~ 0.25,
    is_logit & coef == "CDRT0blom"             ~ 1.00,   # autoregressive
    TRUE                                       ~ 0.50)
  set_prior(sprintf("normal(0, %.2f)", unname(scale)),
            class = "b", coef = coef, resp = resp)
}

build_priors <- function(mod, dat) {
  b_rows <- get_prior(mod, data = dat) %>% filter(class == "b", coef != "")
  c(set_prior("normal(0, 0.5)",   class = "b", resp = gauss_resp),
    set_prior("normal(0, 0.5)",   class = "b", resp = "cdr36")) +
    do.call(rbind, Map(make_b_prior, b_rows$coef, b_rows$resp)) +
    c(set_prior("normal(0, 1)",     class = "Intercept", resp = gauss_resp),
      set_prior("exponential(1)",   class = "sigma",     resp = gauss_resp),
      # stage one put cdr36's intercept near -3.4 on the logit scale
      set_prior("normal(-3, 1.25)", class = "Intercept", resp = "cdr36"),
      # stage one estimated phi near 48
      set_prior("gamma(4, 0.1)",    class = "phi",       resp = "cdr36"),
      set_prior("exponential(1)",   class = "sd", coef = "Intercept",
                group = "id", resp = "cdr36"),
      set_prior("exponential(3)",   class = "sd", coef = "T3",
                group = "id", resp = "cdr36"),
      set_prior("lkj(2)",           class = "cor", group = "id"))
}

priors_A <- build_priors(med_mod_A, df_list[[1]])
priors_B <- build_priors(med_mod_B, df_list[[1]])

# zero rows = every coefficient matched a prior
walk2(list(med_mod_A, med_mod_B), list(priors_A, priors_B),
      ~ print(validate_prior(.y, .x, data = df_list[[1]]) %>%
                filter(class == "b", coef != "", prior == "")))


# PART 7: Prior predictive check -----------------------------------------------
# Runnable because mi() is gone. Simulated CDR-SB (cdr36/2) should cover the
# observed range without piling up at both ends.

prior_only <- brm(med_mod_B, data = df_list[[1]], prior = priors_B,
                  sample_prior = "only", chains = 2, cores = 2, iter = 1000,
                  backend = "cmdstanr", seed = 10101)

yrep <- posterior_predict(prior_only, resp = "cdr36", ndraws = 500) / 2
quantile(yrep, c(.01, .05, .25, .5, .75, .95, .99), na.rm = TRUE)
mean(yrep > 12, na.rm = TRUE)     # aim well under 0.10
pp_check(prior_only, resp = "ECogIntT2blom", ndraws = 200)


# PART 8: Fit and diagnostics --------------------------------------------------

fit_A1 <- brm(med_mod_A, data = df_list[[1]], prior = priors_A,
              chains = 4, cores = 4, iter = 4000, seed = 10101,
              control = list(adapt_delta = .95, max_treedepth = 12),
              backend = "cmdstanr",
              file = "Analysis/med_A_1", file_refit = "never")

fit_B1 <- brm(med_mod_B, data = df_list[[1]], prior = priors_B,
              chains = 4, cores = 4, iter = 4000, seed = 10101,
              control = list(adapt_delta = .95, max_treedepth = 12),
              backend = "cmdstanr",
              file = "Analysis/med_B_1", file_refit = "never")

# COMPARABILITY CHECK -- run before committing to the full fits.
# These paths appear in both models and should agree closely if weighting to a
# common target is working. If they diverge, the two samples are estimating
# different things and the A-vs-B reserve contrast does not hold.
shared <- c("b_VMEFIntT1blom_USIntT0blom", "b_cdr36_USIntT0blom",
            "b_cdr36_VMEFIntT1blom", "b_cdr36_ECogIntT2blom")

bind_rows(
  as_draws_df(fit_A1) %>% summarise_draws() %>% mutate(model = "A"),
  as_draws_df(fit_B1) %>% summarise_draws() %>% mutate(model = "B")
) %>% filter(variable %in% shared) %>%
  select(model, variable, mean, sd, q5, q95) %>% arrange(variable, model)

med_A <- brm_multiple(med_mod_A, data = df_list, prior = priors_A,
                      chains = 4, cores = 4, iter = 4000, thin = 10,
                      seed = 10101, backend = "cmdstanr",
                      control = list(adapt_delta = .95, max_treedepth = 12),
                      file = "Analysis/med_A", file_refit = "never")

med_B <- brm_multiple(med_mod_B, data = df_list, prior = priors_B,
                      chains = 4, cores = 4, iter = 4000, thin = 10,
                      seed = 10101, backend = "cmdstanr",
                      control = list(adapt_delta = .95, max_treedepth = 12),
                      file = "Analysis/med_B", file_refit = "never")

# summary()'s Rhat pools chains fit to DIFFERENT datasets and is expected to be
# inflated; $rhats holds the per-dataset diagnostic.
rh_A <- rhat_by_dataset(med_A); rh_B <- rhat_by_dataset(med_B)
max(rh_A, na.rm = TRUE); mean(rh_A > 1.01, na.rm = TRUE)
max(rh_B, na.rm = TRUE); mean(rh_B > 1.01, na.rm = TRUE)
which(rh_B > 1.01, arr.ind = TRUE)
nuts_params(med_B) %>% filter(Parameter == "divergent__") %>%
  summarise(divergent = sum(Value))

# thin = 10 means iteration counts overstate precision; report ESS
summarise_draws(as_draws_df(med_B), "rhat", "ess_bulk", "ess_tail") %>%
  filter(ess_bulk < 400 | ess_tail < 400)

walk(c("cdr36", "VMEFIntT1blom", "ECogIntT2blom"),
     ~ print(pp_check(med_B, ndraws = 200, resp = .x)))

saveRDS(med_B$data, "Analysis/analysis_sample_data.Rds")
saveRDS(df_list[[1]], "Analysis/full_data_first_imputation.Rds")

# Is n_draws = 100 enough? Pool the first 50 and compare posterior SDs.
# fit50 <- brm_multiple(med_mod_B, data = df_list[1:50], prior = priors_B,
#                       chains = 4, cores = 4, iter = 4000, thin = 10,
#                       seed = 10101, backend = "cmdstanr")
# bind_rows(summarise_draws(as_draws_df(fit50), "sd") %>% mutate(k = 50),
#           summarise_draws(as_draws_df(med_B), "sd") %>% mutate(k = 100)) %>%
#   pivot_wider(names_from = k, values_from = sd, names_prefix = "k")


# PART 9: Reference profiles at levels of brain health -------------------------
# W_ref must carry:
#   - every covariate in the model
#   - VMEFT0blom_nat and ECogT0blom_nat (CR/FR are added to these). Keep
#     ECogT0blom_nat even for Model A: causal_mediation_summary() requires it.
#   - cdr36_tr, needed by a binomial-family posterior_epred
#   - the weights columns and the subset() flags, which brms validates in
#     newdata even though neither affects predictions
#   - id = NA, with re_formula = NA, to marginalise random effects
#
# There are no diagnosis-based profiles. Diagnosis is partly an OUTCOME of
# reserve: MCI is diagnosed from cognitive impairment, which depends on brain
# health AND on how well reserve buffers it. Profiles defined by diagnosis
# would condition on something reserve helped produce (the typical person
# with MCI already has below-average reserve). These are defined by brain
# health instead.
#
# Each profile is a person with:
#   - Union Signature at the MEAN observed in one diagnostic group (CN, MCI,
#     dementia), so the levels span the range of brain health the groups
#     represent, but nothing else about the profile is set by diagnosis;
#   - demographics TYPICAL FOR THAT BRAIN HEALTH: age and education are their
#     expected values given the Union Signature; sex and APOE e4 are the
#     expected proportions given the Union Signature (they enter every
#     equation linearly as 0/1 numerics, so a proportion gives the linear
#     predictor of the average person); race, which has to be a single
#     category, is the most common one among people within 0.5 SD of the
#     level;
#   - AVERAGE reserve at that brain level: baseline cognition, ECog and CDR
#     set to the values expected given brain health and demographics (and,
#     for ECog and CDR, cognition). CR = 0 and FR = 0 then really mean
#     "doing as well as this brain predicts".
# Expected values come from weighted regressions in each model's own sample,
# averaged over the plausible-value datasets (USIntT0blom differs by dataset).
#
# Baseline CDR is held at its expected value in every reserve cell: reserve
# contrasts compare people with the same baseline clinical severity. That is
# a conservative choice and should be stated in the Methods.

`%||%` <- function(a, b) if (is.null(a)) b else a

lm_pooled <- function(formula, flag, wcol) {
  map(df_list, \(d) {
    dd <- d %>% filter(.data[[flag]]) %>% mutate(.w = .data[[wcol]])
    lm(formula, data = dd, weights = .w)
  })
}
glm_pooled <- function(formula, flag, wcol) {
  map(df_list, \(d) {
    dd <- d %>% filter(.data[[flag]]) %>% mutate(.w = .data[[wcol]])
    glm(formula, family = quasibinomial(), data = dd, weights = .w)
  })
}
pred_pooled <- function(fits, nd)
  mean(map_dbl(fits, \(f) unname(predict(f, newdata = nd, type = "response"))))

## Brain-health levels: mean Union Signature by diagnostic group ---------------
# Averaged over the plausible-value datasets; everyone with person-level
# values. Diagnosis is used ONLY to pick these three Union Signature values.
# a1 = level - 1 (1 SD thinner).
us_lv <- map_dfr(df_list, \(d) d %>%
                   filter(is_prow, !is.na(dxmri1)) %>%
                   group_by(dxmri1) %>%
                   summarise(us = mean(USIntT0blom), .groups = "drop")) %>%
  group_by(dxmri1) %>%
  summarise(us = mean(us), .groups = "drop") %>%
  arrange(dxmri1)
us_levels <- setNames(us_lv$us,
                      c(Normal = "CN", MCI = "MCI", Dementia = "Dementia")[as.character(us_lv$dxmri1)])
us_levels

## Demographics typical for each level of brain health -------------------------
fit_age_exp <- lm_pooled(age70 ~ USIntT0blom, "is_prow_A", "wA")
fit_edu_exp <- lm_pooled(edu12 ~ USIntT0blom, "is_prow_A", "wA")
fit_fem_exp <- glm_pooled(female ~ USIntT0blom, "is_prow_A", "wA")
fit_e4_exp  <- glm_pooled(e4 ~ USIntT0blom,     "is_prow_A", "wA")

modal <- function(x) { x <- x[!is.na(x)]; names(sort(table(x), decreasing = TRUE))[1] }

modal_race_near <- function(lvl, width = 0.5) {
  d <- df_list[[1]] %>% filter(is_prow_A, abs(USIntT0blom - lvl) < width)
  if (nrow(d) == 0) d <- df_list[[1]] %>% filter(is_prow_A)
  modal(d$race)
}

covs <- "age70 + edu12 + female + race + e4"
fit_vmef_exp <- lm_pooled(as.formula(paste("VMEFT0blom ~ USIntT0blom +", covs)),
                          "is_prow_A", "wA")
fit_ecog_exp <- lm_pooled(as.formula(paste("ECogT0blom ~ VMEFT0blom + USIntT0blom +", covs)),
                          "is_prow_B", "wB")
fit_cdr_exp  <- lm_pooled(as.formula(paste("CDRT0blom ~ VMEFT0blom + USIntT0blom +", covs)),
                          "is_prow_A", "wA")

## Beta: slope of baseline ECog on baseline cognition (Model B) ----------------
# Functional reserve is ECog relative to what brain, demographics AND
# cognition predict. Raising cognitive reserve by k therefore raises the ECog
# that counts as average functional reserve by beta * k. Passed to
# causal_mediation_summary() as fr_on_cr for Model B (see helper.R). Model A
# has no baseline ECog term, so it does not need it.
beta_tbl <- tibble(beta  = map_dbl(fit_ecog_exp, \(f) coef(f)[["VMEFT0blom"]]),
                   fr_sd = map_dbl(fit_ecog_exp, sigma))
beta_B <- mean(beta_tbl$beta)
summary(beta_tbl)
saveRDS(beta_tbl, "Analysis/beta_B.Rds")

## The profiles ----------------------------------------------------------------
us_profiles <- map_dfr(us_levels, \(lvl) {
  nd <- tibble(USIntT0blom = lvl)
  nd$age70  <- pred_pooled(fit_age_exp, nd)
  nd$edu12  <- pred_pooled(fit_edu_exp, nd)
  nd$female <- pred_pooled(fit_fem_exp, nd)
  nd$e4     <- pred_pooled(fit_e4_exp,  nd)
  nd$race   <- modal_race_near(lvl)
  nd$VMEFT0blom <- pred_pooled(fit_vmef_exp, nd)
  nd$ECogT0blom <- pred_pooled(fit_ecog_exp, nd)
  nd$CDRT0blom  <- pred_pooled(fit_cdr_exp,  nd)
  nd
}, .id = "Level")
us_profiles

# `profiles` and `extra` let the sensitivity scripts reuse this with their
# own baseline ECog and their own weight / subset columns.
make_ref_us <- function(level, profiles = us_profiles, extra = NULL) {
  r <- profiles %>% filter(Level == level)
  W <- data.frame(age70 = r$age70, edu12 = r$edu12, female = r$female,
                  race = r$race, e4 = r$e4,
                  VMEFT0blom_nat = r$VMEFT0blom,
                  ECogT0blom_nat = r$ECogT0blom,
                  CDRT0blom      = r$CDRT0blom,
                  cdr36_tr = 36L, wA = 1, wB = 1,
                  is_prow_A = TRUE, is_prow_B = TRUE,
                  cdr_obs_A = TRUE, cdr_obs_B = TRUE,
                  id = NA)
  if (!is.null(extra)) W <- cbind(W, as.data.frame(extra))
  list(W = W, a0 = r$USIntT0blom, a1 = r$USIntT0blom - 1)
}
us_refs <- map(set_names(names(us_levels)), make_ref_us)

## Support and extrapolation check ---------------------------------------------
# People near each brain level, and whether every reserve cell (including the
# corrected "both" cells) and the exposure contrast fall inside the observed
# range of that variable. A cell outside the range is an extrapolation.
d1 <- df_list[[1]]
rng <- function(x) range(x, na.rm = TRUE)
r_us   <- rng(d1$USIntT0blom[d1$is_prow_A])
r_vmef <- rng(d1$VMEFT0blom[d1$is_prow_A])
r_ecog <- rng(d1$ECogT0blom[d1$is_prow_B])
r_cdr  <- rng(d1$CDRT0blom[d1$is_prow_A])
out_of <- function(x, r) x < r[1] | x > r[2]

us_check <- us_profiles %>%
  transmute(
    Level,
    near_A   = map_int(USIntT0blom, \(l) sum(abs(d1$USIntT0blom[d1$is_prow_A] - l) < 0.5)),
    near_B   = map_int(USIntT0blom, \(l) sum(abs(d1$USIntT0blom[d1$is_prow_B] - l) < 0.5)),
    a1_out   = out_of(USIntT0blom - 1, r_us),
    CR_out   = out_of(VMEFT0blom - 1, r_vmef) | out_of(VMEFT0blom + 1, r_vmef),
    FR_out   = out_of(ECogT0blom - 1, r_ecog) | out_of(ECogT0blom + 1, r_ecog),
    CRB_out  = out_of(ECogT0blom - beta_B, r_ecog) | out_of(ECogT0blom + beta_B, r_ecog),
    both_out = out_of(ECogT0blom - beta_B - 1, r_ecog) | out_of(ECogT0blom + beta_B + 1, r_ecog),
    CDR_out  = out_of(CDRT0blom, r_cdr))
us_check   # want all *_out FALSE; near_* = people within 0.5 SD of the level


# PART 10: Counterfactual mediation --------------------------------------------
# causal_mediation_summary() in src/helper.R computes every effect draw by
# draw: for each posterior draw, mediators are simulated and the outcome
# evaluated using that same draw's parameters, so intervals carry uncertainty
# from all three equations.
#
# One set of posterior draw ids is shared across all reference profiles for a
# given model (ids_A, ids_B). That is what makes the level contrasts below
# (MCI-level minus CN-level brain, etc.) valid: they subtract matched draws.
#
# Path-specific effects now come from a sequential decomposition that sums
# exactly to TE; see the header of helper.R for the definitions.
#
# Model B's reserve cells use fr_on_cr = beta_B (PART 9): a cognitive
# reserve shift moves baseline ECog by beta, so "high CR" is not "high CR
# with low FR", and the "both" cell is high on both. Cells with CR = 0 (all
# the functional-reserve contrasts) are unchanged. Model A has no baseline
# ECog term and keeps fr_on_cr = 0.
#
# Caching: cached_run() loads a saved summary only if it was computed with
# the same fr_on_cr; otherwise it recomputes and overwrites. Summaries saved
# before this change carry no fr_on_cr and count as 0, so Model A's are
# reused and Model B's are recomputed. It does NOT detect a refitted model:
# after refitting med_A or med_B, still delete Analysis/sum_*.Rds,
# Analysis/med_summary_*.Rds and Analysis/model_digests.Rds.

CRFR_B <- expand.grid(CR = c(-1, 0, 1), FR = c(-1, 0, 1))
CRFR_A <- expand.grid(CR = c(-1, 0, 1), FR = 0)   # no ECogT0blom term in A

set.seed(2026)
ids_A <- sample(ndraws(med_A), 1000)
ids_B <- sample(ndraws(med_B), 1000)

run_med <- function(fit, ref, crfr, label, ids, fr_on_cr = 0) {
  out <- causal_mediation_summary(
    brms_model      = fit,
    W_ref           = ref$W,
    a0              = ref$a0,
    a1              = ref$a1,
    CRFR            = crfr,
    draw_ids        = ids,
    n_mc            = 500,
    y               = "cdr36",
    trials          = 36,
    scaling_fct     = 0.5,
    mediator_levels = c(-1, 1),
    fr_on_cr        = fr_on_cr,
    seed            = 2026)
  saveRDS(out, sprintf("Analysis/med_summary_%s.Rds", label))
  out
}

cached_run <- function(fit, ref, crfr, label, ids, fr_on_cr = 0) {
  f <- sprintf("Analysis/sum_%s.Rds", label)
  if (file.exists(f)) {
    out <- readRDS(f)
    if (isTRUE(all.equal(out$fr_on_cr %||% 0, fr_on_cr))) return(out)
    message(label, ": saved summary used fr_on_cr = ", out$fr_on_cr %||% 0,
            ", now ", round(fr_on_cr, 3), "; recomputing")
  }
  out <- run_med(fit, ref, crfr, label, ids, fr_on_cr = fr_on_cr)
  saveRDS(out, f)
  out
}

# Contrasts between two summaries or two cells, taken on matched draws
stage_contrast <- function(s_hi, s_lo, cell = "CR0_FR0", effect = "TE") {
  (s_hi$effect_draws[[cell]][[effect]] -
     s_lo$effect_draws[[cell]][[effect]]) %>% quantile(c(.025, .5, .975))
}
reserve_contrast <- function(s, hi, lo, effect = "NIE") {
  (s$effect_draws[[hi]][[effect]] -
     s$effect_draws[[lo]][[effect]]) %>% quantile(c(.025, .5, .975))
}

# Both models at the three brain-health profiles
sum_A_us <- imap(us_refs, \(r, nm) cached_run(med_A, r, CRFR_A, paste0("A_us_", nm), ids_A))
sum_B_us <- imap(us_refs, \(r, nm) cached_run(med_B, r, CRFR_B, paste0("B_us_", nm), ids_B,
                                              fr_on_cr = beta_B))

path_effects <- c("TE", "NDE", "NIE", "NIE_M2", "NIE_M1", "NIE_M1M2")

# Pathways at average reserve, by level of brain health
us_paths <- function(sl) {
  imap_dfr(sl, \(s, nm) s$med_results %>%
             filter(CR == 0, FR == 0, Effect %in% path_effects) %>%
             mutate(Level = nm)) %>%
    select(Level, Effect, Median, Low95, Hi95)
}
us_paths(sum_A_us)
us_paths(sum_B_us)

# Does the effect of further thinning grow as brain health falls?
stage_contrast(sum_A_us$MCI, sum_A_us$CN)
stage_contrast(sum_A_us$Dementia, sum_A_us$MCI)

# Reserve contrasts (high minus low) at each level of brain health, with the
# posterior probability of protection (difference below zero)
us_reserve <- function(sl, hi, lo, effects = path_effects) {
  imap_dfr(sl, \(s, nm) map_dfr(effects, \(e) {
    d <- s$effect_draws[[hi]][[e]] - s$effect_draws[[lo]][[e]]
    tibble(Level = nm, Effect = e, Median = median(d),
           Low95 = unname(quantile(d, .025)), Hi95 = unname(quantile(d, .975)),
           P_protect = mean(d < 0))
  }))
}
us_res <- list(
  CR_A    = us_reserve(sum_A_us, "CR1_FR0", "CR-1_FR0"),
  CR_B    = us_reserve(sum_B_us, "CR1_FR0", "CR-1_FR0"),
  FR_B    = us_reserve(sum_B_us, "CR0_FR1", "CR0_FR-1"),
  Both_B  = us_reserve(sum_B_us, "CR1_FR1", "CR-1_FR-1"))
us_res
saveRDS(list(profiles = us_profiles, check = us_check, beta = beta_tbl,
             reserve = us_res), "Analysis/us_profile_results.Rds")


# PART 11: Figures and tables --------------------------------------------------
# Effect names from the revised helper: TE, CDE_lo, CDE_hi, NDE, NIE,
# PropMedNIE, NIE_M1, NIE_M2, NIE_M1M2, YxM1, YxM2, M1xM2.

# Ref = level of brain health (mean Union Signature of each diagnostic group)
med_grid <- imap_dfr(sum_B_us, \(s, nm) s$med_results %>% mutate(Ref = nm)) %>%
  mutate(Ref    = fct_relevel(Ref, "CN", "MCI", "Dementia"),
         Effect = fct_inorder(Effect),
         FR     = factor(FR))

med_grid %>%
  filter(!Effect %in% c("YxM1", "YxM2", "M1xM2",
                        "CDE_lo", "CDE_hi", "PropMedNIE")) %>%
  ggplot(aes(x = CR, y = Median, colour = FR, group = FR)) +
  geom_point() + geom_line() +
  facet_grid(Ref ~ Effect, scales = "free_y") +
  theme_bw() + theme(legend.position = "bottom")

# Main table: average reserve, three levels of brain health
med_grid %>%
  filter(CR == 0, FR == 0) %>%
  select(Ref, Effect, Median, Low95, Hi95) %>%
  pivot_wider(names_from = Ref, values_from = c(Median, Low95, Hi95))

# Cognitive-reserve results from Model A, for comparison with the same cells
imap_dfr(sum_A_us, \(s, nm) s$med_results %>% mutate(Ref = nm)) %>%
  filter(CR == 0) %>%
  select(Ref, Effect, Median, Low95, Hi95)

# Conditional effects. resp is "cdr36" (was "cdr01"); cdr36 / 2 = CDR-SB.
conditional_effects(
  med_B, effects = "USIntT0blom:VMEFIntT1blom", resp = "cdr36",
  conditions = data.frame(ECogIntT2blom = 0, e4 = 0, female = 0,
                          race = "White", edu12 = 0, age70 = 0),
  int_conditions = list(VMEFIntT1blom = setNames(c(-1, 0, 1),
                                                 c("-1 SD", "0 SD", "+1 SD")))
)[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x / 2)) %>%
  ggplot(aes(x = USIntT0blom, y = estimate__, fill = effect2__)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = effect2__), linewidth = 1.5) +
  theme_bw() +
  labs(x = "Cortical thickness signature @ T0", y = "CDR-SB @ T3") +
  scale_colour_brewer(name = "Cognition @ T1", palette = "Dark2") +
  scale_fill_brewer(name = "Cognition @ T1", palette = "Set2") +
  theme(legend.position = "bottom")

conditional_effects(
  med_B, effects = "USIntT0blom:ECogIntT2blom", resp = "cdr36",
  conditions = data.frame(VMEFIntT1blom = 0, e4 = 0, female = 0,
                          race = "White", edu12 = 0, age70 = 0),
  int_conditions = list(ECogIntT2blom = setNames(c(-1, 0, 1),
                                                 c("-1 SD", "0 SD", "+1 SD")))
)[[1]] %>%
  mutate(across(estimate__:upper__, \(x) x / 2)) %>%
  ggplot(aes(x = USIntT0blom, y = estimate__, fill = effect2__)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = .5) +
  geom_line(aes(colour = effect2__), linewidth = 1.5) +
  theme_bw() +
  labs(x = "Cortical thickness signature @ T0", y = "CDR-SB @ T3") +
  scale_colour_brewer(name = "Everyday function @ T2", palette = "Dark2") +
  scale_fill_brewer(name = "Everyday function @ T2", palette = "Set2") +
  theme(legend.position = "bottom")

# Sample description by diagnosis at the scan visit
med_B$data %>%
  filter(!duplicated(id)) %>%
  left_join(long_base %>% distinct(id, dxmri1), by = "id") %>%
  select(dxmri1, age70, edu12, female, race, e4,
         VMEFT0blom, ECogT0blom, CDRT0blom) %>%
  psych::describeBy(group = .$dxmri1)


# PART 12: Sensitivity: modelled baseline ECog ---------------------------------
# Extends the functional-reserve analysis beyond the people with an
# observed ECog at the scan visit, using each person's stage-one ECog
# trajectory evaluated at the scan instead. Needs everything above in memory.

source("src/sensitivity-extended-ecog.R")


# PART 13: Sensitivity: Model B without baseline ECog at the ceiling -----------
# Tests whether the functional-reserve result (more of atrophy's effect is
# direct at higher baseline function) is driven by people the ECog cannot
# measure well because they start at its ceiling.

source("src/sensitivity-ecog-ceiling.R", echo = TRUE, max.deparse.length = Inf)


# PART 14: Sensitivity: Model A with imputed baseline ECog ---------------------
# In Model A, cognition at T1 and CDR-SB at T3 are adjusted for their baseline
# values, but ECog at T2 is not, so it is a level rather than change since the
# scan. This imputes baseline ECog within each plausible-value dataset and
# refits Model A with it as a covariate, to see whether the everyday-function
# path and the cognitive-reserve results hold.

source("src/sensitivity-imputed-ecog.R", echo = TRUE, max.deparse.length = Inf)


# PART 15: Sensitivity: reserve held fixed along the exposure ------------------
# The primary counterfactual makes the cortex thinner while holding baseline
# cognition, ECog and CDR fixed, which gives the thinner-cortex person higher
# reserve. This version moves the baselines with the cortex, so reserve stays
# fixed, and adds the path through baseline status to the decomposition.

source("src/sensitivity-baseline-shift.R", echo = TRUE, max.deparse.length = Inf)