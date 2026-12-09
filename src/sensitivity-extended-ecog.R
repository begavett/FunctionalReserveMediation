# ============================================================================
# src/sensitivity-extended-ecog.R
#
# Sensitivity analysis: Model B with baseline ECog taken from the stage-one
# measurement model instead of requiring an observed ECog at the scan visit.
#
# Sourced from functional-reserve-mediation.R at PART 12, after PART 10.
# Needs in memory: dat_adrc, draws, X, anchor, persons, target, sel_rhs,
#   check_bal, trim_w, ess, w_A, stage_in_B (from src/selection-weights.R),
#   fixed_blom, df_list, ran_draws, build_priors, run_med, cached_run,
#   CRFR_B, us_profiles, make_ref_us, pred_pooled, out_of, us_paths,
#   us_reserve, sum_B_us, beta_B, fit_B1, med_B (main script, PARTs 9-10)
#
# Weights follow Model B: two-step with stage when stage_in_B is TRUE (see
# src/selection-weights.R), one-step otherwise. Reserve cells follow Model B
# too: fr_on_cr = beta, estimated here on THIS model's (modelled) baseline
# ECog, so the cognitive-reserve rows of the B-versus-Bx comparison use the
# same cell definition in both models.
#
# After refitting Model B, changing its weights or changing the data, delete
# before rerunning: Analysis/med_Bx.rds, Analysis/med_Bx_1.rds,
# Analysis/sum_Bx_us_*.Rds, Analysis/med_summary_Bx_us_*.Rds,
# Analysis/bx_us_results.Rds. Both fits use
# file_refit = "never", so they would otherwise load the old fits.
#
# Why: about 40% of participants lack an observed ECog at the scan visit,
# mostly because the measure entered the protocol partway through. Many of
# them have ECog measured later. Stage one already estimates every person's ECog trajectory,
# so their level at the scan visit can be read off it -- the same way the
# exposure and mediators are already derived.
#
# Two design choices:
#
#  (1) The modelled value is used for EVERYONE in this analysis, including
#      people who do have an observed baseline ECog. Mixing observed values
#      for some people with modelled values for others would put two different
#      quantities in one variable.
#
#  (2) People with NO ECog at any visit are excluded. brms still gives them a
#      random effect, but it comes only from the |p| correlation with their
#      other outcomes -- no ECog data at all goes into it.
#
# For people whose ECog starts after the scan, the value is a projection
# backward along their modelled trajectory. Its uncertainty is carried into
# the plausible-value draws, so they count for less.
# ============================================================================


# ---- 1. Modelled ECog at the scan visit ----------------------------------
# Stage one: ecogr ~ covariates + T2 + (1 + T2 | p | id), with T2 = 0 at the
# second post-scan visit. At the scan visit, T2 = -(scan to T2 gap), so
#   level at scan = fixed(X) + r_int + (b_T2 + r_T2) * T2_at_scan

r_mat <- function(resp, term, ids) {
  cols <- grep(sprintf("^r_id__%s\\[.*,%s\\]$", resp, term),
               names(draws), value = TRUE)
  rid  <- as.numeric(sub(sprintf("^.*\\[(\\-?[0-9.]+),%s\\]$", term),
                         "\\1", cols))
  as.matrix(draws[, cols])[, match(ids, rid), drop = FALSE]
}

t2_at_scan <- dat_adrc %>%
  filter(T0 == 0, id %in% anchor$id) %>%
  distinct(id, .keep_all = TRUE) %>%
  select(id, T2_at_scan = T2)

t2 <- t2_at_scan$T2_at_scan[match(anchor$id, t2_at_scan$id)]

ecog_fixed <- as.matrix(draws[, paste0("b_ecogr_", colnames(X))]) %*% t(X)
ecog_r_int <- r_mat("ecogr", "Intercept", anchor$id)
ecog_slope <- draws$b_ecogr_T2 + r_mat("ecogr", "T2", anchor$id)

ECOG_T0_int <- ecog_fixed + ecog_r_int + sweep(ecog_slope, 2, t2, `*`)
colnames(ECOG_T0_int) <- anchor$id


# ---- 2. How far is each projection? --------------------------------------
# T0 at a person's earliest ECog = years from scan to first ECog.
#   <= 0  ECog observed at or before the scan: interpolation
#   >  0  ECog starts after the scan: backward projection by that many years

ecog_ok <- dat_adrc %>%
  filter(id %in% anchor$id, !is.na(ecogr), !is.na(T0)) %>%
  group_by(id) %>%
  summarise(first_ecog_rel_scan = min(T0), .groups = "drop")

ecog_ok %>%
  summarise(n                 = n(),
            at_or_before_scan = sum(first_ecog_rel_scan <= 0),
            projected         = sum(first_ecog_rel_scan > 0),
            proj_median_yrs   = median(first_ecog_rel_scan[first_ecog_rel_scan > 0]),
            proj_max_yrs      = max(first_ecog_rel_scan))

# Optional cap on projection distance. Inf keeps everyone with any ECog.
# Re-running with 3 is a cheap further check that long projections are not
# driving the result.
max_proj <- Inf
ecog_ok_ids <- ecog_ok %>% filter(first_ecog_rel_scan <= max_proj) %>% pull(id)

# Agreement with the observed value, where one exists. Expected to be high,
# partly by construction: for these people the observed value is one of the
# data points the modelled value is fitted to. Treat as a sanity check, not
# validation.
tibble(id = anchor$id, modelled = colMeans(ECOG_T0_int)) %>%
  inner_join(persons %>% select(id, observed = ECogT0), by = "id") %>%
  filter(!is.na(observed)) %>%
  summarise(n = n(), r = cor(modelled, observed))


# ---- 3. Sample and selection weights -------------------------------------
# Same target as Models A and B, so all three are weighted to the same
# population. Model Bx's sample needs Model A's baseline values plus any ECog,
# so it is a subset of Model A's and takes the same two-step weights as B:
#   wBx = [1 / P(in A | target)] x [1 / P(in Bx | in A)], stage at step 2.

ids_Bx <- persons %>%
  filter(!is.na(VMEFT0blom), !is.na(CDRT0blom), id %in% ecog_ok_ids) %>%
  pull(id)

target <- target %>% mutate(in_Bx = id %in% ids_Bx)
target %>% count(in_A, in_B, in_Bx)
stopifnot(all(target$in_Bx <= target$in_A))

if (stage_in_B) {
  tA_x <- target %>% filter(in_A) %>% mutate(impaired = coalesce(impaired, 0))
  w_BxgA <- weightit(update(sel_rhs, in_Bx ~ . + impaired), data = tA_x,
                     method = "glm", estimand = "ATE")
  summary(w_BxgA)
  wBx_raw <- rep(NA_real_, nrow(target))
  wBx_raw[target$in_A] <- w_A$weights[target$in_A] * w_BxgA$weights
} else {
  w_Bx <- weightit(update(sel_rhs, in_Bx ~ .), data = target,
                   method = "glm", estimand = "ATE")
  summary(w_Bx)
  wBx_raw <- w_Bx$weights
}
stopifnot(all(is.finite(wBx_raw[target$in_Bx])))
check_bal(wBx_raw, target$in_Bx)

wts_x <- target %>%
  transmute(id, wBx = ifelse(in_Bx, trim_w(wBx_raw), NA_real_)) %>%
  mutate(wBx = wBx / mean(wBx, na.rm = TRUE))
c(n_Bx = sum(target$in_Bx), ess_Bx = ess(wts_x$wBx))


# ---- 4. Plausible-value datasets -----------------------------------------
# The modelled baseline ECog varies by draw, using the SAME draw index as the
# exposure and mediators in that dataset, so the joint posterior is kept
# intact. It overwrites ECogT0blom in this copy only (df_list is untouched),
# so helper.R works unchanged.

map_ECogT0m <- fixed_blom(colMeans(ECOG_T0_int[, as.character(ecog_ok_ids)]))

df_list_x <- map2(df_list, ran_draws, function(d, k) {
  e0 <- tibble(id = anchor$id, ECogT0blom_m = map_ECogT0m(ECOG_T0_int[k, ]))
  d %>%
    select(-any_of(c("ECogT0blom_m", "wBx", "is_prow_Bx", "cdr_obs_Bx"))) %>%
    left_join(e0,    by = "id") %>%
    left_join(wts_x, by = "id") %>%
    mutate(ECogT0blom = ECogT0blom_m,
           is_prow_Bx = is_prow & !is.na(wBx),
           cdr_obs_Bx = cdr_obs & !is.na(wBx),
           wBx        = coalesce(wBx, 1))
})

df_list_x[[1]] %>% summarise(people = sum(is_prow_Bx))

# beta for Model Bx: slope of the MODELLED baseline ECog on baseline
# cognition, holding thickness and demographics, in this model's sample and
# weights, averaged over the plausible-value datasets. Expected to differ from
# Model B's beta because the modelled ECog has its own Blom map.
# The same regressions give this model's expected baseline ECog at each
# brain-health level (section 6).
fit_ecog_exp_x <- map(df_list_x, \(d) {
  dd <- d %>% filter(is_prow_Bx)
  lm(ECogT0blom ~ VMEFT0blom + USIntT0blom + age70 + edu12 + female + race + e4,
     data = dd, weights = wBx)
})
beta_tbl_x <- tibble(beta = map_dbl(fit_ecog_exp_x, \(f) coef(f)[["VMEFT0blom"]]))
beta_Bx <- mean(beta_tbl_x$beta)
c(beta_B = beta_B, beta_Bx = beta_Bx)


# ---- 5. Model ------------------------------------------------------------
# Identical to med_mod_B except for the subset flags and weights.

med_mod_Bx <-
  bf(VMEFIntT1blom | subset(is_prow_Bx) + weights(wBx) ~
       USIntT0blom * (ECogT0blom + VMEFT0blom) +
       age70 + edu12 + female + race + e4) +
  bf(ECogIntT2blom | subset(is_prow_Bx) + weights(wBx) ~
       USIntT0blom * (ECogT0blom + VMEFT0blom) + VMEFIntT1blom +
       age70 + edu12 + female + race + e4) +
  bf(cdr36 | trials(cdr36_tr) + subset(cdr_obs_Bx) + weights(wBx) ~
       CDRT0blom + USIntT0blom * (ECogT0blom + VMEFT0blom) +
       VMEFIntT1blom + ECogIntT2blom +
       T3 + age70 + edu12 + female + race + e4 + (1 + T3 | id),
     family = beta_binomial()) +
  set_rescor(FALSE)

priors_Bx <- build_priors(med_mod_Bx, df_list_x[[1]])

fit_Bx1 <- brm(med_mod_Bx, data = df_list_x[[1]], prior = priors_Bx,
               chains = 4, cores = 4, iter = 4000, seed = 10101,
               control = list(adapt_delta = .95, max_treedepth = 12),
               backend = "cmdstanr",
               file = "Analysis/med_Bx_1", file_refit = "never")

# Quick look before the full run: do the reserve-relevant coefficients agree
# with Model B? The ECogT0blom terms are the ones this analysis changes.
key <- c("b_VMEFIntT1blom_USIntT0blom", "b_ECogIntT2blom_USIntT0blom",
         "b_cdr36_USIntT0blom", "b_cdr36_VMEFIntT1blom",
         "b_cdr36_ECogIntT2blom",
         "b_ECogIntT2blom_ECogT0blom", "b_cdr36_ECogT0blom",
         "b_ECogIntT2blom_USIntT0blom:ECogT0blom",
         "b_cdr36_USIntT0blom:ECogT0blom")

bind_rows(
  as_draws_df(fit_B1)  %>% summarise_draws() %>% mutate(model = "B_observed"),
  as_draws_df(fit_Bx1) %>% summarise_draws() %>% mutate(model = "Bx_modelled")
) %>% filter(variable %in% key) %>%
  select(model, variable, mean, sd) %>%
  pivot_wider(names_from = model, values_from = c(mean, sd))

med_Bx <- brm_multiple(med_mod_Bx, data = df_list_x, prior = priors_Bx,
                       chains = 4, cores = 4, iter = 4000, thin = 10,
                       seed = 10101, backend = "cmdstanr",
                       control = list(adapt_delta = .95, max_treedepth = 12),
                       file = "Analysis/med_Bx", file_refit = "never")

rh_Bx <- rhat_by_dataset(med_Bx)
max(rh_Bx, na.rm = TRUE); mean(rh_Bx > 1.01, na.rm = TRUE)


# ---- 6. Reference profiles: the same brain-health levels as Models A and B -
# Same Union Signature levels, demographics, baseline cognition and baseline
# CDR as the main profiles (us_profiles, main script PART 9). Only baseline
# ECog differs: the modelled ECog has its own Blom map, so its expected value
# at each level comes from this model's sample.

us_profiles_x <- us_profiles %>%
  mutate(ECogT0blom = map_dbl(seq_len(n()), \(i) pred_pooled(fit_ecog_exp_x, us_profiles[i, ])))
us_profiles_x

us_refs_x <- map(set_names(us_profiles_x$Level), \(l)
                 make_ref_us(l, profiles = us_profiles_x,
                             extra = list(wBx = 1, is_prow_Bx = TRUE, cdr_obs_Bx = TRUE)))

# Are the functional-reserve and "both" cells inside this model's ECog range?
r_ecog_x <- range(df_list_x[[1]]$ECogT0blom[df_list_x[[1]]$is_prow_Bx], na.rm = TRUE)
us_profiles_x %>%
  transmute(Level, ECogT0blom,
            FR_out   = out_of(ECogT0blom - 1, r_ecog_x) | out_of(ECogT0blom + 1, r_ecog_x),
            both_out = out_of(ECogT0blom - beta_Bx - 1, r_ecog_x) |
              out_of(ECogT0blom + beta_Bx + 1, r_ecog_x))   # want FALSE


# ---- 7. Counterfactual mediation and comparison --------------------------

# Posterior draw ids for Model Bx. Named draws_Bx so they do not overwrite
# ids_Bx, the person ids used for the sample above.
set.seed(2026)
draws_Bx <- sample(ndraws(med_Bx), 1000)

sum_Bx_us <- imap(us_refs_x, \(r, nm) cached_run(med_Bx, r, CRFR_B, paste0("Bx_us_", nm),
                                                 draws_Bx, fr_on_cr = beta_Bx))
us_paths(sum_Bx_us)

# Reserve contrasts, side by side with Model B at the same brain-health
# levels. Both models use their own beta, so the cognitive rows compare the
# same kind of cell.
reserve_comparison <- bind_rows(
  `B (observed)`  = bind_rows(Cognitive  = us_reserve(sum_B_us,  "CR1_FR0", "CR-1_FR0"),
                              Functional = us_reserve(sum_B_us,  "CR0_FR1", "CR0_FR-1"),
                              .id = "Reserve"),
  `Bx (modelled)` = bind_rows(Cognitive  = us_reserve(sum_Bx_us, "CR1_FR0", "CR-1_FR0"),
                              Functional = us_reserve(sum_Bx_us, "CR0_FR1", "CR0_FR-1"),
                              .id = "Reserve"),
  .id = "Model")
reserve_comparison %>% filter(Effect %in% c("TE", "NDE", "NIE")) %>% print(n = Inf)

saveRDS(list(profiles = us_profiles_x, beta = beta_tbl_x,
             comparison = reserve_comparison), "Analysis/bx_us_results.Rds")

# For the Methods, roughly:
#   "Because baseline ECog was unavailable for participants enrolled before
#    the measure was introduced, the primary analysis was restricted to those
#    with an observed baseline value (n = [n_B]). In a sensitivity analysis,
#    baseline ECog was instead taken from the measurement model's estimate of
#    each participant's trajectory at the scan visit, which extended the
#    sample to all participants with any ECog measurement (n = [n]). For [x]
#    participants this required projecting backward a median of [y] years,
#    with the added uncertainty carried through the plausible-value draws."