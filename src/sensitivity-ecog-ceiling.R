# ============================================================================
# src/sensitivity-ecog-ceiling.R
#
# Sensitivity analysis: Model B refitted WITHOUT participants whose baseline
# ECog is at the scale ceiling (no difficulty reported on any item).
#
# Source from the main script after PART 10 (Model B's mediation summaries):
#
#   source("src/sensitivity-ecog-ceiling.R", echo = TRUE, max.deparse.length = Inf)
#
# Needs in memory: persons, df_list, long_base, target, sel_rhs, trim_w,
#   check_bal, ess, w_A, stage_in_B (all from src/selection-weights.R),
#   build_priors, modal, run_med, cached_run, reserve_contrast, CRFR_B,
#   us_profiles, make_ref_us, pred_pooled, out_of, beta_B,
#   fit_B1, med_B, ids_B (main script, PARTs 9-10)
#
# Weights follow Model B: two-step with stage when stage_in_B is TRUE (see
# src/selection-weights.R), one-step otherwise.
#
# After refitting Model B or changing its weights, delete before rerunning:
#   Analysis/med_Bc.rds, Analysis/med_Bc_1.rds, Analysis/sum_Bc_us_*.Rds,
#   Analysis/sum_B_atBc_us_*.Rds, Analysis/med_summary_Bc_us_*.Rds,
#   Analysis/med_summary_B_atBc_us_*.Rds, Analysis/ceiling_comparison.Rds
# med_Bc uses file_refit = "never", so it would otherwise load the old fit.
#
# Question: is the functional-reserve result a measurement artefact?
#
# The result that replicated across Models B and Bx is that, with higher
# baseline everyday function, more of atrophy's effect on CDR is direct and
# less goes through the measured mediators (CDR-equation interaction about
# -0.22; MCI direct-effect contrast about +0.8). One explanation is that the
# ECog cannot register early decline in people who start at its ceiling, so
# their mediated path looks weaker and the rest is counted as direct.
#
# If that is what drives it, removing the ceiling group should shrink those
# results toward zero. If they hold at a similar size, measurement is a less
# likely explanation.
#
# Two things this check cannot do:
#   - It removes the highest-functioning people, so "high functional reserve"
#     in the restricted sample is a lower level than in Model B. Section 5
#     flags reserve cells that fall beyond the restricted sample's data.
#   - It addresses the ceiling at BASELINE. The ECog mediator at T2 comes from
#     the censored stage-one model, which already handles the ceiling there.
# ============================================================================

ceiling_tol <- 1e-8   # ecogr is reversed, so the ceiling is ecogr = 4


# ---- 1. Who is at the ceiling ---------------------------------------------

ceil_ids <- persons %>%
  filter(!is.na(ECogT0), ECogT0 >= 4 - ceiling_tol) %>%
  pull(id)

# Among Model B's sample, by stage
persons %>%
  filter(id %in% target$id[target$in_B]) %>%
  left_join(long_base %>% distinct(id, dxmri1), by = "id") %>%
  mutate(at_ceiling = id %in% ceil_ids) %>%
  count(dxmri1, at_ceiling) %>%
  group_by(dxmri1) %>% mutate(share = n / sum(n)) %>% ungroup()


# ---- 2. Selection weights for the restricted sample -----------------------
# Same target and selection model as Model B. Two-step (stage_in_B = TRUE):
# Model A's weight times the weight for being in the restricted sample given
# Model A's sample, with stage added at that step:
#   wBc = [1 / P(in A | target)] x [1 / P(in Bc | in A)]

target <- target %>% mutate(in_Bc = in_B & !(id %in% ceil_ids))
stopifnot(all(target$in_Bc <= target$in_A))

if (stage_in_B) {
  tA_c <- target %>% filter(in_A) %>% mutate(impaired = coalesce(impaired, 0))
  w_BcgA <- weightit(update(sel_rhs, in_Bc ~ . + impaired), data = tA_c,
                     method = "glm", estimand = "ATE")
  summary(w_BcgA)
  wBc_raw <- rep(NA_real_, nrow(target))
  wBc_raw[target$in_A] <- w_A$weights[target$in_A] * w_BcgA$weights
} else {
  w_Bc <- weightit(update(sel_rhs, in_Bc ~ .), data = target,
                   method = "glm", estimand = "ATE")
  summary(w_Bc)
  wBc_raw <- w_Bc$weights
}
stopifnot(all(is.finite(wBc_raw[target$in_Bc])))
check_bal(wBc_raw, target$in_Bc)

wts_c <- target %>%
  transmute(id, wBc = ifelse(in_Bc, trim_w(wBc_raw), NA_real_)) %>%
  mutate(wBc = wBc / mean(wBc, na.rm = TRUE))
c(n_Bc = sum(target$in_Bc), ess_Bc = ess(wts_c$wBc))

df_list_c <- map(df_list, ~ .x %>%
                   select(-any_of(c("wBc", "is_prow_Bc", "cdr_obs_Bc"))) %>%
                   left_join(wts_c, by = "id") %>%
                   mutate(is_prow_Bc = is_prow & !is.na(wBc),
                          cdr_obs_Bc = cdr_obs & !is.na(wBc),
                          wBc        = coalesce(wBc, 1)))

df_list_c[[1]] %>% summarise(people = sum(is_prow_Bc))


# ---- 3. Model: identical to Model B apart from the sample -----------------

med_mod_Bc <-
  bf(VMEFIntT1blom | subset(is_prow_Bc) + weights(wBc) ~
       USIntT0blom * (ECogT0blom + VMEFT0blom) +
       age70 + edu12 + female + race + e4) +
  bf(ECogIntT2blom | subset(is_prow_Bc) + weights(wBc) ~
       USIntT0blom * (ECogT0blom + VMEFT0blom) + VMEFIntT1blom +
       age70 + edu12 + female + race + e4) +
  bf(cdr36 | trials(cdr36_tr) + subset(cdr_obs_Bc) + weights(wBc) ~
       CDRT0blom + USIntT0blom * (ECogT0blom + VMEFT0blom) +
       VMEFIntT1blom + ECogIntT2blom +
       T3 + age70 + edu12 + female + race + e4 + (1 + T3 | id),
     family = beta_binomial()) +
  set_rescor(FALSE)

priors_Bc <- build_priors(med_mod_Bc, df_list_c[[1]])

fit_Bc1 <- brm(med_mod_Bc, data = df_list_c[[1]], prior = priors_Bc,
               chains = 4, cores = 4, iter = 4000, seed = 10101,
               control = list(adapt_delta = .95, max_treedepth = 12),
               backend = "cmdstanr",
               file = "Analysis/med_Bc_1", file_refit = "on_change")

# Key coefficients, one dataset each. Run this before the full fit: if the
# interactions already look the same as Model B, the full run is confirmation.
key_c <- c("b_cdr36_USIntT0blom:ECogT0blom",
           "b_ECogIntT2blom_USIntT0blom:ECogT0blom",
           "b_VMEFIntT1blom_USIntT0blom:ECogT0blom",
           "b_cdr36_USIntT0blom", "b_cdr36_ECogT0blom",
           "b_cdr36_VMEFIntT1blom", "b_cdr36_ECogIntT2blom",
           "b_ECogIntT2blom_USIntT0blom", "b_ECogIntT2blom_ECogT0blom")

bind_rows(
  as_draws_df(fit_B1)  %>% summarise_draws() %>% mutate(model = "B"),
  as_draws_df(fit_Bc1) %>% summarise_draws() %>% mutate(model = "B_no_ceiling")
) %>% filter(variable %in% key_c) %>%
  select(model, variable, mean, sd) %>%
  pivot_wider(names_from = model, values_from = c(mean, sd))

med_Bc <- brm_multiple(med_mod_Bc, data = df_list_c, prior = priors_Bc,
                       chains = 4, cores = 4, iter = 4000, thin = 10,
                       seed = 10101, backend = "cmdstanr",
                       control = list(adapt_delta = .95, max_treedepth = 12),
                       file = "Analysis/med_Bc", file_refit = "never")

rh_Bc <- rhat_by_dataset(med_Bc)
max(rh_Bc, na.rm = TRUE); mean(rh_Bc > 1.01, na.rm = TRUE)
nuts_params(med_Bc) %>% filter(Parameter == "divergent__") %>%
  summarise(divergent = sum(Value))

# Full-model comparison of the key coefficients
coef_cmp <- function(fit, label) {
  fe <- fixef(fit)
  tibble(term = rownames(fe), !!label := sprintf("%.2f [%.2f, %.2f]",
                                                 fe[, "Estimate"], fe[, "Q2.5"], fe[, "Q97.5"]))
}
full_join(coef_cmp(med_B, "Model B"), coef_cmp(med_Bc, "No ceiling"), by = "term") %>%
  filter(term %in% sub("^b_", "", key_c))


# ---- 4. Reference profiles: brain-health levels, restricted sample -------
# Same Union Signature levels, demographics, baseline cognition and baseline
# CDR as the main profiles (main script PART 9). Baseline ECog and beta come
# from the restricted sample, so "average functional reserve" means average
# among people below the ceiling. Both models are evaluated at THESE profiles
# and with THIS beta, so the contrasts below differ only because of the model.

fit_ecog_exp_c <- map(df_list_c, \(d) {
  dd <- d %>% filter(is_prow_Bc)
  lm(ECogT0blom ~ VMEFT0blom + USIntT0blom + age70 + edu12 + female + race + e4,
     data = dd, weights = wBc)
})
beta_Bc <- mean(map_dbl(fit_ecog_exp_c, \(f) coef(f)[["VMEFT0blom"]]))
c(beta_B = beta_B, beta_Bc = beta_Bc)

us_profiles_c <- us_profiles %>%
  mutate(ECogT0blom = map_dbl(seq_len(n()), \(i) pred_pooled(fit_ecog_exp_c, us_profiles[i, ])))
us_profiles_c

us_refs_c <- map(set_names(us_profiles_c$Level), \(l)
                 make_ref_us(l, profiles = us_profiles_c,
                             extra = list(wBc = 1, is_prow_Bc = TRUE, cdr_obs_Bc = TRUE)))


# ---- 5. Is "high functional reserve" still inside the data? ---------------
# Removing the ceiling group removes the top of the ECog distribution. A cell
# beyond the restricted sample's range is an extrapolation.

dc <- df_list_c[[1]] %>% filter(is_prow_Bc)
r_ecog_c <- range(dc$ECogT0blom, na.rm = TRUE)
us_profiles_c %>%
  transmute(Level, ECogT0blom,
            near_Bc  = map_int(USIntT0blom, \(l) sum(abs(dc$USIntT0blom - l) < 0.5)),
            FR_out   = out_of(ECogT0blom - 1, r_ecog_c) | out_of(ECogT0blom + 1, r_ecog_c),
            both_out = out_of(ECogT0blom - beta_Bc - 1, r_ecog_c) |
              out_of(ECogT0blom + beta_Bc + 1, r_ecog_c))   # want FALSE


# ---- 6. Mediation: both models at the restricted-sample profiles ----------

set.seed(2026)
ids_Bc <- sample(ndraws(med_Bc), 1000)

sum_Bc     <- imap(us_refs_c, \(r, nm) cached_run(med_Bc, r, CRFR_B, paste0("Bc_us_", nm),
                                                  ids_Bc, fr_on_cr = beta_Bc))
sum_B_atBc <- imap(us_refs_c, \(r, nm) cached_run(med_B,  r, CRFR_B, paste0("B_atBc_us_", nm),
                                                  ids_B,  fr_on_cr = beta_Bc))

cells <- list(Cognitive  = c("CR1_FR0", "CR-1_FR0"),
              Functional = c("CR0_FR1", "CR0_FR-1"))

ceiling_comparison <- expand_grid(Reserve = names(cells),
                                  Effect  = c("TE", "NDE", "NIE"),
                                  Level   = names(us_refs_c),
                                  Model   = c("B", "B_no_ceiling")) %>%
  mutate(q = pmap(list(Reserve, Effect, Level, Model), \(k, e, s, m) {
    sl <- if (m == "B") sum_B_atBc else sum_Bc
    reserve_contrast(sl[[s]], cells[[k]][1], cells[[k]][2], e)
  }),
  value = map_chr(q, \(x) sprintf("%.2f [%.2f, %.2f]", x[[2]], x[[1]], x[[3]]))) %>%
  select(-q) %>%
  pivot_wider(names_from = Model, values_from = value) %>%
  arrange(Reserve, Effect, factor(Level, levels = names(us_refs_c)))

print(ceiling_comparison, n = Inf)
saveRDS(ceiling_comparison, "Analysis/ceiling_comparison.Rds")

# How to read it:
#   - Functional reserve, direct effect (NDE) at the MCI-level brain, and the CDR-equation
#     interaction in section 3 are the results this check is about.
#   - Similar size in both columns: the ceiling group is not driving the
#     result, and the measurement explanation is less likely.
#   - Shrunk toward zero without the ceiling group: the result depends on the
#     people the ECog measures least well, and should be reported as possibly
#     a measurement effect.
#   - Wider intervals alone are expected (smaller sample) and are not evidence
#     either way.