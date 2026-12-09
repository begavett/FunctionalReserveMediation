# ------------------------------------------------------------
# new_M1()
#
# Purpose:
#   Generate posterior draws of the first mediator (M1)
#   under an intervention on the exposure A, marginalizing
#   over uncertainty in the mediator model.
#
# Causal interpretation:
#   This function simulates draws from the counterfactual
#   distribution M1(a) for a given value of A.
#
# Why posterior_predict():
#   We want *stochastic draws* from the mediator distribution,
#   not just its expectation, so that downstream mediation
#   effects propagate mediator uncertainty.
#
# Arguments:
#   A        : Scalar or vector value of exposure A
#   W        : Reference covariate matrix (baseline confounders)
#   modelout : Fitted brms model
#   ndr      : Number of posterior draws
#
# Returns:
#   A matrix of dimension [n_draws x n_observations] containing
#   simulated draws of M1(a)
# ------------------------------------------------------------
new_M1 <- function(A, W = W_ref, modelout, ndr = 100) {
  
  # Construct counterfactual dataset where A is intervened on,
  # but baseline covariates W are held fixed
  newdata <- cbind(
    W,
    USIntT0blom = A
  )
  
  # Draw from the posterior predictive distribution of M1
  posterior_predict(
    ndraws = ndr,
    modelout,
    newdata = newdata,
    resp = "VMEFIntT1blom",
    re_formula = NA  # marginalize over random effects
  )
}


# ------------------------------------------------------------
# new_M2()
#
# Purpose:
#   Generate posterior draws of the second mediator (M2),
#   conditional on A and simulated draws of M1.
#
# Causal interpretation:
#   This function simulates draws from the counterfactual
#   distribution M2(a, M1(a)).
#
# Why loop over M1 draws?
#   Each M1 draw represents a possible realization of the
#   first mediator under A. We propagate this uncertainty
#   forward into M2.
#
# Why posterior_predict():
#   As with M1, we want stochastic draws to fully propagate
#   uncertainty through the mediation chain.
#
# Arguments:
#   A         : Exposure value
#   W         : Reference covariates
#   M1_draws  : Matrix of M1 draws from new_M1()
#   modelout  : Fitted brms model
#
# Returns:
#   A tibble with one row per draw containing simulated M2
# ------------------------------------------------------------
new_M2 <- function(A, W = W_ref, M1_draws, modelout) {
  
  n_draws <- nrow(M1_draws)
  
  map_dfr(seq_len(n_draws), function(d) {
    
    # Construct counterfactual dataset for draw d
    newdata <- cbind(
      W,
      USIntT0blom = A,
      VMEFIntT1blom = M1_draws[d, ]
    )
    
    # Draw M2 from its posterior predictive distribution
    tibble(
      draw = d,
      M2 = posterior_predict(
        modelout,
        newdata = newdata,
        resp = "ECogIntT2blom",
        re_formula = NA
      )[1, ]
    )
  })
}

# ------------------------------------------------------------
# epred_Y()
#
# Purpose:
#   Compute posterior expected values of the outcome Y
#   under specified values of A, M1, M2, and time.
#
# Causal interpretation:
#   This function computes E[Y(a, m1, m2, t)] using the
#   g-formula, averaging over outcome noise.
#
# Why posterior_epred():
#   For causal contrasts, we want *expected potential outcomes*,
#   not noisy realizations. This ensures contrasts reflect
#   structural effects rather than random outcome variation.
#
# Arguments:
#   A        : Exposure value
#   M1       : Mediator 1 value(s)
#   M2       : Mediator 2 value(s)
#   T3       : Follow-up time
#   modelout : Fitted brms model
#   W        : Reference covariates
#
# Returns:
#   A matrix of posterior expected values for Y
# ------------------------------------------------------------
epred_Y <- function(A, M1, M2, T3, modelout, W = W_ref, y = "cdr01", rescale_by = 18) {
  
  # Construct counterfactual dataset
  newdata <- cbind(
    W,
    USIntT0blom = A,
    VMEFIntT1blom = M1,
    ECogIntT2blom = M2,
    T3 = T3
  )
  
  # Posterior expectation of Y (on outcome scale)
  posterior_epred(
    modelout,
    newdata = newdata,
    resp = y,
    re_formula = NA
  ) * rescale_by  # rescale if outcome is on different scale
}


# ------------------------------------------------------------
# causal_mediation_summary()
#
# Purpose:
#   Compute Bayesian causal mediation effects using the
#   g-formula from a joint brms model with two serial mediators.
#
# Effects estimated:
#   - Total Effect (TE)
#   - Controlled Direct Effects (CDE0, CDE1)
#   - Natural Direct Effect (NDE)
#   - Total Natural Indirect Effect (NIE)
#   - Path-specific NIEs:
#       * A → M1 → Y
#       * A → M2 → Y
#       * A → M1 → M2 → Y
#   - Moderated mediation of A → M1 → Y by M2
#
# Strategy:
#   1. Simulate counterfactual mediators using posterior_predict()
#   2. Compute expected counterfactual outcomes using posterior_epred()
#   3. Define causal effects as contrasts of expected outcomes
#
# Assumptions:
#   - Sequential ignorability
#   - Correct model specification
#   - No unmeasured mediator–outcome confounding
#
# Arguments:
#   brms_model : Fitted joint brms model
#   W_ref      : Reference covariate values
#   a0, a1     : Exposure levels to contrast
#   timepoints : Follow-up times (e.g., intercept and slope)
#   draw_n     : Number of posterior draws
#
# Returns:
#   A list containing:
#     - med_results: Table of causal effect summaries
#     - modmed_plot_Int: Moderated NIE plot for intercept
#     - modmed_plot_Slp: Moderated NIE plot for slope
# ------------------------------------------------------------

causal_mediation_summary <- function(brms_model, W_ref, a0 = 0, a1 = 1, CRFR = expand.grid(CR = 0:1, FR = 0:1), draw_n = 100, scaling_fct = 18) {
  
  draws <- as_draws_df(brms_model)
  effect_draws <- vector(mode = "list", length = nrow(CRFR))
  
  
  for(cr_fr in seq_len(nrow(CRFR))) {
    
    CR <- CRFR$CR[cr_fr]
    FR <- CRFR$FR[cr_fr]
    names(effect_draws)[cr_fr] <- paste0("CR", CR, "_FR", FR)
    
    # Simulated natural values of M1 under each exposure
    M1_a0 <- new_M1(A = a0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, ndr = draw_n)
    M1_a1 <- new_M1(A = a1, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, ndr = draw_n)
    
    # Simulated natural values of M2 conditional on M1(a)
    M2_a0 <- new_M2(A = a0, M1_draws = M1_a0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model)$M2
    M2_a1 <- new_M2(A = a1, M1_draws = M1_a1, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model)$M2
    
    # Expected values of Y under specified levels of A, M1(a) and M2(a)
    Y_a1_m1a1_m2a1 <- epred_Y(A = a1, M1 = M1_a1, M2 = M2_a1, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    Y_a0_m1a0_m2a0 <- epred_Y(A = a0, M1 = M1_a0, M2 = M2_a0, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    
    TE <- rowMeans(Y_a1_m1a1_m2a1 - Y_a0_m1a0_m2a0) # Y(a1, M1(a1), M2(a1)) - Y(a0, M1(a0), M2(a0))
    # quantile(TE, c(.025, .5, .975))
    
    # CDE0
    # Hold mediators constant at 0 and vary A
    Y_a1_a0_a0 <- epred_Y(A = a1, M1 = a0, M2 = a0, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    Y_a0_a0_a0 <- epred_Y(A = a0, M1 = a0, M2 = a0, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    
    CDE0 <- rowMeans(Y_a1_a0_a0 - Y_a0_a0_a0)
    
    # CDE1
    # Hold mediators constant at 1 and vary A
    Y_a1_a1_a1 <- epred_Y(A = a1, M1 = a1, M2 = a1, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    Y_a0_a1_a1 <- epred_Y(A = a0, M1 = a1, M2 = a1, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    
    CDE1 <- rowMeans(Y_a1_a1_a1 - Y_a0_a1_a1)
    
    # NDE
    # Hold mediators at their natural values under a0.
    Y_a1_m1a0_m2a0 <- epred_Y(A = a1, M1 = M1_a0, M2 = M2_a0, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)

    NDE <- rowMeans(Y_a1_m1a0_m2a0 - Y_a0_m1a0_m2a0) # Y(a1, M1(a0), M2(a0)) - Y(a0, M1(a0), M2(a0))
    
    # Joint Natural Indirect Effect (NIE)
    NIE <- rowMeans(Y_a1_m1a1_m2a1 - Y_a1_m1a0_m2a0)
    
    PropMedNIE <- NIE / TE
    
    # Path-specific NIEs
    # A → M1 → Y (holding M2 fixed)
    Y_a0_m1a1_m2a0 <- epred_Y(A = a0, M1 = M1_a1, M2 = M2_a0, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)

    NIE_M1 <- rowMeans(Y_a0_m1a1_m2a0 - Y_a0_m1a0_m2a0)
    
    # A → M2 → Y (holding M1 fixed)
    Y_a0_m1a0_m2a1 <- epred_Y(A = a0, M1 = M1_a0, M2 = M2_a1, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    
    NIE_M2 <- rowMeans(Y_a0_m1a0_m2a1 - Y_a0_m1a0_m2a0)
    
    
    # Serial A → M1 → M2 → Y
    Y_a0_m1a1_m2a1 <- epred_Y(A = a0, M1 = M1_a1, M2 = M2_a1, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    
    NIE_M1_M2 <- rowMeans(Y_a0_m1a1_m2a1 - Y_a0_m1a1_m2a0)
    
    # M1 x Y interaction
    Y_a0_a1_a0 <- epred_Y(A = a0, M1 = a1, M2 = a0, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    Y_a1_a1_a0 <- epred_Y(A = a1, M1 = a1, M2 = a0, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    
    
    CDE_m1  <- Y_a1_a1_a0 - Y_a0_a1_a0  # Effect of A = a1 vs A = a0 when M1 = m1
    CDE_m0  <- Y_a1_a0_a0 - Y_a0_a0_a0 # Effect of A = a1 vs A = a0 when M1 = m0
    YxM1 <- CDE_m1 - CDE_m0 # Interaction: difference in A effect by M1
    
    # M2 x Y interaction
    Y_a0_a0_a1 <- epred_Y(A = a0, M1 = a0, M2 = a1, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    Y_a1_a0_a1 <- epred_Y(A = a1, M1 = a0, M2 = a1, T3 = 0, W = W_ref %>% mutate(VMEFT0blom = VMEFT0blom_nat + CR, ECogT0blom = ECogT0blom_nat + FR), modelout = brms_model, rescale_by = scaling_fct)
    
    CDE1_m2  <- Y_a1_a0_a1 - Y_a0_a0_a1 # Effect of A = a1 vs A = a0 when M2 = m1
    YxM2 <- CDE1_m2 - CDE_m0 # Interaction: difference in A effect by M2
    
    
    # M1 x M2 interaction
    CDE2_m2  <- Y_a0_a1_a1 - Y_a0_a0_a1 # Effect of M1 = m1 vs M1 = m0 when M2 = m1
    CDE2_m0  <- Y_a0_a1_a0 - Y_a0_a0_a0 # Effect of M1 = m1 vs M1 = m0 when M2 = m0
    M1xM2 <- CDE2_m2 - CDE2_m0 # Interaction: difference in M1 effect by M2
    
    effect_draws[[cr_fr]]$TE <- TE 
    effect_draws[[cr_fr]]$CDE0 <- CDE0 
    effect_draws[[cr_fr]]$CDE1 <- CDE1 
    effect_draws[[cr_fr]]$NDE <- NDE 
    effect_draws[[cr_fr]]$NIE <- NIE 
    effect_draws[[cr_fr]]$PropMedNIE <- PropMedNIE
    effect_draws[[cr_fr]]$NIE_M1 <- NIE_M1 
    effect_draws[[cr_fr]]$NIE_M2 <- NIE_M2 
    effect_draws[[cr_fr]]$NIE_M1M2 <- NIE_M1_M2 
    effect_draws[[cr_fr]]$YxM1 <- YxM1 
    effect_draws[[cr_fr]]$YxM2 <- YxM2 
    effect_draws[[cr_fr]]$M1xM2 <- M1xM2 
    
    temp <- data.frame(Effect = c("TE", "CDE0", "CDE1", "NDE", "NIE", "PropMedNIE", "NIE_M1", "NIE_M2", "NIE_M1M2", "YxM1", "YxM2", "M1xM2"),
                              Time = 0,
                              Low95 = c(quantile(TE, .025), quantile(CDE0, .025), quantile(CDE1, .025), quantile(NDE, .025), quantile(NIE, .025), quantile(PropMedNIE, .025), quantile(NIE_M1, .025), quantile(NIE_M2, .025), quantile(NIE_M1_M2, .025), quantile(YxM1, .025), quantile(YxM2, .025), quantile(M1xM2, .025)),
                              Median = c(quantile(TE, .5), quantile(CDE0, .5), quantile(CDE1, .5), quantile(NDE, .5), quantile(NIE, .5), quantile(PropMedNIE, .5), quantile(NIE_M1, .5), quantile(NIE_M2, .5), quantile(NIE_M1_M2, .5), quantile(YxM1, .5), quantile(YxM2, .5), quantile(M1xM2, .5)),
                              Hi95 = c(quantile(TE, .975), quantile(CDE0, .975), quantile(CDE1, .975), quantile(NDE, .975), quantile(NIE, .975), quantile(PropMedNIE, .975), quantile(NIE_M1, .975), quantile(NIE_M2, .975), quantile(NIE_M1_M2, .975), quantile(YxM1, .975), quantile(YxM2, .975), quantile(M1xM2, .975)),
                              Description = c(paste0("TE measures the expected increase in the outcome Y as A changes from A = ", a0, " to A = ", a1, ", while the mediator is allowed to track the change in A"),
                                              paste0("CDE0 measures the expected increase in the outcome Y as A changes from A = ", a0, " to A = ", a1, ", while the mediators are fixed at pre-specified levels M = ", a0, " uniformly over the entire population"),
                                              paste0("CDE1 measures the expected increase in the outcome Y as A changes from A = ", a0, " to A = ", a1, ", while the mediators are fixed at pre-specified levels M = ", a1, " uniformly over the entire population"),
                                              paste0("NDE measures the expected increase in Y as A changes from A = ", a0, " to A = ", a1, ", while setting the mediator variable to whatever value it would have obtained under A = ", a0, ", i.e., before the change"),
                                              paste0("NIE is the total effect minus the natural direct effect"),
                                              paste0("PropMedNIE is the proportion mediated by the joint NIE"),
                                              paste0("NIE_M1 measures the expected increase in Y when the A is held constant, at A = ", a0, ", and M1 changes to whatever value it would have attained (for each individual) under A = ", a1, " holding M2 constant to whatever value it would have attained (for each individual) under A = ", a0),
                                              paste0("NIE_M2 measures the expected increase in Y when the A is held constant, at A = ", a0, ", and M2 changes to whatever value it would have attained (for each individual) under A = ", a1, " holding M1 constant to whatever value it would have attained (for each individual) under A = ", a0),
                                              paste0("NIE_M1M2 measures the expected increase in Y when the A is held constant, at A = ", a0, ", and M2 changes to whatever value it would have attained (for each individual) under A = ", a1, " holding M1 constant to whatever value it would have attained (for each individual) under A = ", a1),
                                              paste0("YxM1: If M1 were externally set to ", a1, " rather than ", a0, ", the effect of a 1-unit change in A (going from ", a0, " to ", a1,") on Y would be larger/smaller by YxM1, holding M2 fixed at ", a0),
                                              paste0("YxM2: If M2 were externally set to ", a1, " rather than ", a0, ", the effect of a 1-unit change in A (going from ", a0, " to ", a1,") on Y would be larger/smaller by YxM2, holding M1 fixed at ", a0),
                                              paste0("M1xM2: If M2 were externally set to ", a1, " rather than ", a0, ", the effect of a 1-unit change in M1 (going from ", a0, " to ", a1,") on Y would be larger/smaller by M1xM2, holding A fixed at ", a0))) %>%
      as_tibble() %>%
      mutate(CR = CR,
             FR = FR)
    
    if(cr_fr == 1) {
      med_results <- temp
    } else {
      med_results <- bind_rows(med_results, temp)
    }
    
  }
    
  return(list(med_results = med_results %>% relocate(Median, .before = Low95), 
              effect_draws = effect_draws
  ))
  
}


causal_mediation_summary2 <- function(
    brms_model,
    W_ref,
    a0 = 0,
    a1 = 1,
    timepoints = c(0, 10),
    draw_n = 100,
    scaling_fct = 18
) {
  
  summarise_effect <- function(x) {
    c(
      Low95 = quantile(x, .025),
      Median = quantile(x, .5),
      Hi95 = quantile(x, .975)
    )
  }
  
  med_results_list <- vector("list", length(timepoints))
  
  for (i in seq_along(timepoints)) {
    
    fu_time <- timepoints[i]
    
    # --- mediator simulation (UNCHANGED ORDER) ---
    M1_a0 <- new_M1(A = a0, W = W_ref, modelout = brms_model, ndr = draw_n)
    M1_a1 <- new_M1(A = a1, W = W_ref, modelout = brms_model, ndr = draw_n)
    
    M2_a0 <- new_M2(
      A = a0,
      M1_draws = M1_a0,
      W = W_ref,
      modelout = brms_model
    )$M2
    
    M2_a1 <- new_M2(
      A = a1,
      M1_draws = M1_a1,
      W = W_ref,
      modelout = brms_model
    )$M2
    
    # --- cache repeated outcome predictions (NO REORDERING) ---
    Y_a1 <- epred_Y(
      A = a1, M1 = M1_a1, M2 = M2_a1,
      T3 = fu_time, W = W_ref,
      modelout = brms_model,
      rescale_by = scaling_fct
    )
    
    Y_a0 <- epred_Y(
      A = a0, M1 = M1_a0, M2 = M2_a0,
      T3 = fu_time, W = W_ref,
      modelout = brms_model,
      rescale_by = scaling_fct
    )
    
    # --- total and natural effects (IDENTICAL FORMULA) ---
    TE  <- rowMeans(Y_a1 - Y_a0)
    
    Y_nde1 <- epred_Y(
      A = a1, M1 = M1_a0, M2 = M2_a0,
      T3 = fu_time, W = W_ref,
      modelout = brms_model,
      rescale_by = scaling_fct
    )
    
    Y_nde0 <- epred_Y(
      A = a0, M1 = M1_a0, M2 = M2_a0,
      T3 = fu_time, W = W_ref,
      modelout = brms_model,
      rescale_by = scaling_fct
    )
    
    NDE <- rowMeans(Y_nde1 - Y_nde0)
    NIE <- TE - NDE
    
    # --- controlled direct effects ---
    CDE0 <- rowMeans(
      epred_Y(a1, 0, 0, fu_time, W_ref, brms_model, scaling_fct) -
        epred_Y(a0, 0, 0, fu_time, W_ref, brms_model, scaling_fct)
    )
    
    CDE1 <- rowMeans(
      epred_Y(a1, 1, 1, fu_time, W_ref, brms_model, scaling_fct) -
        epred_Y(a0, 1, 1, fu_time, W_ref, brms_model, scaling_fct)
    )
    
    # --- path-specific effects (UNCHANGED STRUCTURE) ---
    NIE_M1 <- rowMeans(
      epred_Y(a1, M1_a1, M2_a0, fu_time, W_ref, brms_model, scaling_fct) -
        epred_Y(a1, M1_a0, M2_a0, fu_time, W_ref, brms_model, scaling_fct)
    )
    
    NIE_M2 <- rowMeans(
      epred_Y(a1, M1_a0, M2_a1, fu_time, W_ref, brms_model, scaling_fct) -
        epred_Y(a1, M1_a0, M2_a0, fu_time, W_ref, brms_model, scaling_fct)
    )
    
    NIE_M1_M2 <- rowMeans(
      Y_a1 -
        epred_Y(a1, M1_a1, M2_a0, fu_time, W_ref, brms_model, scaling_fct)
    )
    
    # --- interactions (UNCHANGED algebra) ---
    Y00 <- epred_Y(a0, a0, a0, fu_time, W_ref, brms_model, scaling_fct)
    Y01 <- epred_Y(a0, a1, a0, fu_time, W_ref, brms_model, scaling_fct)
    Y10 <- epred_Y(a1, a0, a0, fu_time, W_ref, brms_model, scaling_fct)
    Y11 <- epred_Y(a1, a1, a0, fu_time, W_ref, brms_model, scaling_fct)
    
    YxM1 <- rowMeans((Y11 - Y01) - (Y10 - Y00))
    
    Y100 <- epred_Y(a0, a0, a0, fu_time, W_ref, brms_model, scaling_fct)
    Y101 <- epred_Y(a0, a0, a1, fu_time, W_ref, brms_model, scaling_fct)
    Y110 <- epred_Y(a1, a0, a0, fu_time, W_ref, brms_model, scaling_fct)
    Y111 <- epred_Y(a1, a0, a1, fu_time, W_ref, brms_model, scaling_fct)
    
    YxM2 <- rowMeans((Y111 - Y101) - (Y110 - Y100))
    
    M1xM2 <- rowMeans(
      (epred_Y(a0, a1, a0, fu_time, W_ref, brms_model, scaling_fct) -
         epred_Y(a0, a0, a0, fu_time, W_ref, brms_model, scaling_fct)) -
        (epred_Y(a0, a1, a1, fu_time, W_ref, brms_model, scaling_fct) -
           epred_Y(a0, a0, a1, fu_time, W_ref, brms_model, scaling_fct))
    )
    
    effects <- list(
      TE = TE,
      CDE0 = CDE0,
      CDE1 = CDE1,
      NDE = NDE,
      NIE = NIE,
      NIE_M1 = NIE_M1,
      NIE_M2 = NIE_M2,
      NIE_M1M2 = NIE_M1_M2,
      YxM1 = YxM1,
      YxM2 = YxM2,
      M1xM2 = M1xM2
    )
    
    med_results_list[[i]] <-
      purrr::imap_dfr(effects, function(x, nm) {
        stats <- summarise_effect(x)
        tibble::tibble(
          Effect = nm,
          Time = fu_time,
          Median = stats["Median"],
          Low95 = stats["Low95"],
          Hi95 = stats["Hi95"]
        )
      })
  }
  
  med_results <- dplyr::bind_rows(med_results_list)
  
  
  # ---- Conditional effect plot (vectorised grid) ----
  grid <- expand.grid(
    A = seq(-3, 3, length.out = 21),
    M1 = c(-1, 0, 1)
  )
  
  pred_list <- lapply(
    seq_len(nrow(grid)),
    function(j) {
      summarise_draw(
        predict_y(
          grid$A[j],
          grid$M1[j],
          0,
          fu_time
        )
      )
    }
  )
  
  plot_df <-
    do.call(rbind, pred_list) |>
    as.data.frame() |>
    dplyr::mutate(
      A = grid$A,
      M1 = factor(grid$M1)
    )
  
  yxm1_plots[[i]] <-
    ggplot2::ggplot(
      plot_df,
      ggplot2::aes(x = A, y = median,
                   colour = M1, fill = M1)
    ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = low95, ymax = hi95),
      alpha = .3
    ) +
    ggplot2::geom_line(linewidth = 1.2) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
  
  
  # ---- Moderated mediation (computed at first timepoint only) ----
  
  fu_time_int <- timepoints[1]
  
  M1_a0_int <- new_M1(A = a0, W = W_ref, modelout = brms_model, ndr = draw_n)
  M1_a1_int <- new_M1(A = a1, W = W_ref, modelout = brms_model, ndr = draw_n)
  
  M2_grid <- seq(-3, 3, length.out = 25)
  
  modmed_draws <- lapply(
    M2_grid,
    function(m2) {
      rowMeans(
        predict_y(a1, M1_a1_int, m2, fu_time_int) -
          predict_y(a1, M1_a0_int, m2, fu_time_int)
      )
    }
  )
  
  modmed_df <-
    purrr::map_dfr(
      modmed_draws,
      summarise_draw
    ) |>
    dplyr::mutate(M2 = M2_grid)
  
  modmed_plot_Int <-
    ggplot2::ggplot(
      modmed_df,
      ggplot2::aes(x = M2, y = median)
    ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = low95, ymax = hi95),
      alpha = .3
    ) +
    ggplot2::geom_line(linewidth = 1.2) +
    ggplot2::theme_bw()
  
  
  
  
  
  list(med_results = med_results,
       modmed_plot_Int = modmed_plot_Int,
       YxM1_plot_Int = yxm1_plots)
}


#--------------------------------------------------------
# Sensitivity analysis using residual correlation (rho)
#--------------------------------------------------------

ppf <- function(newdata) {
  posterior_predict(brms_med_fit, newdata = newdata, allow_new_levels = TRUE)
}

sensitivity_NIE_PNAS <- function(post_draws,
                                 M1_a1, M1_a0,
                                 M2_a1, M2_a0,
                                 beta_cols = list(
                                   M1_Y  = "b_cdr01_VMEFIntT1blom",
                                   M2_Y  = "b_cdr01_ECogIntT2blom",
                                   M2_M1 = "b_ECogIntT2blom_VMEFIntT1blom"
                                 ),
                                 sigma_cols = list(
                                   M1 = "sigma_VMEFIntT1blom",
                                   M2 = "sigma_ECogIntT2blom",
                                   Y  = "phi_cdr01"
                                 ),
                                 rho_grid = seq(0, 0.75, 0.25),
                                 family_Y = "beta",
                                 posterior_predict_fun = ppf,
                                 newdata_ref = NULL,
                                 nd = 200) {
  
  library(dplyr)
  library(purrr)
  library(tidyr)
  library(ggplot2)
  
  post_draws <- post_draws %>%
    slice_sample(n = nd)
  n_draws <- nrow(post_draws)
  paths <- c("A -> M1 -> Y", "A -> M2 -> Y", "A -> M1 -> M2 -> Y")
  
  # --- Compute residual SD for Y per draw ---
  if(family_Y == "beta") {
    if(is.null(posterior_predict_fun) || is.null(newdata_ref)) {
      stop("For beta outcomes, provide posterior_predict_fun and newdata_ref to compute residual SD.")
    }
    # posterior predictive draws: matrix [n_draws x n_obs]
    Y_pred_draws <- posterior_predict_fun(newdata_ref)
    
    # compute per-draw mean across observations
    mu_Y_draws <- posterior_linpred(
      brms_med_fit,
      newdata = newdata_ref,
      transform = TRUE,
      re_formula = NA   # ignore random effects
    )
    
    # Clip to avoid exact 0 or 1
    mu_Y_draws <- pmin(pmax(mu_Y_draws, 1e-6), 1 - 1e-6)
    
    sigma_Y_vec <- sqrt(mu_Y_draws * (1 - mu_Y_draws) / (1 + post_draws[[sigma_cols$Y]]))
  } else {
    sigma_Y_vec <- post_draws[[sigma_cols$Y]]
  }
  
  # --- Compute total effect internally ---
  TE_draws <- (M1_a1 - M1_a0) * post_draws[[beta_cols$M1_Y]] +
    (M2_a1 - M2_a0) * post_draws[[beta_cols$M2_Y]] +
    (M1_a1 - M1_a0) * post_draws[[beta_cols$M2_M1]] * post_draws[[beta_cols$M2_Y]]
  
  # --- Function to compute NIE per path and rho ---
  compute_NIE <- function(path, rho) {
    if(path == "A -> M1 -> Y") {
      (M1_a1 - M1_a0) * post_draws[[beta_cols$M1_Y]] +
        rho * post_draws[[sigma_cols$M1]] * sigma_Y_vec
    } else if(path == "A -> M2 -> Y") {
      (M2_a1 - M2_a0) * post_draws[[beta_cols$M2_Y]] +
        rho * post_draws[[sigma_cols$M2]] * sigma_Y_vec
    } else if(path == "A -> M1 -> M2 -> Y") {
      # Serial mediation: residual correlation applied to final mediator–outcome link
      (M1_a1 - M1_a0) * post_draws[[beta_cols$M2_M1]] * post_draws[[beta_cols$M2_Y]] +
        rho * post_draws[[sigma_cols$M2]] * sigma_Y_vec
    }
  }
  
  # --- Expand grid over paths and rho ---
  sens_tbl <- expand.grid(path = paths, rho = rho_grid, stringsAsFactors = FALSE) %>%
    pmap_dfr(function(path, rho) {
      NIE_draws <- compute_NIE(path, rho)
      NDE_draws <- TE_draws - NIE_draws
      
      tibble(
        path = path,
        rho  = rho,
        NIE_lo95     = quantile(NIE_draws, 0.025),
        NIE_median   = quantile(NIE_draws, 0.5),
        NIE_hi95     = quantile(NIE_draws, 0.975),
        NDE_lo95     = quantile(NDE_draws, 0.025),
        NDE_median   = quantile(NDE_draws, 0.5),
        NDE_hi95     = quantile(NDE_draws, 0.975)
      )
    })
  
  # --- ggplot ---
  p <- ggplot(sens_tbl) +
    geom_line(aes(x = rho, y = NIE_median, color = path), linewidth = 1) +
    geom_ribbon(aes(x = rho, ymin = NIE_lo95, ymax = NIE_hi95, fill = path), alpha = 0.2, color = NA) +
    geom_line(aes(x = rho, y = NDE_median, color = path), linetype = "dashed", linewidth = 1) +
    geom_ribbon(aes(x = rho, ymin = NDE_lo95, ymax = NDE_hi95, fill = path), alpha = 0.1, color = NA) +
    labs(x = expression(rho ~ "(Residual confounding)"),
         y = "Effect",
         title = "Sensitivity Analysis: NIE (solid) and NDE (dashed)") +
    theme_minimal(base_size = 14) +
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme(legend.title = element_blank()) +
    facet_wrap(~path)
  
  list(tibble = sens_tbl, plot = p)
}



