# ============================================================================
# src/helper.R
#
#   rhat_by_dataset()           per-dataset convergence for brm_multiple fits
#   causal_mediation_summary()  counterfactual mediation by g-computation
#   causal_mediation_summary_bl()  the same, with baseline cognition, ECog
#                               and CDR moving with the exposure (reserve held fixed)
#
# How the mediation is computed (rewritten):
#
#   Earlier versions drew M1 and M2 with posterior_predict and then averaged
#   them against every outcome draw. That had two problems:
#     - M1, M2 and Y each used their own random set of posterior draws, so a
#       mediator value and the outcome it fed were never from the same
#       posterior sample;
#     - averaging over mediator draws inside each outcome draw cancelled out
#       the uncertainty in the mediator-model parameters, so intervals for
#       indirect effects reflected the outcome model only and were too narrow.
#
#   Now, for each posterior draw s:
#     1. take the M1, M2 and Y parameters all from draw s;
#     2. simulate n_mc mediator values from draw s's mediator models;
#     3. average E[Y] over those simulated values, using draw s's outcome
#        model.
#   That gives one value per effect per posterior draw, with uncertainty from
#   all three equations. Because one set of draw_ids can be shared across
#   reference profiles, contrasts between profiles (e.g. MCI minus CN) are
#   taken draw by draw and are valid.
#
#   It is also fast. The mediators enter the M2 and Y linear predictors
#   linearly (no mediator interactions in the current models), so each
#   equation needs only a handful of posterior_linpred calls at one covariate
#   profile; the simulation itself is matrix arithmetic. A check stops the
#   function if that linearity ever stops holding, e.g. if a mediator
#   interaction is added to a model.
#
# Path-specific effects (sequential decomposition; they sum exactly to TE):
#   Notation: M2(a, a') = M2 under exposure a, with M1 set to M1(a').
#     NDE       Y(a1, M1(a0), M2(a0,a0)) - Y(a0, M1(a0), M2(a0,a0))
#     NIE_M2    Y(a1, M1(a0), M2(a1,a0)) - Y(a1, M1(a0), M2(a0,a0))   A->M2->Y
#     NIE_M1M2  Y(a1, M1(a0), M2(a1,a1)) - Y(a1, M1(a0), M2(a1,a0))   A->M1->M2->Y
#     NIE_M1    Y(a1, M1(a1), M2(a1,a1)) - Y(a1, M1(a0), M2(a1,a1))   A->M1->Y
#     NIE       = NIE_M2 + NIE_M1M2 + NIE_M1 = TE - NDE
#   The order of the decomposition is a choice and should be stated in the
#   Methods. The previous NIE_M2 used M2(a1, a1) and so double-counted the
#   serial path; this version separates them.
#
# Reserve cells (models with both baseline cognition and baseline ECog):
#   Functional reserve is ECog relative to what brain, demographics AND
#   cognition predict. So when cognitive reserve is raised, the ECog that
#   counts as "average functional reserve" rises with it, by beta, the slope
#   of baseline ECog on baseline cognition. Each cell sets
#     VMEFT0blom = VMEFT0blom_nat + CR * cr_unit
#     ECogT0blom = ECogT0blom_nat + fr_on_cr * CR * cr_unit + FR * fr_unit
#   With the defaults (fr_on_cr = 0, units = 1), cells are as before: raising
#   cognition holds ECog fixed, which is high cognitive reserve with LOW
#   functional reserve. Pass fr_on_cr = beta for cells that match the
#   definitions. Cells with CR = 0 are identical either way.
# ============================================================================


# ---- Convergence for brm_multiple -----------------------------------------
# The combined fit stacks chains in dataset order: chains 1..n_ch are dataset
# 1, the next n_ch are dataset 2, and so on. Check posterior::nchains(fit)
# equals n_imp * n_ch before trusting the grouping.

rhat_by_dataset <- function(fit, n_imp = 100, n_ch = 4) {
  dr   <- posterior::as_draws_array(fit)
  stopifnot(posterior::nchains(dr) == n_imp * n_ch)
  pars <- grep("^(b_|sd_|cor_|sigma_|phi_)", posterior::variables(dr), value = TRUE)
  rh <- sapply(seq_len(n_imp), function(m) {
    ch <- ((m - 1) * n_ch + 1):(m * n_ch)
    posterior::summarise_draws(
      posterior::subset_draws(dr, variable = pars, chain = ch), "rhat")$rhat
  })
  rownames(rh) <- pars
  rh                                            # parameters x datasets
}


# ---- Counterfactual mediation --------------------------------------------
#
# Arguments
#   brms_model       fitted model (brmsfit or brm_multiple)
#   W_ref            ONE-row reference profile. Must contain VMEFT0blom_nat
#                    and ECogT0blom_nat (CR/FR are added to these), every
#                    covariate in the model, and the weights and subset()
#                    columns that brms validates in newdata.
#   a0, a1           exposure contrast on the Blom scale
#   CRFR             grid of reserve shifts. For a model without an
#                    ECogT0blom term, pass FR = 0 only.
#   draw_ids         posterior draws to use. Pass the SAME vector to every
#                    call on a given model, so that contrasts between
#                    reference profiles are taken draw by draw.
#   draw_n           used only if draw_ids is NULL
#   n_mc             simulated mediator values per posterior draw
#   trials,
#   scaling_fct      E[Y] on the reporting scale = trials * mu * scaling_fct.
#                    beta_binomial on 0-36 -> CDR-SB: trials = 36, 0.5.
#   fr_on_cr         beta: slope of baseline ECog on baseline cognition,
#                    holding exposure and demographics (see the header).
#                    0 = old behaviour. Ignored in effect when CR = 0.
#   cr_unit, fr_unit size of a 1-unit CR / FR shift on the Blom scale. 1 =
#                    1 SD of the measure (old behaviour); pass residual SDs
#                    to express each reserve in its own SD.
#   mediator_levels  fixed mediator values (on the mediator scale) for the
#                    CDE and interaction contrasts
#   seed             fixes the simulated mediator noise; using the same seed
#                    for every call gives common random numbers across
#                    profiles and cells, which reduces Monte Carlo noise in
#                    contrasts

causal_mediation_summary <- function(brms_model, W_ref, a0 = 0, a1 = 1,
                                     CRFR = expand.grid(CR = 0, FR = 0),
                                     draw_ids = NULL, draw_n = 1000,
                                     n_mc = 500,
                                     exposure = "USIntT0blom",
                                     m1 = "VMEFIntT1blom",
                                     m2 = "ECogIntT2blom",
                                     y  = "cdr36",
                                     trials = 36, scaling_fct = 0.5,
                                     fr_on_cr = 0, cr_unit = 1, fr_unit = 1,
                                     mediator_levels = c(-1, 1),
                                     seed = 2026) {
  
  stopifnot(nrow(W_ref) == 1,
            all(c("VMEFT0blom_nat", "ECogT0blom_nat") %in% names(W_ref)))
  
  if (is.null(draw_ids)) draw_ids <- sample(brms::ndraws(brms_model), draw_n)
  S <- length(draw_ids)
  
  # Residual SDs of the two Gaussian mediator models, for the same draws
  sig <- posterior::subset_draws(
    posterior::as_draws_matrix(brms_model,
                               variable = paste0("sigma_", c(m1, m2))),
    draw = draw_ids)
  sig1 <- as.vector(sig[, paste0("sigma_", m1)])
  sig2 <- as.vector(sig[, paste0("sigma_", m2)])
  
  # Standard-normal noise, shared across cells via the seed
  set.seed(seed)
  Z1 <- matrix(rnorm(S * n_mc), S, n_mc)
  Z2 <- matrix(rnorm(S * n_mc), S, n_mc)
  
  m_lo <- mediator_levels[1]; m_hi <- mediator_levels[2]
  effect_draws <- vector("list", nrow(CRFR))
  med_results  <- NULL
  
  for (k in seq_len(nrow(CRFR))) {
    
    CR <- CRFR$CR[k]; FR <- CRFR$FR[k]
    names(effect_draws)[k] <- paste0("CR", CR, "_FR", FR)
    
    W <- W_ref
    W$VMEFT0blom <- W$VMEFT0blom_nat + CR * cr_unit
    W$ECogT0blom <- W$ECogT0blom_nat + fr_on_cr * CR * cr_unit + FR * fr_unit
    
    # Linear predictor (one value per posterior draw) at profile W, with the
    # exposure, mediators and T3 set as given
    L <- function(resp, a, v1 = 0, v2 = 0) {
      nd <- W
      nd[[exposure]] <- a; nd[[m1]] <- v1; nd[[m2]] <- v2; nd$T3 <- 0
      as.vector(brms::posterior_linpred(brms_model, newdata = nd, resp = resp,
                                        re_formula = NA, draw_ids = draw_ids))
    }
    
    # M1 equation: mean under each exposure level
    mu1_0 <- L(m1, a0)
    mu1_1 <- L(m1, a1)
    
    # M2 equation: intercept under each exposure level, slope on M1
    m2_0  <- L(m2, a0)
    m2_1  <- L(m2, a1)
    m2_b  <- L(m2, a0, v1 = 1) - m2_0
    
    # Y equation (logit scale): intercept under each exposure, slopes on M1, M2
    y_0   <- L(y, a0)
    y_1   <- L(y, a1)
    y_b1  <- L(y, a0, v1 = 1) - y_0
    y_b2  <- L(y, a0, v2 = 1) - y_0
    
    # Linearity checks: the shortcut above is exact only if mediators enter
    # linearly and do not interact with the exposure or with each other
    tol <- 1e-6
    stopifnot(
      max(abs(L(m2, a1, v1 = 2) - m2_1 - 2 * m2_b)) < tol,
      max(abs(L(y,  a1, v1 = 2, v2 = 2) - y_1 - 2 * y_b1 - 2 * y_b2)) < tol)
    
    # Simulated mediators (S x n_mc); row s uses posterior draw s throughout
    M1_0  <- mu1_0 + sig1 * Z1                 # M1(a0)
    M1_1  <- mu1_1 + sig1 * Z1                 # M1(a1)
    M2_00 <- m2_0 + m2_b * M1_0 + sig2 * Z2    # M2(a0, a0)
    M2_10 <- m2_1 + m2_b * M1_0 + sig2 * Z2    # M2(a1, a0)
    M2_11 <- m2_1 + m2_b * M1_1 + sig2 * Z2    # M2(a1, a1)
    
    # E[Y] on the reporting scale, averaged over simulated mediators
    EY <- function(y_int, M1, M2) {
      p <- plogis(y_int + y_b1 * M1 + y_b2 * M2) * trials * scaling_fct
      if (is.null(dim(p))) p else rowMeans(p)
    }
    
    Y_0_00  <- EY(y_0, M1_0, M2_00)
    Y_1_00  <- EY(y_1, M1_0, M2_00)
    Y_1_010 <- EY(y_1, M1_0, M2_10)
    Y_1_011 <- EY(y_1, M1_0, M2_11)
    Y_1_11  <- EY(y_1, M1_1, M2_11)
    
    TE        <- Y_1_11  - Y_0_00
    NDE       <- Y_1_00  - Y_0_00
    NIE_M2    <- Y_1_010 - Y_1_00
    NIE_M1M2  <- Y_1_011 - Y_1_010
    NIE_M1    <- Y_1_11  - Y_1_011
    NIE       <- TE - NDE
    PropMedNIE <- NIE / TE   # unstable draw-by-draw when TE is near zero
    stopifnot(max(abs(TE - (NDE + NIE_M2 + NIE_M1M2 + NIE_M1))) < 1e-8)
    
    # Mediators fixed at m_lo / m_hi (no simulation needed)
    Yf <- function(y_int, v1, v2) EY(y_int, v1, v2)
    CDE_lo <- Yf(y_1, m_lo, m_lo) - Yf(y_0, m_lo, m_lo)
    CDE_hi <- Yf(y_1, m_hi, m_hi) - Yf(y_0, m_hi, m_hi)
    YxM1   <- (Yf(y_1, m_hi, m_lo) - Yf(y_0, m_hi, m_lo)) - CDE_lo
    YxM2   <- (Yf(y_1, m_lo, m_hi) - Yf(y_0, m_lo, m_hi)) - CDE_lo
    M1xM2  <- (Yf(y_0, m_hi, m_hi) - Yf(y_0, m_lo, m_hi)) -
      (Yf(y_0, m_hi, m_lo) - Yf(y_0, m_lo, m_lo))
    
    eff <- list(TE = TE, NDE = NDE, NIE = NIE, PropMedNIE = PropMedNIE,
                NIE_M1 = NIE_M1, NIE_M2 = NIE_M2, NIE_M1M2 = NIE_M1M2,
                CDE_lo = CDE_lo, CDE_hi = CDE_hi,
                YxM1 = YxM1, YxM2 = YxM2, M1xM2 = M1xM2)
    effect_draws[[k]] <- eff
    
    med_results <- dplyr::bind_rows(
      med_results,
      tibble::tibble(
        Effect = names(eff),
        Median = vapply(eff, stats::median, numeric(1)),
        Low95  = vapply(eff, \(x) unname(quantile(x, .025)), numeric(1)),
        Hi95   = vapply(eff, \(x) unname(quantile(x, .975)), numeric(1)),
        n      = vapply(eff, length, integer(1)),
        CR = CR, FR = FR, a0 = a0, a1 = a1,
        fr_on_cr = fr_on_cr, cr_unit = cr_unit, fr_unit = fr_unit))
  }
  
  list(med_results = med_results, effect_draws = effect_draws,
       draw_ids = draw_ids, n_mc = n_mc, seed = seed,
       fr_on_cr = fr_on_cr, cr_unit = cr_unit, fr_unit = fr_unit)
}

# ---- Counterfactual mediation with baseline status moving with exposure ----
#
# causal_mediation_summary_bl() answers a different question from
# causal_mediation_summary(). The original holds baseline cognition, ECog and
# CDR at their reference values while the cortex is made 1 SD thinner. Under
# the residual definition of reserve, that gives the thinner-cortex person
# HIGHER reserve (same performance, worse brain): its total effect is the
# effect of atrophy not yet expressed in current performance.
#
# This version holds reserve fixed instead. When the exposure moves from a0
# to a1, the baseline variables move by the amount expected for that change
# in brain health:
#     L(a) = L(a0) + bl_slope * (a - a0)
# where bl_slope gives, per unit of exposure, the expected change in
# VMEFT0blom, ECogT0blom and CDRT0blom with demographics and reserve held
# fixed (estimated in the main script from the profile regressions). The
# slopes are point estimates; their uncertainty is not propagated.
#
# Baseline status is then an extra, earliest mediator. Decomposition:
#     TE      = Y(a1; L1) - Y(a0; L0)
#             = [Y(a1; L0) - Y(a0; L0)]          the original total effect
#             + [Y(a1; L1) - Y(a1; L0)]          NIE_BL: via baseline status
# The first bracket is decomposed exactly as in causal_mediation_summary()
# (NDE, NIE_M2, NIE_M1M2, NIE_M1, all with baseline at L0), so those effects
# are identical to the original function's. NIE_BL is the part of the cost of
# a thinner cortex that is already visible at the scan and carried forward.
# Order of decomposition: the paths not through baseline first (at L0), then
# the baseline path (at a1). State this in the Methods.
#
#     TE = NDE + NIE_M2 + NIE_M1M2 + NIE_M1 + NIE_BL
#     NIE = TE - NDE (all indirect paths, including NIE_BL)
#     TE_fixed = the original total effect, for comparison
#
# Arguments as causal_mediation_summary(), plus
#   bl_slope   named numeric vector, per unit of exposure, with names among
#              VMEFT0blom, ECogT0blom, CDRT0blom. Missing names are not moved.

causal_mediation_summary_bl <- function(brms_model, W_ref, a0 = 0, a1 = 1,
                                        bl_slope,
                                        CRFR = expand.grid(CR = 0, FR = 0),
                                        draw_ids = NULL, draw_n = 1000,
                                        n_mc = 500,
                                        exposure = "USIntT0blom",
                                        m1 = "VMEFIntT1blom",
                                        m2 = "ECogIntT2blom",
                                        y  = "cdr36",
                                        trials = 36, scaling_fct = 0.5,
                                        fr_on_cr = 0, cr_unit = 1, fr_unit = 1,
                                        seed = 2026) {
  
  stopifnot(nrow(W_ref) == 1,
            all(c("VMEFT0blom_nat", "ECogT0blom_nat", "CDRT0blom") %in% names(W_ref)),
            all(names(bl_slope) %in% c("VMEFT0blom", "ECogT0blom", "CDRT0blom")))
  
  if (is.null(draw_ids)) draw_ids <- sample(brms::ndraws(brms_model), draw_n)
  S <- length(draw_ids)
  
  sig <- posterior::subset_draws(
    posterior::as_draws_matrix(brms_model,
                               variable = paste0("sigma_", c(m1, m2))),
    draw = draw_ids)
  sig1 <- as.vector(sig[, paste0("sigma_", m1)])
  sig2 <- as.vector(sig[, paste0("sigma_", m2)])
  
  set.seed(seed)
  Z1 <- matrix(rnorm(S * n_mc), S, n_mc)
  Z2 <- matrix(rnorm(S * n_mc), S, n_mc)
  
  effect_draws <- vector("list", nrow(CRFR))
  med_results  <- NULL
  
  for (k in seq_len(nrow(CRFR))) {
    
    CR <- CRFR$CR[k]; FR <- CRFR$FR[k]
    names(effect_draws)[k] <- paste0("CR", CR, "_FR", FR)
    
    # Baseline at the reference exposure (L0) and at the contrast exposure (L1)
    W0 <- W_ref
    W0$VMEFT0blom <- W0$VMEFT0blom_nat + CR * cr_unit
    W0$ECogT0blom <- W0$ECogT0blom_nat + fr_on_cr * CR * cr_unit + FR * fr_unit
    W1 <- W0
    for (v in names(bl_slope)) W1[[v]] <- W0[[v]] + bl_slope[[v]] * (a1 - a0)
    
    L <- function(W, resp, a, v1 = 0, v2 = 0) {
      nd <- W
      nd[[exposure]] <- a; nd[[m1]] <- v1; nd[[m2]] <- v2; nd$T3 <- 0
      as.vector(brms::posterior_linpred(brms_model, newdata = nd, resp = resp,
                                        re_formula = NA, draw_ids = draw_ids))
    }
    
    # Linear-predictor pieces at a given baseline W
    pieces <- function(W) {
      p <- list(mu1_0 = L(W, m1, a0), mu1_1 = L(W, m1, a1),
                m2_0  = L(W, m2, a0), m2_1  = L(W, m2, a1),
                y_0   = L(W, y,  a0), y_1   = L(W, y,  a1))
      p$m2_b <- L(W, m2, a0, v1 = 1) - p$m2_0
      p$y_b1 <- L(W, y,  a0, v1 = 1) - p$y_0
      p$y_b2 <- L(W, y,  a0, v2 = 1) - p$y_0
      stopifnot(
        max(abs(L(W, m2, a1, v1 = 2) - p$m2_1 - 2 * p$m2_b)) < 1e-6,
        max(abs(L(W, y,  a1, v1 = 2, v2 = 2) - p$y_1 - 2 * p$y_b1 - 2 * p$y_b2)) < 1e-6)
      p
    }
    P0 <- pieces(W0)
    P1 <- pieces(W1)
    
    EY <- function(P, y_int, M1, M2)
      rowMeans(plogis(y_int + P$y_b1 * M1 + P$y_b2 * M2) * trials * scaling_fct)
    
    # Baseline at L0: the original decomposition
    M1_0  <- P0$mu1_0 + sig1 * Z1
    M1_1  <- P0$mu1_1 + sig1 * Z1
    M2_00 <- P0$m2_0 + P0$m2_b * M1_0 + sig2 * Z2
    M2_10 <- P0$m2_1 + P0$m2_b * M1_0 + sig2 * Z2
    M2_11 <- P0$m2_1 + P0$m2_b * M1_1 + sig2 * Z2
    
    Y_0_00  <- EY(P0, P0$y_0, M1_0, M2_00)
    Y_1_00  <- EY(P0, P0$y_1, M1_0, M2_00)
    Y_1_010 <- EY(P0, P0$y_1, M1_0, M2_10)
    Y_1_011 <- EY(P0, P0$y_1, M1_0, M2_11)
    Y_1_11  <- EY(P0, P0$y_1, M1_1, M2_11)
    
    # Exposure a1 everywhere, baseline at L1
    M1_1b  <- P1$mu1_1 + sig1 * Z1
    M2_11b <- P1$m2_1 + P1$m2_b * M1_1b + sig2 * Z2
    Y_1_11_L1 <- EY(P1, P1$y_1, M1_1b, M2_11b)
    
    NDE      <- Y_1_00  - Y_0_00
    NIE_M2   <- Y_1_010 - Y_1_00
    NIE_M1M2 <- Y_1_011 - Y_1_010
    NIE_M1   <- Y_1_11  - Y_1_011
    TE_fixed <- Y_1_11  - Y_0_00
    NIE_BL   <- Y_1_11_L1 - Y_1_11
    TE       <- Y_1_11_L1 - Y_0_00
    NIE      <- TE - NDE
    stopifnot(max(abs(TE - (NDE + NIE_M2 + NIE_M1M2 + NIE_M1 + NIE_BL))) < 1e-8)
    
    eff <- list(TE = TE, NDE = NDE, NIE = NIE, NIE_BL = NIE_BL,
                NIE_M1 = NIE_M1, NIE_M2 = NIE_M2, NIE_M1M2 = NIE_M1M2,
                TE_fixed = TE_fixed)
    effect_draws[[k]] <- eff
    
    med_results <- dplyr::bind_rows(
      med_results,
      tibble::tibble(
        Effect = names(eff),
        Median = vapply(eff, stats::median, numeric(1)),
        Low95  = vapply(eff, \(x) unname(quantile(x, .025)), numeric(1)),
        Hi95   = vapply(eff, \(x) unname(quantile(x, .975)), numeric(1)),
        n      = vapply(eff, length, integer(1)),
        CR = CR, FR = FR, a0 = a0, a1 = a1, fr_on_cr = fr_on_cr))
  }
  
  list(med_results = med_results, effect_draws = effect_draws,
       draw_ids = draw_ids, n_mc = n_mc, seed = seed,
       fr_on_cr = fr_on_cr, bl_slope = bl_slope)
}