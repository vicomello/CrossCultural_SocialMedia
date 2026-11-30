
################################################################################
# Bivariate CT-SEM: Social Media Use (sm_binary) & Wellbeing (spane_b)
#
# MODEL STRUCTURE:
#   Both sm_binary and spane_b are treated as manifest indicators of underlying
#   continuous latent processes (eta_sm, eta_spane). The DRIFT matrix captures
#   how these two processes co-evolve over continuous time.
#
# NOTE ON sm_binary:
#   sm_binary is 0/1 but is modelled here as a continuous latent process.
#   This is a Gaussian approximation — defensible because SM use reflects an
#   underlying continuous propensity, but technically misspecified.
#   To partially correct for this, we FIX merror_sm = p*(1-p), the Bernoulli
#   variance, rather than freely estimating it (which would be meaningless).
################################################################################

library(tidyverse)
data_jap <- read.csv("data/japan_clean.csv")
data_can <- read.csv("data/canada_clean.csv")

# ==============================================================================
# 4. Data diagnostics
# ==============================================================================

# 1. Base rates of SM use
mean(data_jap$sm_binary, na.rm = TRUE)
mean(data_can$sm_binary, na.rm = TRUE)

# 2. Time intervals
# Time intervals within person
library(dplyr)

data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

# Lag-1 autocorrelation within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(sm_binary)) %>% ungroup() %>%
  summarise(r = cor(sm_binary, sm_lag, use = "complete.obs"))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(sm_binary)) %>% ungroup() %>%
  summarise(r = cor(sm_binary, sm_lag, use = "complete.obs"))

# Transition tables within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(sm_binary)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, sm_binary))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(sm_binary)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, sm_binary))

# ==============================================================================
# 4. COMPUTE BERNOULLI VARIANCE FOR merror_sm
# ==============================================================================
#
# WHY WE FIX merror_sm:
#   For a binary variable, the residual variance is not a free parameter —
#   it is constrained by the mean: Var(X) = p * (1 - p) for Bernoulli(p).
#   If we let ctsem freely estimate merror_sm it will absorb variance
#   arbitrarily and produce meaningless estimates.
#   Fixing it to the empirical Bernoulli variance is the best approximation
#   available within the Gaussian CT-SEM framework.
#
# INTERPRETATION:
#   merror_sm is fixed, not estimated. It represents measurement uncertainty
#   arising from the binary (0/1) nature of the SM use variable.

p_jap <- mean(data_jap$sm_binary, na.rm = TRUE)
p_can <- mean(data_can$sm_binary, na.rm = TRUE)

merror_sm_jap <- p_jap * (1 - p_jap)
merror_sm_can <- p_can * (1 - p_can)


# ==============================================================================
# 5. MODEL SPECIFICATION - UNIDIRECTIONAL MODEL
# ==============================================================================

build_model_univariate <- function(merror_sm_value) {
  ctModel(
    type          = "stanct",
    n.latent      = 1,
    n.manifest    = 1,
    manifestNames = "spane_b",
    latentNames   = "eta_spane",
    
    LAMBDA = matrix(1, nrow = 1, ncol = 1),
    
    DRIFT = matrix("drift_spane_spane", nrow = 1, ncol = 1),
    
    DIFFUSION = matrix("diff_spane", nrow = 1, ncol = 1),
    
    MANIFESTVAR = matrix("merror_spane", nrow = 1, ncol = 1),
    
    # sm_binary as exogenous time-dependent predictor
    n.TDpred     = 1,
    TDpredNames  = "sm_binary",
    TDPREDEFFECT = matrix("tdpred_sm_spane", nrow = 1, ncol = 1),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    CINT = matrix("cint_spane", nrow = 1, ncol = 1)
  )
}

fit_sm_spane_jap_uni <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_univariate(merror_sm_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_sm_spane_jap_uni, "result_unibivariate/rds/ctsem_sm_spaneb_japan_univariate.rds")

fit_can_uni <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_univariate(merror_sm_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_can_uni, "result_unibivariate/rds/ctsem_sm_spaneb_canada_univariate.rds")

# ==============================================================================
# 5. MODEL SPECIFICATION - BIVARIATE MODEL
# ==============================================================================
#
# DRIFT MATRIX — the heart of CT-SEM:
#
#   DRIFT = | drift_spane_spane   drift_spane_sm |
#           | drift_sm_spane      drift_sm_sm    |
#
#   Reading convention: rows = "predicted", columns = "predictor"
#
#   drift_spane_spane : auto-effect of spane_b on itself
#     → How quickly does wellbeing return to its attractor level?
#     → Expected to be NEGATIVE (mean reversion). The more negative,
#       the faster wellbeing returns to baseline.
#     → Half-life = log(2) / |drift_spane_spane|
#
#   drift_sm_sm : auto-effect of sm_binary on itself
#     → How quickly does SM-use propensity return to its attractor?
#     → Also expected to be NEGATIVE.
#
#   drift_spane_sm : cross-lagged effect of SM use → wellbeing
#     → KEY PARAMETER: does SM use predict subsequent wellbeing?
#     → Positive = SM use predicts higher wellbeing later
#     → Negative = SM use predicts lower wellbeing later
#     → 95% CI excluding 0 = credible effect
#
#   drift_sm_spane : cross-lagged effect of wellbeing → SM use
#     → Does current wellbeing predict subsequent SM use?
#     → This direction involves the binary outcome (see NOTE above).
#     → Interpret with caution.
#
# DIFFUSION:
#   Process noise — how much do the latent processes fluctuate
#   moment-to-moment beyond what is predicted by the DRIFT?
#   Larger = more unexplained within-person variability.
#
# CINT (continuous-time intercept):
#   Set to "auto" — freely estimated attractor level for each process.
#   This is the equilibrium value each process tends toward over time.
#   Analagous to an intercept in a regression.
#
# T0MEANS / T0VAR:
#   Initial state means and variance at time 0 (freely estimated).

build_model_bivariate <- function(merror_sm_value) {
  ctModel(
    type          = "stanct",
    n.latent      = 2,
    n.manifest    = 2,
    manifestNames = c("spane_b", "sm_binary"),
    latentNames   = c("eta_spane", "eta_sm"),
    
    # Identity loading matrix: each manifest = its latent process directly
    LAMBDA = diag(2),
    
    # Full 2x2 DRIFT: all four paths freely estimated
    DRIFT = matrix(c(
      "drift_spane_spane", "drift_spane_sm",
      "drift_sm_spane",    "drift_sm_sm"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # Diagonal diffusion (no cross-process noise)
    DIFFUSION = matrix(c(
      "diff_spane", 0,
      0,            "diff_sm"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # MANIFESTVAR:
    #   merror_spane: freely estimated (spane_b is continuous — no constraint needed)
    #   merror_sm:    FIXED to Bernoulli variance p*(1-p) — see Section 4
    MANIFESTVAR = matrix(c(
      "merror_spane", 0,
      0,              merror_sm_value   # numeric value, not a string = fixed parameter
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    # CINT = "auto": freely estimate the attractor level for each process
    CINT = matrix(c("cint_spane", "cint_sm"), nrow = 2, ncol = 1)
  )
}

fit_sm_spane_jap_bi <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_bivariate(merror_sm_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
saveRDS(fit_sm_spane_jap_bi, "result_unibivariate/rds/ctsem_sm_spaneb_japan_bivariate.rds")

fit_can_bi <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_bivariate(merror_sm_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
saveRDS(fit_can_bi, "result_unibivariate/rds/ctsem_sm_spaneb_canada_bivariate.rds")

# japan model had weird drift so now we will fit it with SM autodrift = -9

# build_model_bivariate2 <- function(merror_sm_value, drift_sm_sm = "drift_sm_sm") {
#   ctModel(
#     type          = "stanct",
#     n.latent      = 2,
#     n.manifest    = 2,
#     manifestNames = c("spane_b", "sm_binary"),
#     latentNames   = c("eta_spane", "eta_sm"),
#     LAMBDA = diag(2),
#     DRIFT = matrix(c(
#       "drift_spane_spane", "drift_spane_sm",
#       "drift_sm_spane",    drift_sm_sm
#     ), nrow = 2, ncol = 2, byrow = TRUE),
#     DIFFUSION = matrix(c(
#       "diff_spane", 0,
#       0,            "diff_sm"
#     ), nrow = 2, ncol = 2, byrow = TRUE),
#     MANIFESTVAR = matrix(c(
#       "merror_spane", 0,
#       0,              merror_sm_value
#     ), nrow = 2, ncol = 2, byrow = TRUE),
#     T0MEANS = "auto",
#     T0VAR   = "auto",
#     CINT = matrix(c("cint_spane", "cint_sm"), nrow = 2, ncol = 1)
#   )
# }
# 
# # Fix drift_sm_sm to -9
# fit_jap_bi_fixed <- ctStanFit(
#   datalong    = data_jap,
#   ctstanmodel = build_model_bivariate2(merror_sm_jap, drift_sm_sm = -9),
#   iter        = 2000,
#   chains      = 4,
#   cores       = 4,
#   verbose     = 1
# )
# 
# saveRDS(fit_jap_bi_fixed, "ctsem_bivariate_japan_drift_fixed.rds")


#To assess the robustness of the freely estimated SM use auto-effect (drift = −17.30), we conducted a profile likelihood analysis. 
#We re-estimated the model with the SM use auto-effect fixed at a range of values (−0.5 to −17) and compared the resulting log-likelihoods. 
#The log-likelihood improved steeply as the drift became more negative (from −0.5 to −3) but plateaued beyond −5, indicating that the data could not 
#meaningfully distinguish between moderately and extremely negative values. Using the standard profile likelihood criterion 
# (log-likelihood within 1.92 points of the maximum, corresponding to a chi-square threshold with 1 degree of freedom at p = .05), 
#we identified drift = −9 as the boundary of the 95% confidence region. That is, any auto-effect more negative than −9 produced a model fit statistically 
#indistinguishable from the freely estimated model. 
#We therefore re-estimated the full model with the SM use auto-effect fixed at −9 to evaluate whether the cross-lagged effects remained stable at this boundary value.

# 1. Check the log-likelihood at different fixed drift values
# This tells you whether -17 is a clear optimum or a flat region
# drifts <- c(-0.5, -1, -2, -3, -5, -10, -17)
# lls <- sapply(drifts, function(d) {
#   m <- build_model_fixed2(merror_sm_value = 0.2499, drift_sm_sm = d)
#   f <- ctStanFit(datalong = data_jap, ctstanmodel = m, optimize = TRUE, cores = 4)
#   f$stanfit$optimfit$value  # log-likelihood (or negative — check sign)
# })
# data.frame(drift = drifts, ll = lls)
# 
# drifts <- seq(-5, -10, by = -0.5)
# lls <- sapply(drifts, function(d) {
#   m <- build_model_fixed2(merror_sm_value = 0.2499, drift_sm_sm = d)
#   f <- ctStanFit(datalong = data_jap, ctstanmodel = m, optimize = TRUE, cores = 4)
#   f$stanfit$optimfit$value
# })
# data.frame(drift = drifts, ll = lls)
# 
# # Fix drift_sm_sm to -9
# model_jap_fixed <- build_model_fixed2(merror_sm_value = 0.2499, drift_sm_sm = -9) 
# # drift defined by trying a lot of different values and comparing log likelihood with the ll from the estimated drift of -17.
# # basically we want to know how robust the wellbeing-> effect is given different values of the sm drift
# 
# fit_jap_fixed <- ctStanFit(datalong = data_jap,
#                            ctstanmodel = model_jap_fixed,
#                            optimize = TRUE, cores = 4)
# summary(fit_jap_fixed)

# ==============================================================================
# 7. EXTRACT RESULTS INTO A TABLE
# ==============================================================================
#
# Parameters extracted:
#   - Four DRIFT parameters (auto-effects + cross-lagged)
#   - Two DIFFUSION parameters (process noise)
#   - merror_spane (freely estimated measurement error for wellbeing)
#   - merror_sm is FIXED — shown in table for completeness but marked as fixed
#   - Two CINT parameters (attractor levels)


extract_table_univariate <- function(fit, sample_label) {
  
  params <- summary(fit)$popmeans
  parmat <- summary(fit)$parmatrices
  
  gp <- function(name) {
    if (!name %in% rownames(params)) return(list(mean=NA, sd=NA, lo=NA, hi=NA))
    list(
      mean = params[name, "mean"],
      sd   = params[name, "sd"],
      lo   = params[name, "2.5%"],
      hi   = params[name, "97.5%"]
    )
  }
  
  gm <- function(mat, row, col) {
    idx <- parmat$matrix == mat & parmat$row == row & parmat$col == col
    if (!any(idx)) return(list(mean=NA, sd=NA, lo=NA, hi=NA))
    r <- parmat[idx, ]
    list(mean = r$Mean, sd = r$sd, lo = r[["2.5%"]], hi = r[["97.5%"]])
  }
  
  rows <- list(
    # DRIFT (1x1 — only auto-effect)
    list(name = "drift_spane_spane", label = "Auto-effect: wellbeing → wellbeing",
         interp = "Mean reversion speed for wellbeing. Expected negative: more negative = faster return to baseline."),
    # TDPREDEFFECT — this is the SM → wellbeing effect
    list(name = "tdpred_sm_spane",   label = "TDpred effect: SM use → wellbeing",
         interp = "KEY: Instantaneous effect of SM use on wellbeing. Positive = SM use associated with higher wellbeing at the same occasion."),
    # DIFFUSION
    list(name = "diff_spane",        label = "Diffusion: wellbeing",
         interp = "Unexplained moment-to-moment fluctuation in wellbeing beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_spane",      label = "Measurement error: wellbeing (free)",
         interp = "Gaussian measurement error for wellbeing. Freely estimated."),
    # CINT
    list(name = "cint_spane",        label = "Attractor level: wellbeing (CINT)",
         interp = "Equilibrium level wellbeing tends toward over time.")
  )
  
  tab <- do.call(rbind, lapply(rows, function(r) {
    v <- gp(r$name)
    credible <- if (!is.na(v$lo) & !is.na(v$hi)) {
      if (v$lo > 0 | v$hi < 0) "Yes" else "No"
    } else { NA }
    data.frame(
      Sample          = sample_label,
      Parameter       = r$name,
      Label           = r$label,
      Mean            = round(v$mean, 4),
      SD              = round(v$sd,   4),
      CI_2.5          = round(v$lo,   4),
      CI_97.5         = round(v$hi,   4),
      Credible_effect = credible,
      Interpretation  = r$interp,
      stringsAsFactors = FALSE
    )
  }))
  
  # T0MEANS (1x1)
  t0_rows <- list(
    list(mat="T0MEANS", r=1, c=1, param="T0MEANS_spaneb",
         label="T0 mean: wellbeing",
         interp="Average wellbeing at each person's first observation.")
  )
  
  # T0cov (1x1)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_spaneb",
         label="T0 variance: wellbeing",
         interp="Between-person variance in initial wellbeing levels.")
  )
  
  # MANIFEST MEANS (1x1)
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_spaneb",
         label="Manifest mean: wellbeing",
         interp="Expected observed mean of wellbeing across all observations.")
  )
  
  # dtDRIFT (1x1 — only auto-regressive)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_spaneb_spaneb",
         label="Discrete-time AR: wellbeing → wellbeing",
         interp="How much wellbeing at one beep predicts wellbeing at the next beep (at median time interval).")
  )
  
  all_mat_rows <- c(t0_rows, t0cov_rows, mm_rows, dt_rows)
  
  mat_tab <- do.call(rbind, lapply(all_mat_rows, function(r) {
    v <- gm(r$mat, r$r, r$c)
    credible <- if (!is.na(v$lo) & !is.na(v$hi)) {
      if (v$lo > 0 | v$hi < 0) "Yes" else "No"
    } else { NA }
    data.frame(
      Sample          = sample_label,
      Parameter       = r$param,
      Label           = r$label,
      Mean            = round(v$mean, 4),
      SD              = round(v$sd,   4),
      CI_2.5          = round(v$lo,   4),
      CI_97.5         = round(v$hi,   4),
      Credible_effect = credible,
      Interpretation  = r$interp,
      stringsAsFactors = FALSE
    )
  }))
  
  tab <- rbind(tab, mat_tab)
  rownames(tab) <- NULL
  return(tab)
}

extract_table_bivariate <- function(fit, merror_sm_fixed, sample_label) {
  
  params <- summary(fit)$popmeans
  parmat <- summary(fit)$parmatrices
  
  gp <- function(name) {
    if (!name %in% rownames(params)) return(list(mean=NA, sd=NA, lo=NA, hi=NA))
    list(
      mean = params[name, "mean"],
      sd   = params[name, "sd"],
      lo   = params[name, "2.5%"],
      hi   = params[name, "97.5%"]
    )
  }
  
  # Helper to pull from parmatrices by matrix name, row, col
  gm <- function(mat, row, col) {
    idx <- parmat$matrix == mat & parmat$row == row & parmat$col == col
    if (!any(idx)) return(list(mean=NA, sd=NA, lo=NA, hi=NA))
    r <- parmat[idx, ]
    list(mean = r$Mean, sd = r$sd, lo = r[["2.5%"]], hi = r[["97.5%"]])
  }
  
  rows <- list(
    # DRIFT
    list(name = "drift_spane_spane", label = "Auto-effect: wellbeing → wellbeing",
         interp = "Mean reversion speed for wellbeing. Expected negative: more negative = faster return to baseline."),
    list(name = "drift_sm_sm",       label = "Auto-effect: SM use → SM use",
         interp = "Mean reversion speed for SM-use propensity. Expected negative."),
    list(name = "drift_spane_sm",    label = "Cross-lagged: SM use → wellbeing",
         interp = "KEY: Does SM use predict subsequent wellbeing? Negative = SM use predicts lower wellbeing."),
    list(name = "drift_sm_spane",    label = "Cross-lagged: wellbeing → SM use",
         interp = "Does wellbeing predict subsequent SM use? Positive = higher wellbeing predicts more SM use."),
    # DIFFUSION
    list(name = "diff_spane",        label = "Diffusion: SPANE-B",
         interp = "Unexplained moment-to-moment fluctuation in wellbeing beyond drift."),
    list(name = "diff_sm",           label = "Diffusion: SM use",
         interp = "Unexplained moment-to-moment fluctuation in SM-use propensity beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_spane",      label = "Measurement error: wellbeing (free)",
         interp = "Gaussian measurement error for spane_b. Freely estimated."),
    # CINT
    list(name = "cint_spane",        label = "Attractor level: wellbeing (CINT)",
         interp = "Equilibrium level wellbeing tends toward over time."),
    list(name = "cint_sm",           label = "Attractor level: SM use (CINT)",
         interp = "Equilibrium level SM-use propensity tends toward over time.")
  )
  
  tab <- do.call(rbind, lapply(rows, function(r) {
    v <- gp(r$name)
    credible <- if (!is.na(v$lo) & !is.na(v$hi)) {
      if (v$lo > 0 | v$hi < 0) "Yes" else "No"
    } else { NA }
    data.frame(
      Sample          = sample_label,
      Parameter       = r$name,
      Label           = r$label,
      Mean            = round(v$mean, 4),
      SD              = round(v$sd,   4),
      CI_2.5          = round(v$lo,   4),
      CI_97.5         = round(v$hi,   4),
      Credible_effect = credible,
      Interpretation  = r$interp,
      stringsAsFactors = FALSE
    )
  }))
  
  # Fixed merror_sm
  tab <- rbind(tab, data.frame(
    Sample = sample_label, Parameter = "merror_sm",
    Label = "Measurement error: SM use (FIXED)",
    Mean = round(merror_sm_fixed, 4), SD = NA, CI_2.5 = NA, CI_97.5 = NA,
    Credible_effect = "Fixed",
    Interpretation = paste0("Fixed to Bernoulli variance p*(1-p) = ",
                            round(merror_sm_fixed, 4),
                            ". Not estimated — constrained by binary nature of SM use."),
    stringsAsFactors = FALSE
  ))
  
  # T0MEANS
  t0_rows <- list(
    list(mat="T0MEANS", r=1, c=1, param="T0MEANS_spaneb",
         label="T0 mean: wellbeing",
         interp="Average wellbeing at each person's first observation."),
    list(mat="T0MEANS", r=2, c=1, param="T0MEANS_sm",
         label="T0 mean: SM use",
         interp="Average SM use probability at each person's first observation.")
  )
  
  # T0cov (variances on diagonal)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_spaneb",
         label="T0 variance: wellbeing",
         interp="Between-person variance in initial wellbeing levels."),
    list(mat="T0cov", r=2, c=2, param="T0var_sm",
         label="T0 variance: SM use",
         interp="Between-person variance in initial SM use levels.")
  )
  
  # MANIFEST MEANS
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_spaneb",
         label="Manifest mean: wellbeing",
         interp="Expected observed mean of wellbeing across all observations."),
    list(mat="MANIFESTMEANS", r=2, c=1, param="manifestmean_sm",
         label="Manifest mean: SM use",
         interp="Expected observed proportion of SM use across all observations.")
  )
  
  # dtDRIFT (discrete-time equivalents)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_spaneb_spaneb",
         label="Discrete-time AR: wellbeing → wellbeing",
         interp="How much wellbeing at one beep predicts wellbeing at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=2, c=2, param="dtDRIFT_sm_sm",
         label="Discrete-time AR: SM use → SM use",
         interp="How much SM use at one beep predicts SM use at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=1, c=2, param="dtDRIFT_sm_spaneb",
         label="Discrete-time cross-lag: SM use → wellbeing",
         interp="Discrete-time effect of SM use on wellbeing at typical lag. Easier to interpret than continuous-time drift."),
    list(mat="dtDRIFT", r=2, c=1, param="dtDRIFT_spaneb_sm",
         label="Discrete-time cross-lag: wellbeing → SM use",
         interp="Discrete-time effect of wellbeing on SM use at typical lag.")
  )
  
  all_mat_rows <- c(t0_rows, t0cov_rows, mm_rows, dt_rows)
  
  mat_tab <- do.call(rbind, lapply(all_mat_rows, function(r) {
    v <- gm(r$mat, r$r, r$c)
    credible <- if (!is.na(v$lo) & !is.na(v$hi)) {
      if (v$lo > 0 | v$hi < 0) "Yes" else "No"
    } else { NA }
    data.frame(
      Sample          = sample_label,
      Parameter       = r$param,
      Label           = r$label,
      Mean            = round(v$mean, 4),
      SD              = round(v$sd,   4),
      CI_2.5          = round(v$lo,   4),
      CI_97.5         = round(v$hi,   4),
      Credible_effect = credible,
      Interpretation  = r$interp,
      stringsAsFactors = FALSE
    )
  }))
  
  tab <- rbind(tab, mat_tab)
  rownames(tab) <- NULL
  return(tab)
}

tab_jap_uni <- extract_table_univariate(fit_sm_spane_jap_uni, "Japan")
tab_can_uni <- extract_table_univariate(fit_can_uni, "Canada")

tab_jap_bi <- extract_table_bivariate(fit_sm_spane_jap_bi, merror_sm_jap, "Japan")
tab_can_bi <- extract_table_bivariate(fit_can_bi, merror_sm_can, "Canada")

#tab_jap_bi_fixed <- extract_table(fit_jap_bi_fixed, merror_sm_jap, "Japan")

write.csv(tab_jap_uni, file = "result_unibivariate/sm_spaneb_JAP_univariate.csv")
write.csv(tab_can_uni, file = "result_unibivariate/sm_spaneb_CAN_univariate.csv")

write.csv(tab_jap_bi, file = "result_unibivariate/sm_spaneb_JAP_bivariate.csv")
write.csv(tab_can_bi, file = "result_unibivariate/sm_spaneb_CAN_bivariate.csv")

