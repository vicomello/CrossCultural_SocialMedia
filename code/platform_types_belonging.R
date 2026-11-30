################################################################################
# Bivariate CT-SEM: Social Media Use (communication_platforms) & Wellbeing (belonging_b)
#
# MODEL STRUCTURE:
#   Both communication_platforms and belonging_b are treated as manifest indicators of underlying
#   continuous latent processes (eta_sm, eta_belonging). The DRIFT matrix captures
#   how these two processes co-evolve over continuous time.
#
# NOTE ON communication_platforms:
#   communication_platforms is 0/1 but is modelled here as a continuous latent process.
#   This is a Gaussian approximation — defensible because SM use reflects an
#   underlying continuous propensity, but technically misspecified.
#   To partially correct for this, we FIX merror_sm = p*(1-p), the Bernoulli
#   variance, rather than freely estimating it (which would be meaningless).
################################################################################

library(tidyverse)
data_jap <- read.csv("data/japan_clean.csv")
data_can <- read.csv("data/canada_clean.csv")

# ==============================================================================
# COMMUNICATION PLATFORMS FIRST
# ==============================================================================

# ==============================================================================
# 4. Data diagnostics
# ==============================================================================

# 1. Base rates of SM use
mean(data_jap$communication_platforms, na.rm = TRUE)
mean(data_can$communication_platforms, na.rm = TRUE)

# 2. Time intervals
# Time intervals within person
library(dplyr)

data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

# Lag-1 autocorrelation within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(communication_platforms)) %>% ungroup() %>%
  summarise(r = cor(communication_platforms, sm_lag, use = "complete.obs"))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(communication_platforms)) %>% ungroup() %>%
  summarise(r = cor(communication_platforms, sm_lag, use = "complete.obs"))

# Transition tables within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(communication_platforms)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, communication_platforms))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(communication_platforms)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, communication_platforms))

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

p_cp_jap <- mean(data_jap$communication_platforms, na.rm = TRUE)
p_cp_can <- mean(data_can$communication_platforms, na.rm = TRUE)

merror_cp_jap <- p_cp_jap * (1 - p_cp_jap)
merror_cp_can <- p_cp_can * (1 - p_cp_can)


# ==============================================================================
# 5. MODEL SPECIFICATION - UNIDIRECTIONAL MODEL
# ==============================================================================

build_model_univariate <- function(merror_sm_value) {
  ctModel(
    type          = "stanct",
    n.latent      = 1,
    n.manifest    = 1,
    manifestNames = "belonging",
    latentNames   = "eta_belonging",
    
    LAMBDA = matrix(1, nrow = 1, ncol = 1),
    
    DRIFT = matrix("drift_belonging_belonging", nrow = 1, ncol = 1),
    
    DIFFUSION = matrix("diff_belonging", nrow = 1, ncol = 1),
    
    MANIFESTVAR = matrix("merror_belonging", nrow = 1, ncol = 1),
    
    # communication_platforms as exogenous time-dependent predictor
    n.TDpred     = 1,
    TDpredNames  = "communication_platforms",
    TDPREDEFFECT = matrix("tdpred_sm_belonging", nrow = 1, ncol = 1),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    CINT = matrix("cint_belonging", nrow = 1, ncol = 1)
  )
}

fit_cp_belonging_jap_uni <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_univariate(merror_cp_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_cp_belonging_jap_uni, "result_unibivariate/rds/fit_cp_belonging_jap_uni.rds")

fit_cp_belonging_can_uni <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_univariate(merror_cp_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_cp_belonging_can_uni, "result_unibivariate/rds/fit_cp_belonging_can_uni.rds")

# ==============================================================================
# 5. MODEL SPECIFICATION - BIVARIATE MODEL
# ==============================================================================
#
# DRIFT MATRIX — the heart of CT-SEM:
#
#   DRIFT = | drift_belonging_belonging   drift_belonging_sm |
#           | drift_sm_belonging      drift_sm_sm    |
#
#   Reading convention: rows = "predicted", columns = "predictor"
#
#   drift_belonging_belonging : auto-effect of belonging_b on itself
#     → How quickly does wellbeing return to its attractor level?
#     → Expected to be NEGATIVE (mean reversion). The more negative,
#       the faster wellbeing returns to baseline.
#     → Half-life = log(2) / |drift_belonging_belonging|
#
#   drift_sm_sm : auto-effect of communication_platforms on itself
#     → How quickly does SM-use propensity return to its attractor?
#     → Also expected to be NEGATIVE.
#
#   drift_belonging_sm : cross-lagged effect of SM use → wellbeing
#     → KEY PARAMETER: does SM use predict subsequent wellbeing?
#     → Positive = SM use predicts higher wellbeing later
#     → Negative = SM use predicts lower wellbeing later
#     → 95% CI excluding 0 = credible effect
#
#   drift_sm_belonging : cross-lagged effect of wellbeing → SM use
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
    manifestNames = c("belonging", "communication_platforms"),
    latentNames   = c("eta_belonging", "eta_sm"),
    
    # Identity loading matrix: each manifest = its latent process directly
    LAMBDA = diag(2),
    
    # Full 2x2 DRIFT: all four paths freely estimated
    DRIFT = matrix(c(
      "drift_belonging_belonging", "drift_belonging_sm",
      "drift_sm_belonging",    "drift_sm_sm"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # Diagonal diffusion (no cross-process noise)
    DIFFUSION = matrix(c(
      "diff_belonging", 0,
      0,            "diff_sm"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # MANIFESTVAR:
    #   merror_belonging: freely estimated (belonging_b is continuous — no constraint needed)
    #   merror_sm:    FIXED to Bernoulli variance p*(1-p) — see Section 4
    MANIFESTVAR = matrix(c(
      "merror_belonging", 0,
      0,              merror_sm_value   # numeric value, not a string = fixed parameter
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    # CINT = "auto": freely estimate the attractor level for each process
    CINT = matrix(c("cint_belonging", "cint_sm"), nrow = 2, ncol = 1)
  )
}

fit_cp_belonging_jap_bi <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_bivariate(merror_cp_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
saveRDS(fit_cp_belonging_jap_bi, "result_unibivariate/rds/fit_cp_belonging_jap_bi.rds")

fit_cp_belonging_can_bi <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_bivariate(merror_cp_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
saveRDS(fit_cp_belonging_can_bi, "result_unibivariate/rds/fit_cp_belonging_can_bi.rds")

# ==============================================================================
# 7. EXTRACT RESULTS INTO A TABLE
# ==============================================================================
#
# Parameters extracted:
#   - Four DRIFT parameters (auto-effects + cross-lagged)
#   - Two DIFFUSION parameters (process noise)
#   - merror_belonging (freely estimated measurement error for wellbeing)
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
    list(name = "drift_belonging_belonging", label = "Auto-effect: wellbeing → wellbeing",
         interp = "Mean reversion speed for wellbeing. Expected negative: more negative = faster return to baseline."),
    # TDPREDEFFECT — this is the SM → wellbeing effect
    list(name = "tdpred_sm_belonging",   label = "TDpred effect: SM use → wellbeing",
         interp = "KEY: Instantaneous effect of SM use on wellbeing. Positive = SM use associated with higher wellbeing at the same occasion."),
    # DIFFUSION
    list(name = "diff_belonging",        label = "Diffusion: wellbeing",
         interp = "Unexplained moment-to-moment fluctuation in wellbeing beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_belonging",      label = "Measurement error: wellbeing (free)",
         interp = "Gaussian measurement error for wellbeing. Freely estimated."),
    # CINT
    list(name = "cint_belonging",        label = "Attractor level: wellbeing (CINT)",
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
    list(mat="T0MEANS", r=1, c=1, param="T0MEANS_belonging",
         label="T0 mean: wellbeing",
         interp="Average wellbeing at each person's first observation.")
  )
  
  # T0cov (1x1)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_belonging",
         label="T0 variance: wellbeing",
         interp="Between-person variance in initial wellbeing levels.")
  )
  
  # MANIFEST MEANS (1x1)
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_belonging",
         label="Manifest mean: wellbeing",
         interp="Expected observed mean of wellbeing across all observations.")
  )
  
  # dtDRIFT (1x1 — only auto-regressive)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_belonging_belonging",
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
    list(name = "drift_belonging_belonging", label = "Auto-effect: wellbeing → wellbeing",
         interp = "Mean reversion speed for wellbeing. Expected negative: more negative = faster return to baseline."),
    list(name = "drift_sm_sm",       label = "Auto-effect: SM use → SM use",
         interp = "Mean reversion speed for SM-use propensity. Expected negative."),
    list(name = "drift_belonging_sm",    label = "Cross-lagged: SM use → wellbeing",
         interp = "KEY: Does SM use predict subsequent wellbeing? Negative = SM use predicts lower wellbeing."),
    list(name = "drift_sm_belonging",    label = "Cross-lagged: wellbeing → SM use",
         interp = "Does wellbeing predict subsequent SM use? Positive = higher wellbeing predicts more SM use."),
    # DIFFUSION
    list(name = "diff_belonging",        label = "Diffusion: belonging-B",
         interp = "Unexplained moment-to-moment fluctuation in wellbeing beyond drift."),
    list(name = "diff_sm",           label = "Diffusion: SM use",
         interp = "Unexplained moment-to-moment fluctuation in SM-use propensity beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_belonging",      label = "Measurement error: wellbeing (free)",
         interp = "Gaussian measurement error for belonging_b. Freely estimated."),
    # CINT
    list(name = "cint_belonging",        label = "Attractor level: wellbeing (CINT)",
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
    list(mat="T0MEANS", r=1, c=1, param="T0MEANS_belonging",
         label="T0 mean: wellbeing",
         interp="Average wellbeing at each person's first observation."),
    list(mat="T0MEANS", r=2, c=1, param="T0MEANS_sm",
         label="T0 mean: SM use",
         interp="Average SM use probability at each person's first observation.")
  )
  
  # T0cov (variances on diagonal)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_belonging",
         label="T0 variance: wellbeing",
         interp="Between-person variance in initial wellbeing levels."),
    list(mat="T0cov", r=2, c=2, param="T0var_sm",
         label="T0 variance: SM use",
         interp="Between-person variance in initial SM use levels.")
  )
  
  # MANIFEST MEANS
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_belonging",
         label="Manifest mean: wellbeing",
         interp="Expected observed mean of wellbeing across all observations."),
    list(mat="MANIFESTMEANS", r=2, c=1, param="manifestmean_sm",
         label="Manifest mean: SM use",
         interp="Expected observed proportion of SM use across all observations.")
  )
  
  # dtDRIFT (discrete-time equivalents)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_belonging_belonging",
         label="Discrete-time AR: wellbeing → wellbeing",
         interp="How much wellbeing at one beep predicts wellbeing at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=2, c=2, param="dtDRIFT_sm_sm",
         label="Discrete-time AR: SM use → SM use",
         interp="How much SM use at one beep predicts SM use at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=1, c=2, param="dtDRIFT_sm_belonging",
         label="Discrete-time cross-lag: SM use → wellbeing",
         interp="Discrete-time effect of SM use on wellbeing at typical lag. Easier to interpret than continuous-time drift."),
    list(mat="dtDRIFT", r=2, c=1, param="dtDRIFT_belonging_sm",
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

tab_jap_uni <- extract_table_univariate(fit_cp_belonging_jap_uni, "Japan")
tab_can_uni <- extract_table_univariate(fit_cp_belonging_can_uni, "Canada")

tab_jap_bi <- extract_table_bivariate(fit_cp_belonging_jap_bi, merror_cp_jap, "Japan")
tab_can_bi <- extract_table_bivariate(fit_cp_belonging_can_bi, merror_cp_can, "Canada")

#tab_jap_bi_fixed <- extract_table(fit_jap_bi_fixed, merror_cp_jap, "Japan")

write.csv(tab_jap_uni, file = "result_unibivariate/cp_belonging_JAP_univariate.csv")
write.csv(tab_can_uni, file = "result_unibivariate/cp_belonging_CAN_univariate.csv")

write.csv(tab_jap_bi, file = "result_unibivariate/cp_belonging_JAP_bivariate.csv")
write.csv(tab_can_bi, file = "result_unibivariate/cp_belonging_CAN_bivariate.csv")

#########################################################################################################################################################################

# ==============================================================================
# PUBLIC PLATFORMS
# ==============================================================================

# 1. Base rates of SM use
mean(data_jap$public_platforms, na.rm = TRUE)
mean(data_can$public_platforms, na.rm = TRUE)

# 2. Time intervals
# Time intervals within person
library(dplyr)

data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

# Lag-1 autocorrelation within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(public_platforms)) %>% ungroup() %>%
  summarise(r = cor(public_platforms, sm_lag, use = "complete.obs"))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(public_platforms)) %>% ungroup() %>%
  summarise(r = cor(public_platforms, sm_lag, use = "complete.obs"))

# Transition tables within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(public_platforms)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, public_platforms))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(public_platforms)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, public_platforms))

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

p_pp_jap <- mean(data_jap$public_platforms, na.rm = TRUE)
p_pp_can <- mean(data_can$public_platforms, na.rm = TRUE)

merror_pp_jap <- p_pp_jap * (1 - p_pp_jap)
merror_pp_can <- p_pp_can * (1 - p_pp_can)


# ==============================================================================
# 5. MODEL SPECIFICATION - UNIDIRECTIONAL MODEL
# ==============================================================================

build_model_univariate <- function(merror_sm_value) {
  ctModel(
    type          = "stanct",
    n.latent      = 1,
    n.manifest    = 1,
    manifestNames = "belonging",
    latentNames   = "eta_belonging",
    
    LAMBDA = matrix(1, nrow = 1, ncol = 1),
    
    DRIFT = matrix("drift_belonging_belonging", nrow = 1, ncol = 1),
    
    DIFFUSION = matrix("diff_belonging", nrow = 1, ncol = 1),
    
    MANIFESTVAR = matrix("merror_belonging", nrow = 1, ncol = 1),
    
    # public_platforms as exogenous time-dependent predictor
    n.TDpred     = 1,
    TDpredNames  = "public_platforms",
    TDPREDEFFECT = matrix("tdpred_sm_belonging", nrow = 1, ncol = 1),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    CINT = matrix("cint_belonging", nrow = 1, ncol = 1)
  )
}

fit_pp_belonging_jap_uni <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_univariate(merror_pp_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_pp_belonging_jap_uni, "result_unibivariate/rds/fit_pp_belonging_jap_uni.rds")

fit_pp_belonging_can_uni <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_univariate(merror_pp_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_pp_belonging_can_uni, "result_unibivariate/rds/fit_pp_belonging_can_uni.rds")

# ==============================================================================
# 5. MODEL SPECIFICATION - BIVARIATE MODEL
# ==============================================================================
#
# DRIFT MATRIX — the heart of CT-SEM:
#
#   DRIFT = | drift_belonging_belonging   drift_belonging_sm |
#           | drift_sm_belonging      drift_sm_sm    |
#
#   Reading convention: rows = "predicted", columns = "predictor"
#
#   drift_belonging_belonging : auto-effect of belonging_b on itself
#     → How quickly does wellbeing return to its attractor level?
#     → Expected to be NEGATIVE (mean reversion). The more negative,
#       the faster wellbeing returns to baseline.
#     → Half-life = log(2) / |drift_belonging_belonging|
#
#   drift_sm_sm : auto-effect of public_platforms on itself
#     → How quickly does SM-use propensity return to its attractor?
#     → Also expected to be NEGATIVE.
#
#   drift_belonging_sm : cross-lagged effect of SM use → wellbeing
#     → KEY PARAMETER: does SM use predict subsequent wellbeing?
#     → Positive = SM use predicts higher wellbeing later
#     → Negative = SM use predicts lower wellbeing later
#     → 95% CI excluding 0 = credible effect
#
#   drift_sm_belonging : cross-lagged effect of wellbeing → SM use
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
    manifestNames = c("belonging", "public_platforms"),
    latentNames   = c("eta_belonging", "eta_sm"),
    
    # Identity loading matrix: each manifest = its latent process directly
    LAMBDA = diag(2),
    
    # Full 2x2 DRIFT: all four paths freely estimated
    DRIFT = matrix(c(
      "drift_belonging_belonging", "drift_belonging_sm",
      "drift_sm_belonging",    "drift_sm_sm"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # Diagonal diffusion (no cross-process noise)
    DIFFUSION = matrix(c(
      "diff_belonging", 0,
      0,            "diff_sm"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # MANIFESTVAR:
    #   merror_belonging: freely estimated (belonging_b is continuous — no constraint needed)
    #   merror_sm:    FIXED to Bernoulli variance p*(1-p) — see Section 4
    MANIFESTVAR = matrix(c(
      "merror_belonging", 0,
      0,              merror_sm_value   # numeric value, not a string = fixed parameter
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    # CINT = "auto": freely estimate the attractor level for each process
    CINT = matrix(c("cint_belonging", "cint_sm"), nrow = 2, ncol = 1)
  )
}

fit_pp_belonging_jap_bi <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_bivariate(merror_pp_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
saveRDS(fit_pp_belonging_jap_bi, "result_unibivariate/rds/fit_pp_belonging_jap_bi.rds")

fit_pp_belonging_can_bi <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_bivariate(merror_pp_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
saveRDS(fit_pp_belonging_can_bi, "result_unibivariate/rds/fit_pp_belonging_can_bi.rds")

# ==============================================================================
# 7. EXTRACT RESULTS INTO A TABLE
# ==============================================================================
#
# Parameters extracted:
#   - Four DRIFT parameters (auto-effects + cross-lagged)
#   - Two DIFFUSION parameters (process noise)
#   - merror_belonging (freely estimated measurement error for wellbeing)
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
    list(name = "drift_belonging_belonging", label = "Auto-effect: wellbeing → wellbeing",
         interp = "Mean reversion speed for wellbeing. Expected negative: more negative = faster return to baseline."),
    # TDPREDEFFECT — this is the SM → wellbeing effect
    list(name = "tdpred_sm_belonging",   label = "TDpred effect: SM use → wellbeing",
         interp = "KEY: Instantaneous effect of SM use on wellbeing. Positive = SM use associated with higher wellbeing at the same occasion."),
    # DIFFUSION
    list(name = "diff_belonging",        label = "Diffusion: wellbeing",
         interp = "Unexplained moment-to-moment fluctuation in wellbeing beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_belonging",      label = "Measurement error: wellbeing (free)",
         interp = "Gaussian measurement error for wellbeing. Freely estimated."),
    # CINT
    list(name = "cint_belonging",        label = "Attractor level: wellbeing (CINT)",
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
    list(mat="T0MEANS", r=1, c=1, param="T0MEANS_belonging",
         label="T0 mean: wellbeing",
         interp="Average wellbeing at each person's first observation.")
  )
  
  # T0cov (1x1)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_belonging",
         label="T0 variance: wellbeing",
         interp="Between-person variance in initial wellbeing levels.")
  )
  
  # MANIFEST MEANS (1x1)
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_belonging",
         label="Manifest mean: wellbeing",
         interp="Expected observed mean of wellbeing across all observations.")
  )
  
  # dtDRIFT (1x1 — only auto-regressive)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_belonging_belonging",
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
    list(name = "drift_belonging_belonging", label = "Auto-effect: wellbeing → wellbeing",
         interp = "Mean reversion speed for wellbeing. Expected negative: more negative = faster return to baseline."),
    list(name = "drift_sm_sm",       label = "Auto-effect: SM use → SM use",
         interp = "Mean reversion speed for SM-use propensity. Expected negative."),
    list(name = "drift_belonging_sm",    label = "Cross-lagged: SM use → wellbeing",
         interp = "KEY: Does SM use predict subsequent wellbeing? Negative = SM use predicts lower wellbeing."),
    list(name = "drift_sm_belonging",    label = "Cross-lagged: wellbeing → SM use",
         interp = "Does wellbeing predict subsequent SM use? Positive = higher wellbeing predicts more SM use."),
    # DIFFUSION
    list(name = "diff_belonging",        label = "Diffusion: belonging-B",
         interp = "Unexplained moment-to-moment fluctuation in wellbeing beyond drift."),
    list(name = "diff_sm",           label = "Diffusion: SM use",
         interp = "Unexplained moment-to-moment fluctuation in SM-use propensity beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_belonging",      label = "Measurement error: wellbeing (free)",
         interp = "Gaussian measurement error for belonging_b. Freely estimated."),
    # CINT
    list(name = "cint_belonging",        label = "Attractor level: wellbeing (CINT)",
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
    list(mat="T0MEANS", r=1, c=1, param="T0MEANS_belonging",
         label="T0 mean: wellbeing",
         interp="Average wellbeing at each person's first observation."),
    list(mat="T0MEANS", r=2, c=1, param="T0MEANS_sm",
         label="T0 mean: SM use",
         interp="Average SM use probability at each person's first observation.")
  )
  
  # T0cov (variances on diagonal)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_belonging",
         label="T0 variance: wellbeing",
         interp="Between-person variance in initial wellbeing levels."),
    list(mat="T0cov", r=2, c=2, param="T0var_sm",
         label="T0 variance: SM use",
         interp="Between-person variance in initial SM use levels.")
  )
  
  # MANIFEST MEANS
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_belonging",
         label="Manifest mean: wellbeing",
         interp="Expected observed mean of wellbeing across all observations."),
    list(mat="MANIFESTMEANS", r=2, c=1, param="manifestmean_sm",
         label="Manifest mean: SM use",
         interp="Expected observed proportion of SM use across all observations.")
  )
  
  # dtDRIFT (discrete-time equivalents)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_belonging_belonging",
         label="Discrete-time AR: wellbeing → wellbeing",
         interp="How much wellbeing at one beep predicts wellbeing at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=2, c=2, param="dtDRIFT_sm_sm",
         label="Discrete-time AR: SM use → SM use",
         interp="How much SM use at one beep predicts SM use at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=1, c=2, param="dtDRIFT_sm_belonging",
         label="Discrete-time cross-lag: SM use → wellbeing",
         interp="Discrete-time effect of SM use on wellbeing at typical lag. Easier to interpret than continuous-time drift."),
    list(mat="dtDRIFT", r=2, c=1, param="dtDRIFT_belonging_sm",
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

tab_jap_uni <- extract_table_univariate(fit_pp_belonging_jap_uni, "Japan")
tab_can_uni <- extract_table_univariate(fit_pp_belonging_can_uni, "Canada")

tab_jap_bi <- extract_table_bivariate(fit_pp_belonging_jap_bi, merror_pp_jap, "Japan")
tab_can_bi <- extract_table_bivariate(fit_pp_belonging_can_bi, merror_pp_can, "Canada")

#tab_jap_bi_fixed <- extract_table(fit_jap_bi_fixed, merror_pp_jap, "Japan")

write.csv(tab_jap_uni, file = "result_unibivariate/pp_belonging_JAP_univariate.csv")
write.csv(tab_can_uni, file = "result_unibivariate/pp_belonging_CAN_univariate.csv")

write.csv(tab_jap_bi, file = "result_unibivariate/pp_belonging_JAP_bivariate.csv")
write.csv(tab_can_bi, file = "result_unibivariate/pp_belonging_CAN_bivariate.csv")
