################################################################################
# Bivariate CT-SEM: Social Media Use (interacted_binary) & belonging (spane_n)
#
# MODEL STRUCTURE:
#   Both interacted_binary and spane_n are treated as manifest indicators of underlying
#   continuous latent processes (eta_sm, eta_spane). The DRIFT matrix captures
#   how these two processes co-evolve over continuous time.
#
# NOTE ON interacted_binary:
#   interacted_binary is 0/1 but is modelled here as a continuous latent process.
#   This is a Gaussian approximation — defensible because Social interaction reflects an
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

# 1. Base rates of Social interaction
mean(data_jap$interacted_binary, na.rm = TRUE)
mean(data_can$interacted_binary, na.rm = TRUE)

# 2. Time intervals
# Time intervals within person
library(dplyr)

data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(dt = time - lag(time)) %>% pull(dt) %>% summary()

# Lag-1 autocorrelation within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(interacted_binary)) %>% ungroup() %>%
  summarise(r = cor(interacted_binary, sm_lag, use = "complete.obs"))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(interacted_binary)) %>% ungroup() %>%
  summarise(r = cor(interacted_binary, sm_lag, use = "complete.obs"))

# Transition tables within person
data_jap %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(interacted_binary)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, interacted_binary))

data_can %>% group_by(id) %>% arrange(time) %>%
  mutate(sm_lag = lag(interacted_binary)) %>% ungroup() %>%
  filter(!is.na(sm_lag)) %>% with(table(sm_lag, interacted_binary))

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
#   merror_si is fixed, not estimated. It represents measurement uncertainty
#   arising from the binary (0/1) nature of the Social interaction variable.

p_jap <- mean(data_jap$interacted_binary, na.rm = TRUE)
p_can <- mean(data_can$interacted_binary, na.rm = TRUE)

merror_si_jap <- p_jap * (1 - p_jap)
merror_si_can <- p_can * (1 - p_can)


# ==============================================================================
# 5. MODEL SPECIFICATION - UNIDIRECTIONAL MODEL SPANE POSITIVE
# ==============================================================================

build_model_univariate <- function(merror_si_value) {
  ctModel(
    type          = "stanct",
    n.latent      = 1,
    n.manifest    = 1,
    manifestNames = "belonging",
    latentNames   = "eta_belong",
    
    LAMBDA = matrix(1, nrow = 1, ncol = 1),
    
    DRIFT = matrix("drift_belong_belong", nrow = 1, ncol = 1),
    
    DIFFUSION = matrix("diff_belong", nrow = 1, ncol = 1),
    
    MANIFESTVAR = matrix("merror_belong", nrow = 1, ncol = 1),
    
    # interacted_binary as exogenous time-dependent predictor
    n.TDpred     = 1,
    TDpredNames  = "interacted_binary",
    TDPREDEFFECT = matrix("tdpred_si_belong", nrow = 1, ncol = 1),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    CINT = matrix("cint_belong", nrow = 1, ncol = 1)
  )
}

fit_jap_uni <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_univariate(merror_si_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_jap_uni, "result_unibivariate/rds/ctsem_interacted_belonging_japan_univariate.rds")

fit_can_uni <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_univariate(merror_si_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)

saveRDS(fit_can_uni, "result_unibivariate/rds/ctsem_interacted_belonging_canada_univariate.rds")

# ==============================================================================
# 5. MODEL SPECIFICATION - BIVARIATE MODEL
# ==============================================================================
#
# DRIFT MATRIX — the heart of CT-SEM:
#
#   DRIFT = | drift_belong_belong   drift_belong_si |
#           | drift_si_belong      drift_si_si    |
#
#   Reading convention: rows = "predicted", columns = "predictor"
#
#   drift_belong_belong : auto-effect of belong_n on itself
#     → How quickly does belonging return to its attractor level?
#     → Expected to be NEGATIVE (mean reversion). The more negative,
#       the faster belonging returns to baseline.
#     → Half-life = log(2) / |drift_belong_belong|
#
#   drift_si_si : auto-effect of interacted_binary on itself
#     → How quickly does SM-use propensity return to its attractor?
#     → Also expected to be NEGATIVE.
#
#   drift_belong_si : cross-lagged effect of Social interaction → belonging
#     → KEY PARAMETER: does Social interaction predict subsequent belonging?
#     → Positive = Social interaction predicts higher belonging later
#     → Negative = Social interaction predicts lower belonging later
#     → 95% CI excluding 0 = credible effect
#
#   drift_si_belong : cross-lagged effect of belonging → Social interaction
#     → Does current belonging predict subsequent Social interaction?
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

build_model_bivariate <- function(merror_si_value) {
  ctModel(
    type          = "stanct",
    n.latent      = 2,
    n.manifest    = 2,
    manifestNames = c("belonging", "interacted_binary"),
    latentNames   = c("eta_belong", "eta_si"),
    
    # Identity loading matrix: each manifest = its latent process directly
    LAMBDA = diag(2),
    
    # Full 2x2 DRIFT: all four paths freely estimated
    DRIFT = matrix(c(
      "drift_belong_belong", "drift_belong_si",
      "drift_si_belong",    "drift_si_si"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # Diagonal diffusion (no cross-process noise)
    DIFFUSION = matrix(c(
      "diff_belong", 0,
      0,            "diff_si"
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    # MANIFESTVAR:
    #   merror_belong: freely estimated (belong_n is continuous — no constraint needed)
    #   merror_si:    FIXED to Bernoulli variance p*(1-p) — see Section 4
    MANIFESTVAR = matrix(c(
      "merror_belong", 0,
      0,              merror_si_value   # numeric value, not a string = fixed parameter
    ), nrow = 2, ncol = 2, byrow = TRUE),
    
    T0MEANS = "auto",
    T0VAR   = "auto",
    
    # CINT = "auto": freely estimate the attractor level for each process
    CINT = matrix(c("cint_belong", "cint_si"), nrow = 2, ncol = 1)
  )
}

fit_jap_bi <- ctStanFit(
  datalong    = data_jap,
  ctstanmodel = build_model_bivariate(merror_si_jap),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
# summary(fit_jap_bi)
saveRDS(fit_jap_bi, "result_unibivariate/rds/ctsem_interacted_belonging_japan_bivariate_originaldrift.rds")

fit_can_bi <- ctStanFit(
  datalong    = data_can,
  ctstanmodel = build_model_bivariate(merror_si_can),
  iter        = 2000,
  chains      = 4,
  cores       = 4,
  verbose     = 1,
  seed        = 123,
  #optimize = FALSE, 
  #priors = TRUE
)
saveRDS(fit_can_bi, "result_unibivariate/rds/ctsem_interacted_belonging_canada_bivariate.rds")

# japan model had weird drift so now we will fit it with SM autodrift = -9

# build_model_bivariate2 <- function(merror_si_value, drift_si_si = "drift_si_si") {
#   ctModel(
#     type          = "stanct",
#     n.latent      = 2,
#     n.manifest    = 2,
#     manifestNames = c("belonging", "interacted_binary"),
#     latentNames   = c("eta_belong", "eta_si"),
#     LAMBDA = diag(2),
#     DRIFT = matrix(c(
#       "drift_belong_belong", "drift_belong_si",
#       "drift_si_belong",    drift_si_si
#     ), nrow = 2, ncol = 2, byrow = TRUE),
#     DIFFUSION = matrix(c(
#       "diff_belong", 0,
#       0,            "diff_si"
#     ), nrow = 2, ncol = 2, byrow = TRUE),
#     MANIFESTVAR = matrix(c(
#       "merror_belong", 0,
#       0,              merror_si_value
#     ), nrow = 2, ncol = 2, byrow = TRUE),
#     T0MEANS = "auto",
#     T0VAR   = "auto",
#     CINT = matrix(c("cint_belong", "cint_si"), nrow = 2, ncol = 1)
#   )
# }
# 
# # Fix drift_si_si to -9
# fit_jap_bi_fixed <- ctStanFit(
#   datalong    = data_jap,
#   ctstanmodel = build_model_bivariate2(merror_si_jap, drift_si_si = -9),
#   iter        = 2000,
#   chains      = 4,
#   cores       = 4,
#   verbose     = 1
# )
# 
# saveRDS(fit_jap_bi_fixed, "result_unibivariate/ctsem_interacted_belong_bivariate_japan.rds")


# ==============================================================================
# 7. EXTRACT RESULTS INTO A TABLE
# ==============================================================================
#
# Parameters extracted:
#   - Four DRIFT parameters (auto-effects + cross-lagged)
#   - Two DIFFUSION parameters (process noise)
#   - merror_belong (freely estimated measurement error for belonging)
#   - merror_si is FIXED — shown in table for completeness but marked as fixed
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
    list(name = "drift_belong_belong", label = "Auto-effect: belonging → belonging",
         interp = "Mean reversion speed for belonging. Expected negative: more negative = faster return to baseline."),
    # TDPREDEFFECT — this is the SM → belonging effect
    list(name = "tdpred_si_belong",   label = "TDpred effect: Social interaction → belonging",
         interp = "KEY: Instantaneous effect of Social interaction on belonging. Positive = Social interaction associated with higher belonging at the same occasion."),
    # DIFFUSION
    list(name = "diff_belong",        label = "Diffusion: belonging",
         interp = "Unexplained moment-to-moment fluctuation in belonging beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_belong",      label = "Measurement error: belonging (free)",
         interp = "Gaussian measurement error for belonging. Freely estimated."),
    # CINT
    list(name = "cint_belong",        label = "Attractor level: belonging (CINT)",
         interp = "Equilibrium level belonging tends toward over time.")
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
         label="T0 mean: belonging",
         interp="Average belonging at each person's first observation.")
  )
  
  # T0cov (1x1)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_belonging",
         label="T0 variance: belonging",
         interp="Between-person variance in initial belonging levels.")
  )
  
  # MANIFEST MEANS (1x1)
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_belonging",
         label="Manifest mean: belonging",
         interp="Expected observed mean of belonging across all observations.")
  )
  
  # dtDRIFT (1x1 — only auto-regressive)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_belonging_belonging",
         label="Discrete-time AR: belonging → belonging",
         interp="How much belonging at one beep predicts belonging at the next beep (at median time interval).")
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

extract_table_bivariate <- function(fit, merror_si_fixed, sample_label) {
  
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
    list(name = "drift_belong_belong", label = "Auto-effect: belonging → belonging",
         interp = "Mean reversion speed for belonging. Expected negative: more negative = faster return to baseline."),
    list(name = "drift_si_si",       label = "Auto-effect: Social interaction → Social interaction",
         interp = "Mean reversion speed for SM-use propensity. Expected negative."),
    list(name = "drift_belong_si",    label = "Cross-lagged: Social interaction → belonging",
         interp = "KEY: Does Social interaction predict subsequent belonging? Negative = Social interaction predicts lower belonging."),
    list(name = "drift_si_belong",    label = "Cross-lagged: belonging → Social interaction",
         interp = "Does belonging predict subsequent Social interaction? Positive = higher belonging predicts more Social interaction."),
    # DIFFUSION
    list(name = "diff_belong",        label = "Diffusion: belonging",
         interp = "Unexplained moment-to-moment fluctuation in belonging beyond drift."),
    list(name = "diff_si",           label = "Diffusion: Social interaction",
         interp = "Unexplained moment-to-moment fluctuation in SM-use propensity beyond drift."),
    # MEASUREMENT ERROR
    list(name = "merror_belong",      label = "Measurement error: belonging (free)",
         interp = "Gaussian measurement error for belong_n. Freely estimated."),
    # CINT
    list(name = "cint_belong",        label = "Attractor level: belonging (CINT)",
         interp = "Equilibrium level belonging tends toward over time."),
    list(name = "cint_si",           label = "Attractor level: Social interaction (CINT)",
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
  
  # Fixed merror_si
  tab <- rbind(tab, data.frame(
    Sample = sample_label, Parameter = "merror_si",
    Label = "Measurement error: Social interaction (FIXED)",
    Mean = round(merror_si_fixed, 4), SD = NA, CI_2.5 = NA, CI_97.5 = NA,
    Credible_effect = "Fixed",
    Interpretation = paste0("Fixed to Bernoulli variance p*(1-p) = ",
                            round(merror_si_fixed, 4),
                            ". Not estimated — constrained by binary nature of Social interaction."),
    stringsAsFactors = FALSE
  ))
  
  # T0MEANS
  t0_rows <- list(
    list(mat="T0MEANS", r=1, c=1, param="T0MEANS_belonging",
         label="T0 mean: belonging",
         interp="Average belonging at each person's first observation."),
    list(mat="T0MEANS", r=2, c=1, param="T0MEANS_si",
         label="T0 mean: Social interaction",
         interp="Average Social interaction probability at each person's first observation.")
  )
  
  # T0cov (variances on diagonal)
  t0cov_rows <- list(
    list(mat="T0cov", r=1, c=1, param="T0var_belonging",
         label="T0 variance: belonging",
         interp="Between-person variance in initial belonging levels."),
    list(mat="T0cov", r=2, c=2, param="T0var_si",
         label="T0 variance: Social interaction",
         interp="Between-person variance in initial Social interaction levels.")
  )
  
  # MANIFEST MEANS
  mm_rows <- list(
    list(mat="MANIFESTMEANS", r=1, c=1, param="manifestmean_belonging",
         label="Manifest mean: belonging",
         interp="Expected observed mean of belonging across all observations."),
    list(mat="MANIFESTMEANS", r=2, c=1, param="manifestmean_si",
         label="Manifest mean: Social interaction",
         interp="Expected observed proportion of Social interaction across all observations.")
  )
  
  # dtDRIFT (discrete-time equivalents)
  dt_rows <- list(
    list(mat="dtDRIFT", r=1, c=1, param="dtDRIFT_belonging_belonging",
         label="Discrete-time AR: belonging → belonging",
         interp="How much belonging at one beep predicts belonging at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=2, c=2, param="dtDRIFT_si_si",
         label="Discrete-time AR: Social interaction → Social interaction",
         interp="How much Social interaction at one beep predicts Social interaction at the next beep (at median time interval)."),
    list(mat="dtDRIFT", r=1, c=2, param="dtDRIFT_si_belonging",
         label="Discrete-time cross-lag: Social interaction → belonging",
         interp="Discrete-time effect of Social interaction on belonging at typical lag. Easier to interpret than continuous-time drift."),
    list(mat="dtDRIFT", r=2, c=1, param="dtDRIFT_belonging_si",
         label="Discrete-time cross-lag: belonging → Social interaction",
         interp="Discrete-time effect of belonging on Social interaction at typical lag.")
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

tab_jap_uni <- extract_table_univariate(fit_jap_uni, "Japan")
tab_can_uni <- extract_table_univariate(fit_can_uni, "Canada")

tab_jap_bi <- extract_table_bivariate(fit_jap_bi, merror_si_jap, "Japan")
tab_can_bi <- extract_table_bivariate(fit_can_bi, merror_si_can, "Canada")
#tab_jap_bi_fixed <- extract_table_bivariate(fit_jap_bi_fixed, merror_si_jap, "Japan")



write.csv(tab_jap_uni, file = "result_unibivariate/interacted_belonging_JAP_univariate.csv")
write.csv(tab_can_uni, file = "result_unibivariate/interacted_belonging_CAN_univariate.csv")

write.csv(tab_can_bi, file = "result_unibivariate/interacted_belonging_CAN_bivariate.csv")
write.csv(tab_jap_bi, file = "result_unibivariate/interacted_belonging_JAP_bivariate_originaldrift.csv")

