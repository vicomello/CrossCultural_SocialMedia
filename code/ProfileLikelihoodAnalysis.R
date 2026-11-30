library(tidyverse)
library(ctsem)

data_jap <- read.csv("data/japan_clean.csv")
data_can <- read.csv("data/canada_clean.csv")

# this file is a robustness check for some of the manuscript findings that had 
# extreme drift values or a low contrasting number of obs
# ==============================================================================
# PROFILE LIKELIHOOD ANALYSIS - SPANE
# ==============================================================================

# 1. General model builder: spane_b + any binary predictor
#    param_label = the name the predictor has inside your original fit's parameter names
#    (e.g., "creative" in "drift_spaneb_creative"). Check with rownames(summary(fit)$popmeans)
build_model <- function(predictor, merror_value, param_label = predictor,
                        fix_forward = NULL, fix_reverse = NULL) {
  forward <- if (is.null(fix_forward)) paste0("drift_spaneb_", param_label) else fix_forward
  reverse <- if (is.null(fix_reverse)) paste0("drift_", param_label, "_spaneb") else fix_reverse
  
  ctModel(
    type          = "stanct",
    n.latent      = 2,
    n.manifest    = 2,
    manifestNames = c("spane_b", predictor),
    latentNames   = c("eta_spaneb", paste0("eta_", param_label)),
    LAMBDA        = diag(2),
    DRIFT = matrix(c(
      "drift_spaneb_spaneb", forward,
      reverse,               paste0("drift_", param_label, "_", param_label)
    ), nrow = 2, ncol = 2, byrow = TRUE),
    DIFFUSION = matrix(c(
      "diff_spaneb", 0,
      0,             paste0("diff_", param_label)
    ), nrow = 2, ncol = 2, byrow = TRUE),
    MANIFESTVAR = matrix(c(
      "merror_spaneb", 0,
      0,               merror_value
    ), nrow = 2, ncol = 2, byrow = TRUE),
    T0MEANS = "auto",
    T0VAR   = "auto",
    CINT    = matrix(c("cint_spaneb", paste0("cint_", param_label)), nrow = 2, ncol = 1)
  )
}

# 2. MAP estimate and Hessian-based 95% interval from an existing fit
get_hessian <- function(fit, param_name) {
  pm <- summary(fit)$popmeans
  as.numeric(pm[param_name, c("mean", "2.5%", "97.5%")])
}

# 3. Profile both cross-effects (forward and reverse) for one predictor in one sample
#    Grid spans `width` half-widths of the Hessian interval on each side of the estimate
#    Each run is saved separately, so a crash doesn't lose earlier results
run_profile <- function(label, data, fit, predictor, merror,
                        param_label = predictor, width = 3, n_points = 25) {
  paths <- c(forward = paste0("drift_spaneb_", param_label),
             reverse = paste0("drift_", param_label, "_spaneb"))
  
  out <- lapply(names(paths), function(direction) {
    h <- get_hessian(fit, paths[direction])
    half_width <- (h[3] - h[2]) / 2
    grid <- seq(h[1] - width * half_width, h[1] + width * half_width, length.out = n_points)
    
    ll <- sapply(grid, function(v) {
      model <- if (direction == "forward") {
        build_model(predictor, merror, param_label, fix_forward = v)
      } else {
        build_model(predictor, merror, param_label, fix_reverse = v)
      }
      f <- ctStanFit(datalong = data, ctstanmodel = model,
                     cores = 4, verbose = 0, seed = 123)
      summary(f)$loglik   # if NULL in your ctsem version, use f$stanfit$optimfit$value
    })
    
    data.frame(analysis = label, direction = direction, value = grid, ll = ll,
               h_lower = h[2], h_upper = h[3])
  })
  
  res <- do.call(rbind, out)
  saveRDS(res, paste0("result_unibivariate/rds/profile_", label, ".rds"))
  res
}

# 4. Table comparing Hessian and profile 95% intervals
#    Profile interval = grid values within 1.92 log-likelihood units of the maximum
profile_summary <- function(res) {
  groups <- split(res, list(res$analysis, res$direction), drop = TRUE)
  do.call(rbind, lapply(groups, function(p) {
    inside <- p$value[p$ll >= max(p$ll) - 1.92]
    data.frame(analysis = p$analysis[1], direction = p$direction[1],
               hessian_lower = p$h_lower[1], hessian_upper = p$h_upper[1],
               profile_lower = min(inside),  profile_upper = max(inside))
  }))
}

#### COMMUNICATION PLATFORMS
# parameter names were saved differently for these models. 
# So we need to update the function to reflect these names:
run_profile <- function(label, data, fit, predictor, merror,
                        param_label, width = 3, n_points = 25) {
  paths <- c(forward = paste0("drift_spane_", param_label),
             reverse = paste0("drift_", param_label, "_spane"))
  
  out <- lapply(names(paths), function(direction) {
    h <- get_hessian(fit, paths[direction])
    half_width <- (h[3] - h[2]) / 2
    grid <- seq(h[1] - width * half_width, h[1] + width * half_width, length.out = n_points)
    
    ll <- sapply(grid, function(v) {
      model <- if (direction == "forward") {
        build_model(predictor, merror, param_label, fix_forward = v)
      } else {
        build_model(predictor, merror, param_label, fix_reverse = v)
      }
      f <- ctStanFit(datalong = data, ctstanmodel = model,
                     cores = 4, verbose = 0, seed = 123)
      summary(f)$loglik   # if NULL in your ctsem version, use f$stanfit$optimfit$value
    })
    
    data.frame(analysis = label, direction = direction, value = grid, ll = ll,
               h_lower = h[2], h_upper = h[3])
  })
  
  res <- do.call(rbind, out)
  saveRDS(res, paste0("result_unibivariate/rds/profile_", label, ".rds"))
  res
}

# Canada (not run)
p_can <- mean(data_can$communication_platforms, na.rm = TRUE)
merror_can_comm <- p_can * (1 - p_can)

fit_can_bi_commplatforms <- readRDS("result_unibivariate/rds/fit_cp_spane_can_bi.rds")
#summary(fit_can_bi_commplatforms)
commplatforms_results_can <- run_profile("communication_platforms_can", data_can, fit_can_bi_commplatforms, "communication_platforms", merror_can_comm, "sm")
profile_summary(commplatforms_results_can)
commplatforms_results_can$cutoff <- ave(commplatforms_results_can$ll, commplatforms_results_can$analysis, commplatforms_results_can$direction, FUN = max) - 1.92

ggplot(commplatforms_results_can, aes(value, ll)) +
  geom_line() +
  geom_point(size = 1) +
  geom_hline(aes(yintercept = cutoff), colour = "red") +
  geom_vline(aes(xintercept = h_lower), linetype = "dashed") +
  geom_vline(aes(xintercept = h_upper), linetype = "dashed") +
  facet_wrap(~ analysis + direction, scales = "free", ncol = 4) +
  labs(x = "Fixed value of cross-effect", y = "Log-likelihood")

# Japan
p_jap <- mean(data_jap$communication_platforms, na.rm = TRUE)
merror_jap_comm <- p_jap * (1 - p_jap)

fit_jap_bi_commplatforms <- readRDS("result_unibivariate/rds/fit_cp_spane_jap_bi.rds")
#summary(fit_jap_bi_commplatforms)
commplatforms_results_jap <- run_profile("communication_platforms_jap", data_jap, fit_jap_bi_commplatforms, "communication_platforms", merror_jap_comm, "sm")
commplatforms_results_jap_wide <- run_profile("communication_platforms_jap", data_jap, fit_jap_bi_commplatforms,
                                              "communication_platforms", merror_jap_comm, "sm",
                                              width = 6)

profile_summary(commplatforms_results_jap)
profile_summary(commplatforms_results_jap_wide)
commplatforms_results_jap$cutoff <- ave(commplatforms_results_jap$ll, commplatforms_results_jap$analysis, commplatforms_results_jap$direction, FUN = max) - 1.92

ggplot(commplatforms_results_jap, aes(value, ll)) +
  geom_line() +
  geom_point(size = 1) +
  geom_hline(aes(yintercept = cutoff), colour = "red") +
  geom_vline(aes(xintercept = h_lower), linetype = "dashed") +
  geom_vline(aes(xintercept = h_upper), linetype = "dashed") +
  facet_wrap(~ analysis + direction, scales = "free", ncol = 4) +
  labs(x = "Fixed value of cross-effect", y = "Log-likelihood")

# ==============================================================================
# PROFILE LIKELIHOOD ANALYSIS - BELONGING
# ==============================================================================

# 1. General model builder: any outcome + any binary predictor
#    outcome       = column name of the outcome (e.g., "belonging")
#    outcome_label = name of the outcome inside the fit's parameter names (e.g., "belonging")
#    param_label   = name of the predictor inside the fit's parameter names (e.g., "creative")
build_model <- function(predictor, merror_value, outcome, outcome_label,
                        param_label = predictor, fix_forward = NULL, fix_reverse = NULL) {
  forward <- if (is.null(fix_forward)) paste0("drift_", outcome_label, "_", param_label) else fix_forward
  reverse <- if (is.null(fix_reverse)) paste0("drift_", param_label, "_", outcome_label) else fix_reverse
  
  ctModel(
    type          = "stanct",
    n.latent      = 2,
    n.manifest    = 2,
    manifestNames = c(outcome, predictor),
    latentNames   = c(paste0("eta_", outcome_label), paste0("eta_", param_label)),
    LAMBDA        = diag(2),
    DRIFT = matrix(c(
      paste0("drift_", outcome_label, "_", outcome_label), forward,
      reverse, paste0("drift_", param_label, "_", param_label)
    ), nrow = 2, ncol = 2, byrow = TRUE),
    DIFFUSION = matrix(c(
      paste0("diff_", outcome_label), 0,
      0, paste0("diff_", param_label)
    ), nrow = 2, ncol = 2, byrow = TRUE),
    MANIFESTVAR = matrix(c(
      paste0("merror_", outcome_label), 0,
      0, merror_value
    ), nrow = 2, ncol = 2, byrow = TRUE),
    T0MEANS = "auto",
    T0VAR   = "auto",
    CINT    = matrix(c(paste0("cint_", outcome_label), paste0("cint_", param_label)),
                     nrow = 2, ncol = 1)
  )
}

# 2. MAP estimate and Hessian-based 95% interval from an existing fit
get_hessian <- function(fit, param_name) {
  pm <- summary(fit)$popmeans
  as.numeric(pm[param_name, c("mean", "2.5%", "97.5%")])
}

# 3. Profile both cross-effects for one predictor, one outcome, one sample
#    Grid spans `width` half-widths of the Hessian interval on each side of the estimate
run_profile <- function(label, data, fit, predictor, merror, outcome, outcome_label,
                        param_label = predictor, width = 3, n_points = 25) {
  paths <- c(forward = paste0("drift_", outcome_label, "_", param_label),
             reverse = paste0("drift_", param_label, "_", outcome_label))
  
  out <- lapply(names(paths), function(direction) {
    h <- get_hessian(fit, paths[direction])
    half_width <- (h[3] - h[2]) / 2
    grid <- seq(h[1] - width * half_width, h[1] + width * half_width, length.out = n_points)
    
    ll <- sapply(grid, function(v) {
      model <- if (direction == "forward") {
        build_model(predictor, merror, outcome, outcome_label, param_label, fix_forward = v)
      } else {
        build_model(predictor, merror, outcome, outcome_label, param_label, fix_reverse = v)
      }
      f <- ctStanFit(datalong = data, ctstanmodel = model,
                     cores = 4, verbose = 0, seed = 123)
      summary(f)$loglik
    })
    
    data.frame(analysis = label, direction = direction, value = grid, ll = ll,
               h_lower = h[2], h_upper = h[3])
  })
  
  res <- do.call(rbind, out)
  saveRDS(res, paste0("result_unibivariate/rds/profile_", label, ".rds"))
  res
}

# 4. Hessian vs. profile 95% intervals (interpolated between grid points)
profile_summary <- function(res) {
  groups <- split(res, list(res$analysis, res$direction), drop = TRUE)
  do.call(rbind, lapply(groups, function(p) {
    fine   <- approx(p$value, p$ll, n = 2000)
    inside <- fine$x[fine$y >= max(p$ll) - 1.92]
    data.frame(analysis = p$analysis[1], direction = p$direction[1],
               hessian_lower = p$h_lower[1], hessian_upper = p$h_upper[1],
               profile_lower = min(inside),  profile_upper = max(inside))
  }))
}

# 5. Plot: profile curve, 1.92 cutoff (red), Hessian interval (dashed)
plot_profile <- function(res) {
  res$cutoff <- ave(res$ll, res$analysis, res$direction, FUN = max) - 1.92
  ggplot(res, aes(value, ll)) +
    geom_line() +
    geom_point(size = 1) +
    geom_hline(aes(yintercept = cutoff), colour = "red") +
    geom_vline(aes(xintercept = h_lower), linetype = "dashed") +
    geom_vline(aes(xintercept = h_upper), linetype = "dashed") +
    facet_wrap(~ analysis + direction, scales = "free", ncol = 4) +
    labs(x = "Fixed value of cross-effect", y = "Log-likelihood")
}

# 6. Measurement error for each binary predictor: Bernoulli variance p(1 - p)
merror <- function(x) { p <- mean(x, na.rm = TRUE); p * (1 - p) }
merror_can_comm     <- merror(data_can$communication_platforms)
merror_jap_comm     <- merror(data_jap$communication_platforms)

# ==============================================================================
# 7. BELONGING
#    Replace fit object names and labels with those in your belonging fits
# ==============================================================================


#### COMMUNICATION PLATFORMS — Canada
#    These fits use different parameter names (e.g., "sm" for the predictor); set labels to match
fit_can_bi_commplatforms_bel <- readRDS("result_unibivariate/rds/fit_cp_belonging_can_bi.rds")
bel_comm_can <- run_profile("communication_platforms_can_belonging", data_can,
                            fit_can_bi_commplatforms_bel, "communication_platforms", merror_can_comm,
                            outcome = "belonging", outcome_label = "belonging", param_label = "sm")
profile_summary(bel_comm_can)
plot_profile(bel_comm_can)




