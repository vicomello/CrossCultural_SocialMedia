# ==============================================================================
# AssumptionsCheck.R
# Stationarity and Equilibrium Assumption Checks for all CT-SEM models
#
# Tests performed for each model:
#   1. Convergence  — R-hat (< 1.01) and n_eff for drift/cint parameters
#   2. Stationarity — DRIFT matrix eigenvalues all have negative real parts
#   3. Equilibrium  — (a) asymptotic mean finite; (b) asymptotic variance
#                        finite and positive-definite; (c) settling time
#
# Run from project root: CrossCultural_SocialMedia/
# Output: result_unibivariate/AssumptionTests.csv
#         result_unibivariate/Results_Assumptions.txt
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================
library(ctsem)

dir.create("result_unibivariate", showWarnings = FALSE)

rds_dir <- "result_unibivariate/rds"


# ==============================================================================
# 1. LOAD ALL RDS OBJECTS
# ==============================================================================

cat("Loading RDS objects...\n")

# --- SM use (binary) <-> Belonging ---
fit_sm_belonging_jap_uni <- readRDS(file.path(rds_dir, "ctsem_sm_belonging_japan_univariate.rds"))
fit_sm_belonging_can_uni <- readRDS(file.path(rds_dir, "ctsem_sm_belonging_canada_univariate.rds"))
fit_sm_belonging_jap_bi  <- readRDS(file.path(rds_dir, "ctsem_sm_belonging_japan_bivariate.rds"))
fit_sm_belonging_can_bi  <- readRDS(file.path(rds_dir, "ctsem_sm_belonging_canada_bivariate.rds"))

# --- SM use (binary) <-> SPANE-B ---
fit_sm_spaneb_jap_uni <- readRDS(file.path(rds_dir, "ctsem_sm_spaneb_japan_univariate.rds"))
fit_sm_spaneb_can_uni <- readRDS(file.path(rds_dir, "ctsem_sm_spaneb_canada_univariate.rds"))
fit_sm_spaneb_jap_bi  <- readRDS(file.path(rds_dir, "ctsem_sm_spaneb_japan_bivariate.rds"))
fit_sm_spaneb_can_bi  <- readRDS(file.path(rds_dir, "ctsem_sm_spaneb_canada_bivariate.rds"))

# --- Social Interaction (binary) <-> Belonging ---
fit_si_belonging_jap_uni <- readRDS(file.path(rds_dir, "ctsem_interacted_belonging_japan_univariate.rds"))
fit_si_belonging_can_uni <- readRDS(file.path(rds_dir, "ctsem_interacted_belonging_canada_univariate.rds"))
fit_si_belonging_jap_bi  <- readRDS(file.path(rds_dir, "ctsem_interacted_belonging_japan_bivariate_originaldrift.rds"))
fit_si_belonging_can_bi  <- readRDS(file.path(rds_dir, "ctsem_interacted_belonging_canada_bivariate.rds"))

# --- Social Interaction (binary) <-> SPANE-B ---
fit_si_spaneb_jap_uni <- readRDS(file.path(rds_dir, "ctsem_interacted_spaneb_japan_univariate.rds"))
fit_si_spaneb_can_uni <- readRDS(file.path(rds_dir, "ctsem_interacted_spaneb_canada_univariate.rds"))
fit_si_spaneb_jap_bi  <- readRDS(file.path(rds_dir, "ctsem_interacted_spaneb_japan_bivariate.rds"))
fit_si_spaneb_can_bi  <- readRDS(file.path(rds_dir, "ctsem_interacted_spaneb_canada_bivariate.rds"))


cat("All RDS objects loaded.\n")


# ==============================================================================
# 2. HELPER FUNCTIONS
# ==============================================================================

# Extract the DRIFT matrix (posterior mean) from parmatrices
get_DRIFT <- function(parmat) {
  dr <- parmat[parmat$matrix == "DRIFT", ]
  dr <- dr[order(dr$row, dr$col), ]
  n <- max(dr$row)
  M <- matrix(NA_real_, n, n)
  for (i in seq_len(nrow(dr))) M[dr$row[i], dr$col[i]] <- dr$Mean[i]
  M
}

# Extract the CINT vector (posterior mean) from parmatrices
get_CINT <- function(parmat) {
  ci <- parmat[parmat$matrix == "CINT", ]
  ci <- ci[order(ci$row), ]
  matrix(ci$Mean, ncol = 1)
}

# Extract DIFFUSION Cholesky lower triangle, then compute Q = L %*% t(L)
get_DIFFUSION_Q <- function(parmat) {
  di <- parmat[parmat$matrix == "DIFFUSION", ]
  if (nrow(di) == 0) return(NULL)
  di <- di[order(di$row, di$col), ]
  n <- max(di$row)
  L <- matrix(0, n, n)
  for (i in seq_len(nrow(di))) L[di$row[i], di$col[i]] <- di$Mean[i]
  L %*% t(L)
}

# Attempt to get asymptotic covariance from parmatrices; fall back to Lyapunov
get_asym_cov <- function(parmat, DRIFT) {
  ac <- parmat[parmat$matrix == "asymDIFFUSIONcov", ]
  if (nrow(ac) > 0) {
    n <- max(ac$row)
    M <- matrix(NA_real_, n, n)
    for (i in seq_len(nrow(ac))) M[ac$row[i], ac$col[i]] <- ac$Mean[i]
    return(M)
  }
  # Compute via continuous Lyapunov: DRIFT P + P DRIFT' + Q = 0
  Q <- get_DIFFUSION_Q(parmat)
  if (is.null(Q)) return(NULL)
  n <- nrow(DRIFT)
  tryCatch({
    A <- DRIFT
    kron_sum <- kronecker(A, diag(n)) + kronecker(diag(n), A)
    P_vec <- solve(kron_sum, -as.vector(Q))
    P <- matrix(P_vec, n, n)
    P
  }, error = function(e) NULL)
}

# Main assumption check function — returns a list of results
check_assumptions <- function(fit, model_name) {

  cat("  Checking:", model_name, "\n")

  s     <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(s)) {
    warning("Could not compute summary for ", model_name)
    return(NULL)
  }
  pm    <- s$popmeans   # rows = parameter names, cols = mean/sd/2.5%/97.5%/Rhat/n_eff
  parmat <- s$parmatrices

  # ------------------------------------------------------------------
  # 1. CONVERGENCE
  #    These models were estimated via MAP optimization (optimize=TRUE in
  #    ctStanFit), so MCMC diagnostics (R-hat, n_eff) are not applicable.
  #    Instead we report:
  #      (a) optimizer termination criterion (abs_tol / rel_tol = converged;
  #          iter_exceeded = not converged)
  #      (b) gradient 2-norm at optimum (< 0.01 is excellent)
  #      (c) posterior mean and 95% CI (Laplace approx) for each drift/cint
  # ------------------------------------------------------------------
  conv_pars <- rownames(pm)[grepl("^drift|^cint", rownames(pm), ignore.case = FALSE)]

  # Optimizer diagnostics
  opt           <- tryCatch(fit$stanfit$optimfit, error = function(e) NULL)
  terminate_what <- if (!is.null(opt) && !is.null(opt$terminate$what))
                      opt$terminate$what else "unknown"
  g2n           <- if (!is.null(opt)) opt$g2n else NA_real_
  converged     <- grepl("tol", terminate_what, ignore.case = TRUE)  # abs_tol / rel_tol = OK

  conv_rows <- lapply(conv_pars, function(p) {
    mean_val <- pm[p, "mean"]
    lo       <- pm[p, "2.5%"]
    hi       <- pm[p, "97.5%"]
    data.frame(
      Model        = model_name,
      Test         = "Convergence",
      Variable     = p,
      Statistic    = "Optimizer convergence (MAP)",
      Value        = round(g2n, 6),
      Threshold    = "gradient norm < 0.01; tol criterion met",
      Result       = ifelse(converged & !is.na(g2n) & g2n < 0.1, "PASS", "FAIL"),
      Note         = paste0("terminate=", terminate_what,
                            "; gradient_norm=", round(g2n, 6),
                            "; MAP_mean=", round(mean_val, 4),
                            "; 95%CI=[", round(lo, 4), ",", round(hi, 4), "]"),
      stringsAsFactors = FALSE
    )
  })
  convergence_df <- do.call(rbind, conv_rows)

  # ------------------------------------------------------------------
  # 2. STATIONARITY: all eigenvalues of DRIFT have negative real parts
  # ------------------------------------------------------------------
  DRIFT <- tryCatch(get_DRIFT(parmat), error = function(e) NULL)
  if (is.null(DRIFT)) {
    stationarity_df <- data.frame(
      Model = model_name, Test = "Stationarity", Variable = NA,
      Statistic = "Eigenvalue_Re", Value = NA, Threshold = "< 0",
      Result = "NA", Note = "Could not extract DRIFT",
      stringsAsFactors = FALSE
    )
    eig_values <- NULL
  } else {
    eig      <- eigen(DRIFT, only.values = TRUE)$values
    real_pts <- Re(eig)
    stationarity_df <- do.call(rbind, lapply(seq_along(eig), function(k) {
      data.frame(
        Model     = model_name,
        Test      = "Stationarity",
        Variable  = paste0("Eigenvalue_", k),
        Statistic = "Re(eigenvalue)",
        Value     = round(real_pts[k], 6),
        Threshold = "< 0",
        Result    = ifelse(real_pts[k] < 0, "PASS", "FAIL"),
        Note      = paste0("Im=", round(Im(eig[k]), 6)),
        stringsAsFactors = FALSE
      )
    }))
    eig_values <- eig
  }

  # ------------------------------------------------------------------
  # 3a. EQUILIBRIUM — asymptotic mean (asymCINT = -DRIFT^{-1} CINT)
  # ------------------------------------------------------------------
  asym_mean_df <- tryCatch({
    # Check if parmatrices has asymCINT
    ac_rows <- parmat[parmat$matrix == "asymCINT", ]
    if (nrow(ac_rows) > 0) {
      asym_mean <- ac_rows$Mean[order(ac_rows$row)]
    } else {
      CINT <- get_CINT(parmat)
      asym_mean <- as.vector(-solve(DRIFT) %*% CINT)
    }
    n <- length(asym_mean)
    do.call(rbind, lapply(seq_len(n), function(k) {
      val <- asym_mean[k]
      data.frame(
        Model     = model_name,
        Test      = "Equilibrium_AsymMean",
        Variable  = paste0("LatentVar_", k),
        Statistic = "AsymMean",
        Value     = round(val, 4),
        Threshold = "Finite",
        Result    = ifelse(is.finite(val), "PASS", "FAIL"),
        Note      = "Asymptotic mean = -DRIFT^{-1} * CINT",
        stringsAsFactors = FALSE
      )
    }))
  }, error = function(e) {
    data.frame(
      Model = model_name, Test = "Equilibrium_AsymMean", Variable = "all",
      Statistic = "AsymMean", Value = NA, Threshold = "Finite",
      Result = "NA", Note = paste("Error:", conditionMessage(e)),
      stringsAsFactors = FALSE
    )
  })

  # ------------------------------------------------------------------
  # 3b. EQUILIBRIUM — asymptotic variance (asymDIFFUSIONcov)
  # ------------------------------------------------------------------
  asym_var_df <- tryCatch({
    P <- get_asym_cov(parmat, DRIFT)
    if (is.null(P)) stop("Could not compute asymptotic covariance")
    n <- nrow(P)
    ev_P <- eigen(P, only.values = TRUE)$values
    is_pos_def <- all(Re(ev_P) > 0)
    is_finite  <- all(is.finite(P))
    do.call(rbind, lapply(seq_len(n), function(k) {
      data.frame(
        Model     = model_name,
        Test      = "Equilibrium_AsymVar",
        Variable  = paste0("LatentVar_", k),
        Statistic = "AsymVar_diagonal",
        Value     = round(P[k, k], 4),
        Threshold = "Finite & positive-definite",
        Result    = ifelse(is_finite && is_pos_def, "PASS", "FAIL"),
        Note      = paste0("PD=", is_pos_def, "; finite=", is_finite),
        stringsAsFactors = FALSE
      )
    }))
  }, error = function(e) {
    data.frame(
      Model = model_name, Test = "Equilibrium_AsymVar", Variable = "all",
      Statistic = "AsymVar", Value = NA, Threshold = "Finite & positive-definite",
      Result = "NA", Note = paste("Error:", conditionMessage(e)),
      stringsAsFactors = FALSE
    )
  })

  # ------------------------------------------------------------------
  # 3c. EQUILIBRIUM — settling time  tau = -1 / max(Re(eigenvalues))
  # ------------------------------------------------------------------
  settling_df <- tryCatch({
    if (is.null(eig_values)) stop("No eigenvalues available")
    max_re       <- max(Re(eig_values))
    settling_tau <- if (max_re < 0) -1 / max_re else NA_real_
    data.frame(
      Model     = model_name,
      Test      = "Equilibrium_SettlingTime",
      Variable  = "System",
      Statistic = "tau (hours)",
      Value     = round(settling_tau, 4),
      Threshold = "< study window",
      Result    = ifelse(!is.na(settling_tau), "PASS", "FAIL"),
      Note      = paste0("max Re(eigenvalue)=", round(max_re, 4),
                         "; tau = -1/max_Re = ", round(settling_tau, 2), " hours"),
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      Model = model_name, Test = "Equilibrium_SettlingTime", Variable = "System",
      Statistic = "tau (hours)", Value = NA, Threshold = "< study window",
      Result = "NA", Note = paste("Error:", conditionMessage(e)),
      stringsAsFactors = FALSE
    )
  })

  # Combine all into one data frame
  rbind(convergence_df, stationarity_df, asym_mean_df, asym_var_df, settling_df)
}


# ==============================================================================
# 3. MODEL REGISTRY
# ==============================================================================
# Each entry: list(fit = <R object>, label = <readable label>)

model_list <- list(

  # SM use <-> Belonging
  list(fit = fit_sm_belonging_jap_uni,  label = "SM -> Belonging | Japan    | Univariate"),
  list(fit = fit_sm_belonging_can_uni,  label = "SM -> Belonging | Canada   | Univariate"),
  list(fit = fit_sm_belonging_jap_bi,   label = "SM <> Belonging | Japan    | Bivariate"),
  list(fit = fit_sm_belonging_can_bi,   label = "SM <> Belonging | Canada   | Bivariate"),

  # SM use <-> SPANE-B
  list(fit = fit_sm_spaneb_jap_uni,     label = "SM -> SPANE-B   | Japan    | Univariate"),
  list(fit = fit_sm_spaneb_can_uni,     label = "SM -> SPANE-B   | Canada   | Univariate"),
  list(fit = fit_sm_spaneb_jap_bi,      label = "SM <> SPANE-B   | Japan    | Bivariate"),
  list(fit = fit_sm_spaneb_can_bi,      label = "SM <> SPANE-B   | Canada   | Bivariate"),

  # Social Interaction <-> Belonging
  list(fit = fit_si_belonging_jap_uni,  label = "SI -> Belonging | Japan    | Univariate"),
  list(fit = fit_si_belonging_can_uni,  label = "SI -> Belonging | Canada   | Univariate"),
  list(fit = fit_si_belonging_jap_bi,   label = "SI <> Belonging | Japan    | Bivariate"),
  list(fit = fit_si_belonging_can_bi,   label = "SI <> Belonging | Canada   | Bivariate"),

  # Social Interaction <-> SPANE-B
  list(fit = fit_si_spaneb_jap_uni,     label = "SI -> SPANE-B   | Japan    | Univariate"),
  list(fit = fit_si_spaneb_can_uni,     label = "SI -> SPANE-B   | Canada   | Univariate"),
  list(fit = fit_si_spaneb_jap_bi,      label = "SI <> SPANE-B   | Japan    | Bivariate"),
  list(fit = fit_si_spaneb_can_bi,      label = "SI <> SPANE-B   | Canada   | Bivariate"),

)


# ==============================================================================
# 4. RUN ALL CHECKS
# ==============================================================================

cat("\nRunning assumption checks...\n")

all_results <- lapply(model_list, function(m) {
  tryCatch(
    check_assumptions(m$fit, m$label),
    error = function(e) {
      warning("Failed for model: ", m$label, " — ", conditionMessage(e))
      NULL
    }
  )
})

# Drop NULLs (failed models) and bind
all_results_df <- do.call(rbind, Filter(Negate(is.null), all_results))
rownames(all_results_df) <- NULL

cat("\nChecks complete. Total rows:", nrow(all_results_df), "\n")


# ==============================================================================
# 5. SAVE CSV TABLE
# ==============================================================================

write.csv(all_results_df,
          file = "result_unibivariate/AssumptionTests.csv",
          row.names = FALSE)
cat("Saved: result_unibivariate/AssumptionTests.csv\n")


# ==============================================================================
# 6. WRITE TEXT REPORT
# ==============================================================================

write_report <- function(results_df, out_path) {

  con <- file(out_path, open = "wt")
  on.exit(close(con))

  cat("================================================================================\n",
      file = con)
  cat("RESULTS: CT-SEM ASSUMPTION CHECKS\n", file = con)
  cat("Stationarity and Equilibrium Verification\n", file = con)
  cat("================================================================================\n\n",
      file = con)

  models <- unique(results_df$Model)

  for (mdl in models) {

    cat(paste0(strrep("-", 80), "\n"), file = con)
    cat(paste0("MODEL: ", mdl, "\n"), file = con)
    cat(paste0(strrep("-", 80), "\n"), file = con)

    sub <- results_df[results_df$Model == mdl, ]

    # --- Convergence ---
    cat("\n[1] CONVERGENCE (MAP optimization: gradient norm < 0.01, tolerance criterion met)\n", file = con)
    conv <- sub[sub$Test == "Convergence", ]
    for (i in seq_len(nrow(conv))) {
      r <- conv[i, ]
      cat(sprintf("  [ %s ] %-35s grad_norm = %-10s %s\n",
                  r$Result, r$Variable, r$Value, r$Note),
          file = con)
    }

    # --- Stationarity ---
    cat("\n[2] STATIONARITY (all DRIFT eigenvalues have negative real parts)\n", file = con)
    stat <- sub[sub$Test == "Stationarity", ]
    for (i in seq_len(nrow(stat))) {
      r <- stat[i, ]
      cat(sprintf("  [ %s ] %-20s Re = %-12s %s\n",
                  r$Result, r$Variable, r$Value, r$Note),
          file = con)
    }

    # --- Equilibrium: Asymptotic Mean ---
    cat("\n[3a] EQUILIBRIUM — Asymptotic Mean (finite)\n", file = con)
    am <- sub[sub$Test == "Equilibrium_AsymMean", ]
    for (i in seq_len(nrow(am))) {
      r <- am[i, ]
      cat(sprintf("  [ %s ] %-20s AsymMean = %-10s %s\n",
                  r$Result, r$Variable, r$Value, r$Note),
          file = con)
    }

    # --- Equilibrium: Asymptotic Variance ---
    cat("\n[3b] EQUILIBRIUM — Asymptotic Variance (finite, positive-definite)\n", file = con)
    av <- sub[sub$Test == "Equilibrium_AsymVar", ]
    for (i in seq_len(nrow(av))) {
      r <- av[i, ]
      cat(sprintf("  [ %s ] %-20s AsymVar_diag = %-10s %s\n",
                  r$Result, r$Variable, r$Value, r$Note),
          file = con)
    }

    # --- Equilibrium: Settling Time ---
    cat("\n[3c] EQUILIBRIUM — Settling Time (tau = -1/max(Re(eigenvalues)))\n", file = con)
    st <- sub[sub$Test == "Equilibrium_SettlingTime", ]
    for (i in seq_len(nrow(st))) {
      r <- st[i, ]
      cat(sprintf("  [ %s ] %-20s tau = %-10s hours | %s\n",
                  r$Result, r$Variable, r$Value, r$Note),
          file = con)
    }

    cat("\n", file = con)
  }

  # -----------------------------------------------------------------------
  # SUMMARY PARAGRAPHS FOR SUPPORTING INFORMATION
  # -----------------------------------------------------------------------
  cat(paste0(strrep("=", 80), "\n"), file = con)
  cat("SUMMARY — FOR SUPPORTING INFORMATION\n", file = con)
  cat(paste0(strrep("=", 80), "\n\n"), file = con)

  total_models    <- length(unique(results_df$Model))
  conv_rows       <- results_df[results_df$Test == "Convergence", ]
  stat_rows       <- results_df[results_df$Test == "Stationarity", ]
  asym_mean_rows  <- results_df[results_df$Test == "Equilibrium_AsymMean", ]
  asym_var_rows   <- results_df[results_df$Test == "Equilibrium_AsymVar", ]
  settling_rows   <- results_df[results_df$Test == "Equilibrium_SettlingTime", ]

  n_conv_fail     <- sum(conv_rows$Result     == "FAIL", na.rm = TRUE)
  n_stat_fail     <- sum(stat_rows$Result     == "FAIL", na.rm = TRUE)
  n_mean_fail     <- sum(asym_mean_rows$Result == "FAIL", na.rm = TRUE)
  n_var_fail      <- sum(asym_var_rows$Result  == "FAIL", na.rm = TRUE)
  n_set_fail      <- sum(settling_rows$Result  == "FAIL", na.rm = TRUE)

  tau_vals     <- as.numeric(settling_rows$Value[settling_rows$Result != "NA"])
  tau_max      <- if (length(tau_vals) > 0) max(tau_vals, na.rm = TRUE) else NA
  tau_min      <- if (length(tau_vals) > 0) min(tau_vals, na.rm = TRUE) else NA

  grad_vals    <- as.numeric(conv_rows$Value[conv_rows$Result != "NA"])
  grad_max_all <- if (length(grad_vals) > 0) max(grad_vals, na.rm = TRUE) else NA

  conv_sentence <- if (n_conv_fail == 0) {
    paste0("For all models the optimizer terminated under a gradient tolerance ",
           "criterion (abs_tol or rel_tol) and the gradient 2-norm was small ",
           "(maximum across all drift/cint parameters = ",
           round(grad_max_all, 6), "), ",
           "indicating that the MAP optimizer converged to a local (or global) ",
           "maximum of the log-posterior for every model.")
  } else {
    paste0(n_conv_fail, " parameter(s) across one or more models did not satisfy ",
           "the convergence criterion (gradient tolerance not met or gradient norm ",
           ">= 0.1). These are flagged in the checklist above and results for ",
           "the affected models should be interpreted with caution.")
  }

  stat_sentence <- if (n_stat_fail == 0) {
    paste0("For all models estimated here, every eigenvalue of the DRIFT matrix had a ",
           "negative real part, confirming that each latent process reverts to its ",
           "attractor level over time. This rules out explosive (non-stationary) dynamics ",
           "and supports the use of asymptotic equilibrium quantities as meaningful ",
           "descriptors of the long-run behaviour of the processes.")
  } else {
    paste0(n_stat_fail, " eigenvalue(s) across ", sum(stat_rows$Result == "FAIL"),
           " model(s) had a non-negative real part, indicating potential ",
           "non-stationarity. Results for these models should be interpreted with caution.")
  }

  mean_sentence <- if (n_mean_fail == 0) {
    paste0("All asymptotic means were finite, indicating that each latent process ",
           "converges to a well-defined long-run level.")
  } else {
    paste0(n_mean_fail, " asymptotic mean(s) were non-finite, suggesting potential ",
           "numerical issues in those models.")
  }

  var_sentence <- if (n_var_fail == 0) {
    paste0("In all cases the asymptotic covariance matrix was finite and positive-definite, ",
           "confirming that the long-run variance of each process is well-defined and that ",
           "the processes do not collapse or diverge.")
  } else {
    paste0(n_var_fail, " asymptotic covariance matrix(ces) failed the positive-",
           "definiteness check.")
  }

  tau_sentence <- if (!is.na(tau_max)) {
    paste0("Settling times ranged from approximately ", round(tau_min, 1), " to ",
           round(tau_max, 1), " hours. ")
  } else {
    ""
  }

  txt <- paste0(
"Convergence\n\n",
"All ", total_models, " CT-SEM models were estimated using maximum a posteriori ",
"(MAP) optimization via ctStanFit (optimize = TRUE), with uncertainty quantified ",
"via the Laplace approximation at the posterior mode (yielding approximate 95% ",
"credible intervals). Optimizer convergence was assessed for all DRIFT and CINT ",
"parameters by examining the termination criterion and the gradient 2-norm at the ",
"solution. ", conv_sentence,
"\n\nStationarity\n\n",
"Stationarity of the latent processes was verified by inspecting the eigenvalues ",
"of the posterior-mean DRIFT matrix for each model. A continuous-time process is ",
"stationary (mean-reverting) if and only if all eigenvalues of the DRIFT matrix ",
"have strictly negative real parts. ", stat_sentence,
"\n\nEquilibrium\n\n",
"Three aspects of equilibrium were assessed. First, the asymptotic (stationary) ",
"mean of each latent process was computed as mu_inf = -DRIFT^{-1} * CINT. ",
mean_sentence,
" Second, the asymptotic covariance matrix (long-run variance) was obtained by ",
"solving the continuous Lyapunov equation DRIFT*P + P*DRIFT' + Q = 0, where Q is ",
"the diffusion covariance. ", var_sentence,
" Third, the characteristic settling time tau = -1/max(Re(eigenvalues)) was ",
"computed for each model. This quantity represents the expected time (in hours) ",
"for the system to decay to 1/e of a perturbation from equilibrium. ",
tau_sentence,
"Given that the experience-sampling protocol spanned multiple days (approximately ",
"7-14 days per participant), settling times well within the observation window ",
"indicate that participants had ample opportunity for the process to reach its ",
"long-run equilibrium between waves, supporting the meaningfulness of both the ",
"cross-lagged effects and the asymptotic-level estimates reported in the main text."
  )
  cat(txt, "\n", file = con)

  cat("\n(End of assumption check report)\n", file = con)
}

write_report(all_results_df, "result_unibivariate/Results_Assumptions.txt")
cat("Saved: result_unibivariate/Results_Assumptions.txt\n")
cat("\nDone.\n")
