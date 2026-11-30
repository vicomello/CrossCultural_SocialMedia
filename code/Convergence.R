library(ctsem)

folder <- "result_unibivariate/rds"
files  <- list.files(folder, pattern = "^ctsem_.*\\.rds$", full.names = TRUE)


results <- data.frame()

for (f in files) {
  fit <- readRDS(f)
  
  cv <- fit$stanfit$cov
  e  <- eigen(cv)$values
  
  results <- rbind(results, data.frame(
    Model           = sub("\\.rds$", "", basename(f)),
    LogPosterior    = fit$stanfit$optimfit$value,
    MinEigenvalue   = min(e),
    ConditionNumber = max(e) / min(e)
  ))
  
  rm(fit)
  gc()
}


results
results$ConditionNumber <- signif(results$ConditionNumber, 3)
results$MinEigenvalue   <- signif(results$MinEigenvalue, 3)
results$LogPosterior    <- round(results$LogPosterior, 2)

results <- results[order(-results$ConditionNumber), ]
out <- results
out$ConditionNumber <- format(out$ConditionNumber, scientific = FALSE, trim = TRUE)
out$MinEigenvalue   <- format(out$MinEigenvalue,   scientific = FALSE, trim = TRUE)
out$LogPosterior    <- format(out$LogPosterior,    scientific = FALSE, trim = TRUE)

write.csv(out, "tables&figures/convergence_all_models.csv", row.names = FALSE)

#getwd()
#write.csv(results, "tables&figures/convergence_all_models.csv", row.names = FALSE)
#results


results <- data.frame()

specs <- data.frame(
  obj = c(
    # SM
    "fit_sm_spane_jap_bi", "fit_can_bi",
    "fit_sm_bel_jap_bi",   "fit_sm_bel_can_bi",
    # SI
    "fit_si_spane_jap", "fit_si_spane_can",
    "fit_si_bel_jap",   "fit_si_bel_can"
  ),
  IV = c(
    rep("SM", 4), rep("SI", 4)
  ),
  DV = c(
    "SPANE", "SPANE", "Belonging", "Belonging",
    "SPANE", "SPANE", "Belonging", "Belonging"
  ),
  sample = rep(c("Japan", "Canada"), 4),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(specs))) {
  fit <- get(specs$obj[i])
  
  cv <- fit$stanfit$cov
  e  <- eigen(cv, only.values = TRUE)$values
  
  results <- rbind(results, data.frame(
    Model           = specs$obj[i],
    IV              = specs$IV[i],
    DV              = specs$DV[i],
    Sample          = specs$sample[i],
    LogPosterior    = fit$stanfit$optimfit$value,
    MinEigenvalue   = min(e),
    ConditionNumber = max(e) / min(e)
  ))
}

results$ConditionNumber <- signif(results$ConditionNumber, 3)
results$MinEigenvalue   <- signif(results$MinEigenvalue, 3)
results$LogPosterior    <- round(results$LogPosterior, 2)

results <- results[order(-results$ConditionNumber), ]

out <- results
out$ConditionNumber <- format(out$ConditionNumber, scientific = FALSE, trim = TRUE)
out$MinEigenvalue   <- format(out$MinEigenvalue,   scientific = FALSE, trim = TRUE)
out$LogPosterior    <- format(out$LogPosterior,    scientific = FALSE, trim = TRUE)

print(out)
write.csv(out, "tables&figures/convergence_24_models.csv", row.names = FALSE)
