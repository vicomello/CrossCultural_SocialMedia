library(tidyverse)

rds_dir   <- "result_unibivariate/rds"
ll_cutoff <- qchisq(0.95, df = 1) / 2   # = 1.92

# ---- 1. Read the two profile files -------------------------------------------
cp_spane     <- readRDS(file.path(rds_dir, "profile_communication_platforms_can.rds"))
cp_belonging <- readRDS(file.path(rds_dir, "profile_communication_platforms_can_belonging.rds"))

profiles <- bind_rows(cp_spane, cp_belonging)
head(profiles)

# ---- 2. Hessian vs profile 95% intervals -------------------------------------
comparison <- profiles %>%
  group_by(analysis, direction) %>%
  group_modify(function(p, key) {
    fine   <- approx(p$value, p$ll, n = 2000)
    inside <- fine$x[fine$y >= max(p$ll) - ll_cutoff]
    tibble(
      estimate      = mean(range(p$value)),
      hessian_lower = p$h_lower[1],
      hessian_upper = p$h_upper[1],
      profile_lower = min(inside),
      profile_upper = max(inside),
      hessian_width = p$h_upper[1] - p$h_lower[1],
      profile_width = max(inside) - min(inside),
      width_ratio   = (max(inside) - min(inside)) / (p$h_upper[1] - p$h_lower[1]),
      hessian_sig   = p$h_lower[1] > 0 | p$h_upper[1] < 0,
      profile_sig   = min(inside) > 0 | max(inside) < 0
    )
  }) %>%
  ungroup()

comparison %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(width = Inf)

# ---- 3. Plot: profile curve, cutoff (red), Hessian interval (dashed) ---------
profiles %>%
  group_by(analysis, direction) %>%
  mutate(cutoff = max(ll) - ll_cutoff) %>%
  ungroup() %>%
  ggplot(aes(value, ll)) +
  geom_line() +
  geom_point(size = 1) +
  geom_hline(aes(yintercept = cutoff), colour = "red") +
  geom_vline(aes(xintercept = h_lower), linetype = "dashed") +
  geom_vline(aes(xintercept = h_upper), linetype = "dashed") +
  facet_wrap(~ analysis + direction, scales = "free") +
  labs(x = "Fixed value of cross-effect", y = "Log-likelihood")
