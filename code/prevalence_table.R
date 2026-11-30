library(tidyverse)
data_jap <- read.csv("data/japan_clean.csv")
data_can <- read.csv("data/canada_clean.csv")

vars <- c("sm_binary", "inperson_30m", "distract", "entertain", "promote",
          "information", "interact", "creative", "passive", "reactive",
          "connecting", "communication_platforms", "public_platforms")

get_prev <- function(df, sample_name) {
  df %>%
    select(any_of(vars)) %>%
    pivot_longer(everything(), names_to = "variable", values_to = "value") %>%
    group_by(variable) %>%
    summarise(
      n_valid = sum(!is.na(value)),
      n_yes   = sum(value == 1, na.rm = TRUE),
      prop    = n_yes / n_valid,
      se      = sqrt(prop * (1 - prop) / n_valid),
      ci_low  = prop - 1.96 * se,
      ci_high = prop + 1.96 * se,
      .groups = "drop"
    ) %>%
    mutate(sample = sample_name)
}

prevalence <- bind_rows(
  get_prev(data_jap, "Japan"),
  get_prev(data_can, "Canada")
) %>%
  mutate(variable = factor(variable, levels = vars)) %>%
  arrange(variable, sample)

# long format
prevalence %>%
  mutate(across(c(prop, ci_low, ci_high), ~ round(.x * 100, 1))) %>%
  select(variable, sample, n_valid, n_yes, prop, ci_low, ci_high) %>%
  print(n = Inf)

# wide format: one row per variable, one column per sample
prevalence_table <- prevalence %>%
  mutate(pct = sprintf("%.1f%% (n = %d)",
                       prop * 100, n_valid)) %>%
  select(variable, sample, pct) %>%
  pivot_wider(names_from = sample, values_from = pct) %>%
  print(n = Inf)

getwd()
write.csv(prevalence_table, file = "tables&figures/prevalence_table.csv")

# calculating prevalence of platforms
# japan
df_jap_long <- data_jap %>%
  select(id, sm_used_30m) %>%
  separate_rows(sm_used_30m, sep = ",") %>%
  mutate(sm_used_30m = as.numeric(trimws(sm_used_30m)))

# 1. Person-level prevalence: % of participants who used each platform at least once
n_participants <- n_distinct(data_jap$id)

person_prevalence <- df_jap_long %>%
  distinct(id, sm_used_30m) %>%
  count(sm_used_30m, name = "n_users") %>%
  mutate(pct_users = 100 * n_users / n_participants)

# 2. Occasion-level prevalence: % of all observations (rows) in which each platform was used
n_observations <- nrow(data_jap)

occasion_prevalence <- df_jap_long %>%
  count(sm_used_30m, name = "n_occasions") %>%
  mutate(pct_occasions = 100 * n_occasions / n_observations)

#canada
df_can_long <- data_can %>%
  select(id, sm_used_30m) %>%
  separate_rows(sm_used_30m, sep = ",") %>%
  mutate(sm_used_30m = as.numeric(trimws(sm_used_30m)))

# 1. Person-level prevalence: % of participants who used each platform at least once
n_participants <- n_distinct(data_can$id)

person_prevalence <- df_can_long %>%
  distinct(id, sm_used_30m) %>%
  count(sm_used_30m, name = "n_users") %>%
  mutate(pct_users = 100 * n_users / n_participants)

# 2. Occasion-level prevalence: % of all observations (rows) in which each platform was used
n_observations <- nrow(data_can)

occasion_prevalence <- df_can_long %>%
  count(sm_used_30m, name = "n_occasions") %>%
  mutate(pct_occasions = 100 * n_occasions / n_observations)
