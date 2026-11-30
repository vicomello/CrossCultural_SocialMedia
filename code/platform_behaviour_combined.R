################################################################################
# 04b_platform_behaviour_combined.R
#
# PURPOSE: 2x2 combined figure:
#   Top row    — platform prevalence (Any SM + top 5), Canada | Japan
#   Bottom row — behaviour prevalence (most to least), Canada | Japan
#
# Platform denominator : % of all completed surveys
# Behaviour denominator: % of SM-using surveys (person-level mean)
#
# Japan coding corrections:
#   code 8 = LINE (recorded as "WeChat" in raw data)
#   code 5 = Yahoo! Chiebukuro (recorded as "Reddit" in raw data)
#
# Run from project root: Rscript descriptives/R/04b_platform_behaviour_combined.R
################################################################################

source("descriptives/R/00_setup.R")
library(patchwork)

dat <- load_data()
can <- dat$can
jap <- dat$jap

# ---------------------------------------------------------------------------- #
# Platform label maps
# ---------------------------------------------------------------------------- #
CAN_PLATFORMS <- c(
  "1"  = "Instagram",
  "2"  = "Facebook",
  "3"  = "TikTok",
  "4"  = "Snapchat",
  "5"  = "Reddit",
  "6"  = "Twitter / X",
  "7"  = "WhatsApp",
  "8"  = "WeChat",
  "9"  = "Other",
  "10" = "None"
)

JAP_PLATFORMS <- c(
  "1"  = "Instagram",
  "2"  = "Facebook",
  "3"  = "TikTok",
  "4"  = "Snapchat",
  "5"  = "Yahoo! Chiebukuro",
  "6"  = "Twitter / X",
  "7"  = "WhatsApp",
  "8"  = "LINE",
  "9"  = "Other",
  "10" = "None",
  "11" = "YouTube",
  "12" = "Discord"
)

# ---------------------------------------------------------------------------- #
# 1. Platform prevalence
# ---------------------------------------------------------------------------- #
parse_platforms <- function(df, platform_map, country_label, top_n = 5) {
  n_total <- nrow(df)

  # Expand comma-separated codes into one row per platform per survey
  platform_rows <- df %>%
    filter(!is.na(sm_used_30m)) %>%
    mutate(codes = strsplit(as.character(sm_used_30m), ",\\s*")) %>%
    unnest(codes) %>%
    mutate(codes = trimws(codes))

  # Count surveys each platform appears in (denominator = all completed surveys)
  counts <- platform_rows %>%
    filter(codes != "10") %>%           # drop "None"
    mutate(platform_name = platform_map[codes]) %>%
    filter(!is.na(platform_name), platform_name != "Other") %>%
    group_by(platform_name) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(pct = n / n_total * 100) %>%
    arrange(desc(pct))

  # Any SM bar
  any_pct <- mean(df$sm_binary == 1, na.rm = TRUE) * 100

  bind_rows(
    tibble(platform_name = "Any social media", pct = any_pct, is_any = TRUE),
    counts %>% slice_head(n = top_n) %>% mutate(is_any = FALSE)
  ) %>%
    mutate(country = country_label)
}

can_plat <- parse_platforms(can, CAN_PLATFORMS, "Canada")
jap_plat <- parse_platforms(jap, JAP_PLATFORMS, "Japan")

# Save platform table
bind_rows(can_plat, jap_plat) %>%
  select(country, platform_name, pct, is_any) %>%
  mutate(pct = round(pct, 1)) %>%
  write.csv("descriptives/tables/platform_prevalence_top5.csv", row.names = FALSE)
message("Saved: descriptives/tables/platform_prevalence_top5.csv")

# ---------------------------------------------------------------------------- #
# 2. Behaviour prevalence (person-level mean % of SM-using surveys)
# ---------------------------------------------------------------------------- #
BEHAV_VARS   <- c("creative", "passive", "reactive", "connecting")
BEHAV_LABELS <- c(
  creative   = "Creating/Posting",
  passive    = "Passive",
  reactive   = "Reactive",
  connecting = "Connecting"
)

get_behav <- function(df, country_label) {
  df %>%
    filter(sm_binary == 1) %>%
    group_by(id) %>%
    summarise(across(all_of(BEHAV_VARS),
                     ~ mean(.x == 1, na.rm = TRUE) * 100,
                     .names = "{.col}"),
              .groups = "drop") %>%
    summarise(across(all_of(BEHAV_VARS), ~ mean(.x, na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "item", values_to = "pct") %>%
    mutate(platform_name = BEHAV_LABELS[item], country = country_label) %>%
    arrange(desc(pct)) %>%
    select(platform_name, pct, country)
}

can_behav <- get_behav(can, "Canada")
jap_behav <- get_behav(jap, "Japan")

# ---------------------------------------------------------------------------- #
# 3. Plot helpers
# ---------------------------------------------------------------------------- #
# Shared x limits within each row for direct comparability
plat_xmax  <- ceiling(max(can_plat$pct,  jap_plat$pct)  / 10) * 10 + 10
behav_xmax <- 100

make_platform_panel <- function(df, country_colour, x_max, title_str) {
  # Factor order: Any SM at top, then platforms descending by prevalence
  lvls <- rev(df$platform_name)   # rev → Any SM ends up as top level (top of axis)
  df <- df %>%
    mutate(platform_name = factor(platform_name, levels = lvls))

  ggplot(df, aes(x = pct, y = platform_name, fill = is_any)) +
    geom_col(width = 0.65, fill = country_colour) +
    geom_text(aes(label = sprintf("%.1f%%", pct)),
              hjust = -0.12, size = 2.9, colour = "grey25") +
    scale_fill_manual(
      values = c("TRUE" = "grey55", "FALSE" = country_colour),
      guide  = "none"
    ) +
    scale_x_continuous(
      limits = c(0, x_max * 1.18),
      labels = function(x) paste0(x, "%"),
      expand = c(0, 0)
    ) +
    labs(
      title    = title_str,
      subtitle = "% of completed ESM surveys",
      x        = NULL, y = NULL
    ) +
    theme_paper() +
    theme(
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
      panel.grid.major.y = element_blank(),
      axis.text.y        = element_text(size = 8.5)
    )
}

make_behav_panel <- function(df, country_colour, x_max, title_str) {
  lvls <- rev(df$platform_name)
  df <- df %>%
    mutate(platform_name = factor(platform_name, levels = lvls))

  ggplot(df, aes(x = pct, y = platform_name)) +
    geom_col(width = 0.55, fill = country_colour) +
    geom_text(aes(label = sprintf("%.1f%%", pct)),
              hjust = -0.12, size = 2.9, colour = "grey25") +
    scale_x_continuous(
      limits = c(0, x_max * 1.15),
      labels = function(x) paste0(x, "%"),
      expand = c(0, 0)
    ) +
    labs(
      title    = title_str,
      subtitle = "% of SM-using surveys (person-level mean)",
      x        = NULL, y = NULL
    ) +
    theme_paper() +
    theme(
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
      panel.grid.major.y = element_blank(),
      axis.text.y        = element_text(size = 8.5)
    )
}

# ---------------------------------------------------------------------------- #
# 4. Assemble 2x2 figure
# ---------------------------------------------------------------------------- #
p_can_plat  <- make_platform_panel(can_plat,  COUNTRY_COLOURS["Canada"],
                                   plat_xmax,  "Canada")
p_jap_plat  <- make_platform_panel(jap_plat,  COUNTRY_COLOURS["Japan"],
                                   plat_xmax,  "Japan")
p_can_behav <- make_behav_panel(can_behav, COUNTRY_COLOURS["Canada"],
                                behav_xmax, "Canada")
p_jap_behav <- make_behav_panel(jap_behav, COUNTRY_COLOURS["Japan"],
                                behav_xmax, "Japan")

fig_combined <-
  (p_can_plat | p_jap_plat) / (p_can_behav | p_jap_behav) +
  plot_layout(heights = c(6, 4)) +
  plot_annotation(
    title   = "Social media use: platforms and behaviours",
  )

save_fig(fig_combined, "fig_platform_behaviour_overview", width = 10, height = 8)
message("Saved: fig_platform_behaviour_overview")

# ---------------------------------------------------------------------------- #
# 5. Print summary
# ---------------------------------------------------------------------------- #
cat("\n=== PLATFORM PREVALENCE (% of completed surveys) ===\n")
bind_rows(can_plat, jap_plat) %>%
  mutate(pct = round(pct, 1)) %>%
  select(country, platform_name, pct) %>%
  { print(as.data.frame(.)); invisible(.) }

cat("\n=== BEHAVIOUR PREVALENCE (person-level mean % of SM-use surveys) ===\n")
bind_rows(can_behav, jap_behav) %>%
  mutate(pct = round(pct, 1)) %>%
  { print(as.data.frame(.)); invisible(.) }
