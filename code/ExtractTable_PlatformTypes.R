## ============================================================
## Combine key cross-effects (TDpred / cross-lagged drift) across
## all univariate & bivariate ctsem result CSVs
##
## Univariate models: keep the TDpred effect (always IV -> DV)
## Bivariate models:  keep BOTH cross-lagged drift effects
##                     (IV -> DV  AND  DV -> IV), each flagged
## ============================================================

library(dplyr)
library(stringr)
library(purrr)
library(readr)

## ---- 1. SETTINGS -------------------------------------------
input_dir  <- "result_unibivariate"   # <-- change to your folder path if needed
output_file <- "combined_cross_effects_platformtypes.csv"

file_names <- c(
  "cp_belonging_CAN_bivariate.csv",  "cp_belonging_CAN_univariate.csv",
  "cp_belonging_JAP_bivariate.csv",  "cp_belonging_JAP_univariate.csv",
  "cp_spaneb_CAN_bivariate.csv",     "cp_spaneb_CAN_univariate.csv",
  "cp_spaneb_JAP_bivariate.csv",     "cp_spaneb_JAP_univariate.csv",
  "pp_belonging_CAN_bivariate.csv",  "pp_belonging_CAN_univariate.csv",
  "pp_belonging_JAP_bivariate.csv",  "pp_belonging_JAP_univariate.csv",
  "pp_spaneb_CAN_bivariate.csv",     "pp_spaneb_CAN_univariate.csv",
  "pp_spaneb_JAP_bivariate.csv",     "pp_spaneb_JAP_univariate.csv"
)

filepaths <- file.path(input_dir, file_names)
missing   <- filepaths[!file.exists(filepaths)]
if (length(missing) > 0) {
  warning("These files were not found and will be skipped:\n",
          paste(missing, collapse = "\n"))
}
filepaths <- filepaths[file.exists(filepaths)]

## ---- 2. HELPER: parse metadata out of the filename ----------
## e.g. "pp_spaneb_CAN_bivariate.csv" ->
##      platform = "public platforms", dv = "spaneb", sample = "CAN", model_type = "bivariate"
parse_filename <- function(fname) {
  base <- str_remove(basename(fname), "\\.csv$")
  parts <- str_split(base, "_")[[1]]
  
  n <- length(parts)
  platform_code <- parts[1]
  model_type    <- parts[n]
  sample        <- parts[n - 1]
  dv            <- paste(parts[2:(n - 2)], collapse = "_")
  
  platform <- case_when(
    platform_code == "pp" ~ "public platforms",
    platform_code == "cp" ~ "communicative platforms",
    TRUE ~ platform_code
  )
  
  # Human-readable keyword to look for in the Label column, to identify
  # which side of an arrow ("X -> Y") is the DV. spaneb's readable label
  # is "wellbeing" (confirmed from sample file); belonging's readable
  # label is assumed to literally be "belonging". Add more mappings here
  # if other DV file-stems show up.
  dv_keyword <- case_when(
    str_detect(dv, regex("spane", ignore_case = TRUE))  ~ "wellbeing",
    str_detect(dv, regex("belong", ignore_case = TRUE)) ~ "belonging",
    TRUE ~ dv
  )
  
  tibble(file = fname, platform = platform, dv = dv,
         sample = sample, model_type = model_type,
         dv_keyword = dv_keyword)
}

## ---- 3. HELPER: figure out effect direction from the Label ----
## Label looks like "Cross-lagged: SM use → wellbeing" or
## "TDpred effect: SM use → wellbeing". We split on the arrow and
## check which side (source vs target) contains the DV keyword.
get_direction <- function(label, dv_keyword) {
  # isolate text after the colon (drop "Cross-lagged:" / "TDpred effect:" etc.)
  txt <- str_split(label, ":", n = 2)[[1]]
  txt <- if (length(txt) == 2) txt[2] else txt[1]
  
  parts <- str_split(txt, "→")[[1]] %>% str_trim()
  if (length(parts) != 2) return(NA_character_)
  
  source_txt <- parts[1]
  target_txt <- parts[2]
  
  if (str_detect(target_txt, regex(dv_keyword, ignore_case = TRUE))) {
    "IV -> DV"
  } else if (str_detect(source_txt, regex(dv_keyword, ignore_case = TRUE))) {
    "DV -> IV"
  } else {
    NA_character_
  }
}

## ---- 4. HELPER: extract the key rows from one file -----------
extract_key_rows <- function(fname) {
  
  meta <- parse_filename(fname)
  dat  <- read_csv(fname, show_col_types = FALSE)
  
  if (meta$model_type == "univariate") {
    keep <- dat %>%
      filter(str_starts(Parameter, "tdpred_"),
             str_detect(Interpretation, "KEY:")) %>%
      mutate(effect_type = "TDpred (contemporaneous)")
  } else if (meta$model_type == "bivariate") {
    keep <- dat %>%
      filter(str_starts(Parameter, "drift_"),
             str_detect(Interpretation, "KEY:")) %>%
      mutate(effect_type = "Cross-lagged drift")
  } else {
    warning("Unrecognized model_type for file: ", fname)
    keep <- dat[0, ] %>% mutate(effect_type = character(0))
  }
  
  if (nrow(keep) == 0) {
    warning("No key rows found in file: ", fname)
    return(bind_cols(meta[0, ], keep, tibble(direction = character(0))))
  }
  
  keep <- keep %>%
    mutate(direction = map_chr(Label, get_direction, dv_keyword = meta$dv_keyword))
  
  if (any(is.na(keep$direction))) {
    warning("Could not determine direction for some row(s) in file: ", fname,
            " -- check dv_keyword matching against Label text.")
  }
  
  # sanity check for bivariate: we expect exactly one IV->DV and one DV->IV
  if (meta$model_type == "bivariate") {
    dirs <- sort(keep$direction)
    if (!identical(dirs, c("DV -> IV", "IV -> DV"))) {
      warning("Bivariate file did not yield exactly one IV->DV and one DV->IV row: ", fname)
    }
  }
  
  bind_cols(
    meta[rep(1, nrow(keep)), ] %>% select(-dv_keyword),
    keep
  )
}

## ---- 5. RUN over all files & combine -------------------------
combined <- map_dfr(filepaths, extract_key_rows)

## ---- 6. TIDY UP the final table -------------------------------
combined <- combined %>%
  select(platform, dv, sample, model_type, effect_type, direction,
         Parameter, Label, Mean, SD, CI_2.5, CI_97.5,
         Credible_effect, Interpretation, file) %>%
  arrange(dv, platform, sample, model_type, direction)

## ---- 7. SAVE ----------------------------------------------------
write_csv(combined, output_file)

message("Done. Combined table has ", nrow(combined), " rows.")
message("Saved to: ", normalizePath(output_file))

combined