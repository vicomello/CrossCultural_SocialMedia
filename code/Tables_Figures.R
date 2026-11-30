# ============================================================
# Tables_Figures.R
# Builds the cross-cultural manuscript table from ctsem
# univariate and bivariate results CSVs.
#
# TABLE STRUCTURE
# ---------------
# Rows  (11 IVs):
#   Social media use | Social interaction |
#   Information | Entertainment | Distraction | Self-promotion | Interact |
#   Connecting | Creative | Passive | Reactive
#
# Columns (8):
#   CAN_Wellbeing_Univariate | CAN_Wellbeing_Bivariate |
#   CAN_Belonging_Univariate | CAN_Belonging_Bivariate |
#   JAP_Wellbeing_Univariate | JAP_Wellbeing_Bivariate |
#   JAP_Belonging_Univariate | JAP_Belonging_Bivariate
#
# CELL FORMAT
# -----------
# Univariate : single tdpred_* row → "M [lo, hi]"
# Bivariate  : drift row 3 (IV→DV) on top line,
#              drift row 4 (DV→IV) on bottom line, separated by "\n"
# Bold (**...**) when Credible_effect == "Yes"
#
# FILE SELECTION RULES
# --------------------
# - Bivariate: prefer _originaldrift version if it exists, else regular.
# - File naming: {iv}_{dv}_{SAMPLE}_{model}.csv  (no "results_" prefix)
# - IV token lowercased in filenames (e.g. "SM" → "sm").
# - Wellbeing DV token: "spaneb" for all IVs.
# - Belonging DV token: "belonging" for all IVs.
# - Bivariate extraction is positional (row 3 = IV→DV, row 4 = DV→IV).
#
# USAGE
# -----
# Set working directory to project root before sourcing:
#   setwd("/path/to/CrossCultural_SocialMedia")
#   source("code/updated_unibivariate/Tables_Figures.R")
# ============================================================

library(tidyverse)

# ── Paths ──────────────────────────────────────────────────
# Resolve result_unibivariate regardless of working directory.
# Tries: (1) relative to script location, (2) from project root, (3) from script dir.
RESULTS_DIR <- local({
  script_path <- tryCatch(
    normalizePath(sys.frame(1)$ofile, mustWork = FALSE),
    error = function(e) ""
  )
  candidates <- c(
    if (nchar(script_path) > 0)
      normalizePath(file.path(dirname(script_path), "../../result_unibivariate"), mustWork = FALSE),
    normalizePath("result_unibivariate", mustWork = FALSE),
    normalizePath("../../result_unibivariate", mustWork = FALSE)
  )
  found <- Filter(dir.exists, candidates)
  if (length(found) == 0) stop("Cannot find result_unibivariate directory.")
  found[1]
})
OUTPUT_CSV  <- "manuscript_table_4decimals.csv"

# ── IV metadata (row order matches final table) ────────────
iv_info <- tibble(
  token = c(
    "SM", "interacted"
  ),
  label = c(
    "Social media use", "Social interaction"
  )
)

# ── Column specification (defines table column order) ──────
col_specs <- expand_grid(
  sample = c("CAN", "JAP"),
  dv     = c("wellbeing", "belonging"),
  model  = c("univariate", "bivariate")
) %>%
  mutate(
    col_name = paste0(sample, "_", str_to_title(dv), "_", str_to_title(model))
  )

# ── File finder ────────────────────────────────────────────
# Returns the path to the CSV for a given IV × DV × sample × model cell.
# Bivariate: checks for _originaldrift version first, falls back to regular.
# File naming convention: {iv}_{dv}_{SAMPLE}_{model}.csv (no "results_" prefix)
# IV token is lowercased (e.g. "SM" → "sm" in filenames).
# DV tokens: wellbeing → "spaneb", belonging → "belonging".
find_file <- function(iv, dv, sample, model, dir = RESULTS_DIR) {
  iv_file <- tolower(iv)
  dv_tok  <- if (dv == "wellbeing") "spaneb" else "belonging"

  # Candidate patterns, tried in priority order
  candidates <- character(0)

  if (model == "bivariate") {
    # New naming: no prefix, lowercase iv, originaldrift
    candidates <- c(candidates,
      sprintf("%s_%s_%s_bivariate.csv", iv_file, dv_tok, sample),
      # Old naming fallback: "results_" prefix, original IV case, old dv tokens
      sprintf("results_%s_%s_%s_bivariate.csv", iv, dv_tok, sample),
      sprintf("results_%s_spane_%s_bivariate.csv", iv, sample)
    )
  }
  # New naming: no prefix, lowercase iv
  # New naming: no prefix, lowercase iv
    candidates <- c(candidates,
                  sprintf("%s_%s_%s_%s.csv", iv_file, dv_tok, sample, model),
                  sprintf("%s_spane_%s_%s.csv", iv_file, sample, model),        # ← add this line
                  # Old naming fallback: "results_" prefix, original IV case
                  sprintf("results_%s_%s_%s_%s.csv", iv, dv_tok, sample, model),
                  sprintf("results_%s_spane_%s_%s.csv", iv, sample, model)
  )

  for (f in file.path(dir, candidates)) {
    if (file.exists(f)) return(f)
  }
  NA_character_
}

# ── Formatting helper ──────────────────────────────────────
# Returns "M [lo, hi]", bolded with **...** when Credible_effect == "Yes".
# Returns NA_character_ if Mean is NA.
fmt_effect <- function(mean, lo, hi, credible) {
  if (is.na(mean)) return(NA_character_)
  s <- sprintf("%.4f [%.4f, %.4f]", as.numeric(mean), as.numeric(lo), as.numeric(hi))
  if (identical(as.character(credible), "Yes")) s <- paste0("**", s, "**")
  s
}

# ── Extraction: univariate ─────────────────────────────────
# Finds the single tdpred_* row regardless of its parameter name
# (the IV portion of the name is sometimes mislabeled — known quirk).
extract_uni <- function(fp) {
  if (is.na(fp) || !file.exists(fp)) return(NA_character_)
  df   <- read.csv(fp, stringsAsFactors = FALSE)
  rows <- df[grepl("^tdpred_", df$Parameter), , drop = FALSE]
  if (nrow(rows) == 0) return(NA_character_)
  r <- rows[1, ]
  fmt_effect(r$Mean, r$CI_2.5, r$CI_97.5, r$Credible_effect)
}

# ── Extraction: bivariate ──────────────────────────────────
# Drift rows appear in consistent file order across all CSVs:
#   row 1: DV auto-effect  (drift_dv_dv)
#   row 2: IV auto-effect  (drift_iv_iv)
#   row 3: IV→DV           (drift_dv_iv)  ← displayed on top
#   row 4: DV→IV           (drift_iv_dv)  ← displayed below
# Positional extraction is robust to files where parameter names are
# mislabeled (e.g. "spane" tokens in a belonging file).
extract_bi <- function(fp) {
  if (is.na(fp) || !file.exists(fp)) return(NA_character_)
  df <- read.csv(fp, stringsAsFactors = FALSE)
  dr <- df[grepl("^drift_", df$Parameter), , drop = FALSE]
  if (nrow(dr) < 4) return(NA_character_)

  top <- fmt_effect(dr$Mean[3], dr$CI_2.5[3], dr$CI_97.5[3], dr$Credible_effect[3])
  bot <- fmt_effect(dr$Mean[4], dr$CI_2.5[4], dr$CI_97.5[4], dr$Credible_effect[4])

  parts <- c(top, bot)[!is.na(c(top, bot))]
  if (length(parts) == 0) return(NA_character_)
  paste(parts, collapse = "\n")
}

# ── Build table ────────────────────────────────────────────
manuscript_table <- map_dfr(seq_len(nrow(iv_info)), function(i) {
  iv  <- iv_info$token[i]
  lbl <- iv_info$label[i]

  cells <- setNames(
    lapply(seq_len(nrow(col_specs)), function(j) {
      fp <- find_file(iv, col_specs$dv[j], col_specs$sample[j], col_specs$model[j])
      if (col_specs$model[j] == "univariate") extract_uni(fp) else extract_bi(fp)
    }),
    col_specs$col_name
  )

  as_tibble(c(list(IV = lbl), cells))
})

# ── Blank cell report ──────────────────────────────────────
blank_cells <- manuscript_table %>%
  pivot_longer(cols = -IV, names_to = "Column", values_to = "Value") %>%
  filter(is.na(Value))

message("\n=== BLANK CELLS ===")
if (nrow(blank_cells) == 0) {
  message("None — all 88 cells filled.")
} else {
  print(as.data.frame(blank_cells[, c("IV", "Column")]), row.names = FALSE)
}

# ── Save ───────────────────────────────────────────────────
write.csv(manuscript_table, OUTPUT_CSV)
message(sprintf("Saved: %s", OUTPUT_CSV))

# Return table (visible in interactive use / RStudio)
manuscript_table
