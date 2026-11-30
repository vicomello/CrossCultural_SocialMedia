###############################################################################
# MULTILEVEL MEASUREMENT INVARIANCE FOR SPANE ACROSS CULTURES (Canada vs Japan)
#
# Data structure: experience sampling (ESM). Many observations (beeps) nested
# within persons (pid). Two cultural groups.
#
# CALCULATING INVARIANCE FOR: SPANE and SENSE OF BELONGING
#
# WHAT MEASUREMENT INVARIANCE (MI) IS
# -----------------------------------
# MI asks whether your measure means the same thing in both groups. If it does
# not, any comparison of SPANE scores between Canada and Japan is comparing
# apples to oranges: differences could reflect measurement artifacts rather
# than real differences in affect.
#
# The classic sequence (Meredith, 1993):
#   1. CONFIGURAL — same factor structure (same items load on same factors) in
#      both groups, but every parameter freely estimated. This is the baseline.
#      Question answered: "Is the same construct being measured at all?"
#   2. METRIC (weak) — factor LOADINGS constrained equal across groups.
#      Question: "Does a one-unit change in the latent factor produce the same
#      change in the items in both groups?" Needed to compare covariances,
#      regression slopes, and correlations across groups.
#   3. SCALAR (strong) — loadings AND item INTERCEPTS constrained equal.
#      Question: "Do people at the same latent level give the same item score?"
#      Needed to compare LATENT MEANS across groups. This is what you need if
#      you want to say "Japanese participants report less positive affect."
#   (4. STRICT — residual variances also equal. Rarely required; included at
#       the end as optional.)
#
# WHAT CHANGES IN A MULTILEVEL SETTING
# ------------------------------------
# In two-level SEM the observed covariance matrix is decomposed into a WITHIN
# part (moment-to-moment fluctuation around each person's own mean) and a
# BETWEEN part (stable person-level differences). These are two distinct
# measurement models with their own loadings and residuals, so invariance has
# to be established at each level separately.
#
# CRITICAL POINT: the within-level matrix is cluster-mean-centered, so item
# means are swept out at level 1. Item intercepts are estimated ONLY at the
# between level. Therefore:
#     - metric invariance is testable at BOTH levels
#     - scalar invariance is testable at the BETWEEN level ONLY
# There is no such thing as a within-level intercept to constrain.
#
# So the model sequence here is:
#     M1 configural        (structure fixed, everything else free)
#     M2 metric-within     (+ within loadings equal across cultures)
#     M3 metric-between    (+ between loadings equal across cultures)
#     M4 scalar-between    (+ between item intercepts equal; latent means freed
#                            in Japan so mean differences can go to the factor)
#     M5 strict-within     (optional; + within residual variances equal)
#
# NOTE ON spane_b: that is the SPANE balance composite (positive minus
# negative). Invariance is tested on the ITEMS, not on a composite, so spane_b
# is not used below. Once invariance holds you can interpret spane_b
# comparisons with more confidence.
###############################################################################
# SPANE
###############################################################################

library(tidyverse)
library(lavaan)

# Multigroup + multilevel models require lavaan >= 0.6-9. Check this first;
# older versions will simply error out on cfa(..., cluster=, group=).
packageVersion("lavaan")

## ---------------------------------------------------------------------------
## 1. DATA SETUP
## ---------------------------------------------------------------------------

data_jap <- read.csv("data/japan_clean_items.csv")
data_can <- read.csv("data/canada_clean_items.csv")

data_can$culture <- "Canada"
data_jap$culture <- "Japan"

# Make sure pids don't collide across samples
data_can$pid <- paste0("CAN_", data_can$pid)
data_jap$pid <- paste0("JAP_", data_jap$pid)

d <- rbind(data_can, data_jap)
d$culture <- factor(d$culture)          # group 1 = Canada, group 2 = Japan
d <- d[order(d$culture, d$pid), ]       # lavaan wants rows sorted by cluster

pos <- c("positive", "good", "pleasant", "happy", "joyful", "contented")
neg <- c("negative", "bad", "unpleasant", "sad", "afraid", "angry")
items <- c(pos, neg)

# --- sanity checks before you fit anything -----------------------------------
stopifnot(all(items %in% names(d)))

# Beeps per person and persons per group. Between-level estimates rest on the
# NUMBER OF PERSONS, not the number of beeps. Fewer than ~50-100 clusters per
# group makes between-level results unstable; treat them cautiously.
d %>%
  group_by(culture) %>%
  summarise(n_obs = n(),
            n_persons = n_distinct(pid),
            beeps_per_person = n() / n_distinct(pid))

# Missingness on the items. lavaan's multilevel engine uses listwise deletion
# by default; missing = "ml" is available but slower and more fragile in
# multigroup multilevel models. Check how much you lose.
colSums(is.na(d[items]))

## ---------------------------------------------------------------------------
## 2. ARE THE DATA ACTUALLY MULTILEVEL? (ICCs)
## ---------------------------------------------------------------------------
# The intraclass correlation is the proportion of item variance that is
# between-persons. If ICCs are near zero there is nothing to model at level 2
# and a single-level model with cluster-robust SEs would be the better choice.
#
# Rule of thumb: ICC > .05-.10 justifies modelling the between level.
# ESM affect items typically land around .30-.60.
#
# (ICCs are printed from the configural fit below via lavInspect(fit, "icc").)

## ---------------------------------------------------------------------------
## 3. THE FOUR (PLUS ONE) NESTED MODELS
## ---------------------------------------------------------------------------
# WHY THE SYNTAX IS ORGANISED BY GROUP, NOT BY LEVEL
# lavaan cannot combine multiple groups with multiple levels using the usual
# c(canada, japan) modifiers. When cluster= and group= are both supplied, it
# requires EXPLICIT `group:` blocks in the syntax, one per group, each
# containing its own `level: 1` and `level: 2` sections. Groups must wrap
# levels and never the reverse -- lavaan rejects levels containing groups.
# Omitting the group: blocks throws either a clear error about the syntax
# being specified for a single group, or, in older versions, the cryptic
#     Error in ov.names.l[[g]] : subscript out of bounds
#
# CONSEQUENCE FOR CONSTRAINTS: with explicit group blocks you no longer use
# c(a, b). Instead, a parameter is forced equal across cultures by giving it
# the SAME LABEL in both group blocks, and left free by giving it no label
# (or different labels). Same logic, just written out per group.
#
# GROUP ORDER: culture is a factor, so group: 1 = Canada and group: 2 = Japan
# (alphabetical). Canada is therefore the reference group.
#
# IDENTIFICATION: marker-variable method. The first indicator of each factor
# ("positive" and "negative") has its loading fixed to 1 in every group and at
# every level, which sets the scale of the latent variables.
#
# Label conventions used below:
#   wp2..wp6    within-level  positive-factor loadings (items 2-6)
#   wn2..wn6    within-level  negative-factor loadings
#   bp2..bp6    between-level positive-factor loadings
#   bn2..bn6    between-level negative-factor loadings
#   nu1..nu12   between-level item intercepts
#   thw1..thw12 within-level  residual variances

## --- M1: CONFIGURAL ------------------------------------------------------
# Same two factors, same items on the same factors, in both cultures and at
# both levels. Every loading, residual and intercept is freely estimated per
# group -- no label is shared between the two group blocks. This is the
# baseline all later models are compared against.
#
# Note the latent means fixed to 0 in BOTH groups. While the item intercepts
# are free, the latent means are not identified. This changes at M4.

m_config <- '
group: 1   # Canada

  level: 1
    POSw =~ 1*positive + good + pleasant +
            happy + joyful + contented
    NEGw =~ 1*negative + bad + unpleasant +
            sad + afraid + angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + good + pleasant +
            happy + joyful + contented
    NEGb =~ 1*negative + bad + unpleasant +
            sad + afraid + angry
    POSb ~~ NEGb

    # item intercepts freely estimated in this group
    positive   ~ 1
    good       ~ 1
    pleasant   ~ 1
    happy      ~ 1
    joyful     ~ 1
    contented  ~ 1
    negative   ~ 1
    bad        ~ 1
    unpleasant ~ 1
    sad        ~ 1
    afraid     ~ 1
    angry      ~ 1

    # latent means fixed to 0 (identification: intercepts are free)
    POSb ~ 0*1
    NEGb ~ 0*1

group: 2   # Japan

  level: 1
    POSw =~ 1*positive + good + pleasant +
            happy + joyful + contented
    NEGw =~ 1*negative + bad + unpleasant +
            sad + afraid + angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + good + pleasant +
            happy + joyful + contented
    NEGb =~ 1*negative + bad + unpleasant +
            sad + afraid + angry
    POSb ~~ NEGb

    # item intercepts freely estimated in this group
    positive   ~ 1
    good       ~ 1
    pleasant   ~ 1
    happy      ~ 1
    joyful     ~ 1
    contented  ~ 1
    negative   ~ 1
    bad        ~ 1
    unpleasant ~ 1
    sad        ~ 1
    afraid     ~ 1
    angry      ~ 1

    # latent means fixed to 0 (identification: intercepts are free)
    POSb ~ 0*1
    NEGb ~ 0*1
'

## --- M2: METRIC INVARIANCE AT THE WITHIN LEVEL ---------------------------
# Adds equality constraints on the LEVEL-1 loadings only: wp2..wp6 and
# wn2..wn6 appear in both group blocks, so those loadings are forced equal.
# Level 2 is untouched (still no shared labels there).
#
# Tests whether momentary fluctuation in affect is expressed the same way in
# the items in both cultures.

m_metric_w <- '
group: 1   # Canada

  level: 1
    POSw =~ 1*positive + wp2*good + wp3*pleasant +
            wp4*happy + wp5*joyful + wp6*contented
    NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
            wn4*sad + wn5*afraid + wn6*angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + good + pleasant +
            happy + joyful + contented
    NEGb =~ 1*negative + bad + unpleasant +
            sad + afraid + angry
    POSb ~~ NEGb

    # item intercepts freely estimated in this group
    positive   ~ 1
    good       ~ 1
    pleasant   ~ 1
    happy      ~ 1
    joyful     ~ 1
    contented  ~ 1
    negative   ~ 1
    bad        ~ 1
    unpleasant ~ 1
    sad        ~ 1
    afraid     ~ 1
    angry      ~ 1

    # latent means fixed to 0 (identification: intercepts are free)
    POSb ~ 0*1
    NEGb ~ 0*1

group: 2   # Japan

  level: 1
    POSw =~ 1*positive + wp2*good + wp3*pleasant +
            wp4*happy + wp5*joyful + wp6*contented
    NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
            wn4*sad + wn5*afraid + wn6*angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + good + pleasant +
            happy + joyful + contented
    NEGb =~ 1*negative + bad + unpleasant +
            sad + afraid + angry
    POSb ~~ NEGb

    # item intercepts freely estimated in this group
    positive   ~ 1
    good       ~ 1
    pleasant   ~ 1
    happy      ~ 1
    joyful     ~ 1
    contented  ~ 1
    negative   ~ 1
    bad        ~ 1
    unpleasant ~ 1
    sad        ~ 1
    afraid     ~ 1
    angry      ~ 1

    # latent means fixed to 0 (identification: intercepts are free)
    POSb ~ 0*1
    NEGb ~ 0*1
'

## --- M3: METRIC INVARIANCE AT BOTH LEVELS --------------------------------
# Keeps the within-level constraints from M2 and adds shared labels
# bp2..bp6 and bn2..bn6 to the LEVEL-2 loadings.
#
# Tests whether stable person-level differences in affect are expressed the
# same way in the items across cultures.

m_metric_b <- '
group: 1   # Canada

  level: 1
    POSw =~ 1*positive + wp2*good + wp3*pleasant +
            wp4*happy + wp5*joyful + wp6*contented
    NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
            wn4*sad + wn5*afraid + wn6*angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + bp2*good + bp3*pleasant +
            bp4*happy + bp5*joyful + bp6*contented
    NEGb =~ 1*negative + bn2*bad + bn3*unpleasant +
            bn4*sad + bn5*afraid + bn6*angry
    POSb ~~ NEGb

    # item intercepts freely estimated in this group
    positive   ~ 1
    good       ~ 1
    pleasant   ~ 1
    happy      ~ 1
    joyful     ~ 1
    contented  ~ 1
    negative   ~ 1
    bad        ~ 1
    unpleasant ~ 1
    sad        ~ 1
    afraid     ~ 1
    angry      ~ 1

    # latent means fixed to 0 (identification: intercepts are free)
    POSb ~ 0*1
    NEGb ~ 0*1

group: 2   # Japan

  level: 1
    POSw =~ 1*positive + wp2*good + wp3*pleasant +
            wp4*happy + wp5*joyful + wp6*contented
    NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
            wn4*sad + wn5*afraid + wn6*angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + bp2*good + bp3*pleasant +
            bp4*happy + bp5*joyful + bp6*contented
    NEGb =~ 1*negative + bn2*bad + bn3*unpleasant +
            bn4*sad + bn5*afraid + bn6*angry
    POSb ~~ NEGb

    # item intercepts freely estimated in this group
    positive   ~ 1
    good       ~ 1
    pleasant   ~ 1
    happy      ~ 1
    joyful     ~ 1
    contented  ~ 1
    negative   ~ 1
    bad        ~ 1
    unpleasant ~ 1
    sad        ~ 1
    afraid     ~ 1
    angry      ~ 1

    # latent means fixed to 0 (identification: intercepts are free)
    POSb ~ 0*1
    NEGb ~ 0*1
'

## --- M4: SCALAR INVARIANCE AT THE BETWEEN LEVEL --------------------------
# Keeps everything from M3 and additionally constrains the 12 between-level
# item intercepts to be equal across cultures (nu1..nu12 in both blocks).
#
# Because the intercepts are now equal, the latent means become identified.
# Canada stays fixed at 0 and Japan's is freed with NA*1, so Japan's estimate
# IS the cross-cultural difference in latent affect, purged of item-level
# bias. This is the model that licenses mean comparisons.

m_scalar_b <- '
group: 1   # Canada

  level: 1
    POSw =~ 1*positive + wp2*good + wp3*pleasant +
            wp4*happy + wp5*joyful + wp6*contented
    NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
            wn4*sad + wn5*afraid + wn6*angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + bp2*good + bp3*pleasant +
            bp4*happy + bp5*joyful + bp6*contented
    NEGb =~ 1*negative + bn2*bad + bn3*unpleasant +
            bn4*sad + bn5*afraid + bn6*angry
    POSb ~~ NEGb

    # item intercepts: identical labels across groups = equal intercepts
    positive   ~ nu1*1
    good       ~ nu2*1
    pleasant   ~ nu3*1
    happy      ~ nu4*1
    joyful     ~ nu5*1
    contented  ~ nu6*1
    negative   ~ nu7*1
    bad        ~ nu8*1
    unpleasant ~ nu9*1
    sad        ~ nu10*1
    afraid     ~ nu11*1
    angry      ~ nu12*1

    # Canada is the reference: latent means fixed to 0
    POSb ~ 0*1
    NEGb ~ 0*1

group: 2   # Japan

  level: 1
    POSw =~ 1*positive + wp2*good + wp3*pleasant +
            wp4*happy + wp5*joyful + wp6*contented
    NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
            wn4*sad + wn5*afraid + wn6*angry
    POSw ~~ NEGw

  level: 2
    POSb =~ 1*positive + bp2*good + bp3*pleasant +
            bp4*happy + bp5*joyful + bp6*contented
    NEGb =~ 1*negative + bn2*bad + bn3*unpleasant +
            bn4*sad + bn5*afraid + bn6*angry
    POSb ~~ NEGb

    # item intercepts: identical labels across groups = equal intercepts
    positive   ~ nu1*1
    good       ~ nu2*1
    pleasant   ~ nu3*1
    happy      ~ nu4*1
    joyful     ~ nu5*1
    contented  ~ nu6*1
    negative   ~ nu7*1
    bad        ~ nu8*1
    unpleasant ~ nu9*1
    sad        ~ nu10*1
    afraid     ~ nu11*1
    angry      ~ nu12*1

    # Japans latent means freed = the cross-cultural mean difference
POSb ~ NA*1
NEGb ~ NA*1
'

## --- M5 (OPTIONAL): STRICT INVARIANCE AT THE WITHIN LEVEL ----------------
# Keeps everything from M4 and adds equality of the level-1 residual
# variances (thw1..thw12). Not required for latent mean comparison; run it
# only if you want to compare observed-score reliability or raw
# within-person variances across cultures.

m_strict_w <- '
group: 1   # Canada

level: 1
POSw =~ 1*positive + wp2*good + wp3*pleasant +
  wp4*happy + wp5*joyful + wp6*contented
NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
  wn4*sad + wn5*afraid + wn6*angry
POSw ~~ NEGw

# within-level residual variances (same label in both groups = equal)
positive   ~~ thw1*positive
good       ~~ thw2*good
pleasant   ~~ thw3*pleasant
happy      ~~ thw4*happy
joyful     ~~ thw5*joyful
contented  ~~ thw6*contented
negative   ~~ thw7*negative
bad        ~~ thw8*bad
unpleasant ~~ thw9*unpleasant
sad        ~~ thw10*sad
afraid     ~~ thw11*afraid
angry      ~~ thw12*angry

level: 2
POSb =~ 1*positive + bp2*good + bp3*pleasant +
  bp4*happy + bp5*joyful + bp6*contented
NEGb =~ 1*negative + bn2*bad + bn3*unpleasant +
  bn4*sad + bn5*afraid + bn6*angry
POSb ~~ NEGb

# item intercepts: identical labels across groups = equal intercepts
positive   ~ nu1*1
good       ~ nu2*1
pleasant   ~ nu3*1
happy      ~ nu4*1
joyful     ~ nu5*1
contented  ~ nu6*1
negative   ~ nu7*1
bad        ~ nu8*1
unpleasant ~ nu9*1
sad        ~ nu10*1
afraid     ~ nu11*1
angry      ~ nu12*1

# Canada is the reference: latent means fixed to 0
POSb ~ 0*1
NEGb ~ 0*1

group: 2   # Japan

level: 1
POSw =~ 1*positive + wp2*good + wp3*pleasant +
  wp4*happy + wp5*joyful + wp6*contented
NEGw =~ 1*negative + wn2*bad + wn3*unpleasant +
  wn4*sad + wn5*afraid + wn6*angry
POSw ~~ NEGw

# within-level residual variances (same label in both groups = equal)
positive   ~~ thw1*positive
good       ~~ thw2*good
pleasant   ~~ thw3*pleasant
happy      ~~ thw4*happy
joyful     ~~ thw5*joyful
contented  ~~ thw6*contented
negative   ~~ thw7*negative
bad        ~~ thw8*bad
unpleasant ~~ thw9*unpleasant
sad        ~~ thw10*sad
afraid     ~~ thw11*afraid
angry      ~~ thw12*angry

level: 2
POSb =~ 1*positive + bp2*good + bp3*pleasant +
  bp4*happy + bp5*joyful + bp6*contented
NEGb =~ 1*negative + bn2*bad + bn3*unpleasant +
  bn4*sad + bn5*afraid + bn6*angry
POSb ~~ NEGb

# item intercepts: identical labels across groups = equal intercepts
positive   ~ nu1*1
good       ~ nu2*1
pleasant   ~ nu3*1
happy      ~ nu4*1
joyful     ~ nu5*1
contented  ~ nu6*1
negative   ~ nu7*1
bad        ~ nu8*1
unpleasant ~ nu9*1
sad        ~ nu10*1
afraid     ~ nu11*1
angry      ~ nu12*1

# Japans latent means freed = the cross-cultural mean difference
POSb ~ NA*1
NEGb ~ NA*1
'

## ---------------------------------------------------------------------------
## 4. FIT THE NESTED MODELS
## ---------------------------------------------------------------------------
# MLR = maximum likelihood with robust (sandwich) standard errors and a
# Satorra-Bentler-type scaled test statistic. Appropriate here because Likert
# affect items are usually skewed (especially the negative ones, which pile up
# at the floor in ESM data).
#
# h1.information = "unstructured" makes the saturated baseline more stable in
# multilevel models; drop it if you hit convergence trouble.

fit_one <- function(model) {
  cfa(model,
      data      = d,
      cluster   = "pid",
      group     = "culture",
      estimator = "MLR")
}

fit_config   <- fit_one(m_config)
fit_metric_w <- fit_one(m_metric_w)
fit_metric_b <- fit_one(m_metric_b)
fit_scalar_b <- fit_one(m_scalar_b)
fit_strict_w <- fit_one(m_strict_w)   # optional

# ICCs — the multilevel justification described in section 2.
lavInspect(fit_config, "icc")

# Always check convergence and admissibility BEFORE reading fit indices.
# Negative variances (Heywood cases) at the between level are common when the
# number of persons is small; a model that has not converged cleanly gives
# meaningless invariance tests.
lavInspect(fit_config, "converged")
summary(fit_config, fit.measures = TRUE, standardized = TRUE)

## ---------------------------------------------------------------------------
## 5. FIT INDICES AND MODEL COMPARISON
## ---------------------------------------------------------------------------

get_fit <- function(fit, label) {
  fm <- fitMeasures(fit, c("chisq.scaled", "df", "pvalue.scaled",
                           "cfi.robust", "tli.robust", "rmsea.robust",
                           "srmr_within", "srmr_between"))
  tibble(model    = label,
         chisq    = unname(fm["chisq.scaled"]),
         df       = unname(fm["df"]),
         p        = unname(fm["pvalue.scaled"]),
         cfi      = unname(fm["cfi.robust"]),
         tli      = unname(fm["tli.robust"]),
         rmsea    = unname(fm["rmsea.robust"]),
         srmr_w   = unname(fm["srmr_within"]),
         srmr_b   = unname(fm["srmr_between"]))
}

fit_table <- bind_rows(
  get_fit(fit_config,   "1. configural"),
  get_fit(fit_metric_w, "2. metric within"),
  get_fit(fit_metric_b, "3. metric between"),
  get_fit(fit_scalar_b, "4. scalar between"),
  get_fit(fit_strict_w, "5. strict within (optional)")
) %>%
  mutate(d_cfi   = cfi   - lag(cfi),
         d_rmsea = rmsea - lag(rmsea),
         d_srmr_w = srmr_w - lag(srmr_w),
         d_srmr_b = srmr_b - lag(srmr_b))

print(as.data.frame(fit_table), digits = 3)

# Scaled chi-square difference tests. lavTestLRT automatically applies the
# Satorra-Bentler correction when the fits use MLR — you cannot simply subtract
# scaled chi-squares by hand.
lavTestLRT(fit_config,   fit_metric_w)   # step 1 -> 2
lavTestLRT(fit_metric_w, fit_metric_b)   # step 2 -> 3
lavTestLRT(fit_metric_b, fit_scalar_b)   # step 3 -> 4
lavTestLRT(fit_scalar_b, fit_strict_w)   # step 4 -> 5

###############################################################################
# 6. HOW TO READ ALL OF THIS
#
# ABSOLUTE FIT OF THE CONFIGURAL MODEL
#   This has to be acceptable before any comparison means anything. If the
#   baseline model does not fit, invariance testing is moot.
#     CFI / TLI  >= .95 good, >= .90 acceptable
#     RMSEA      <= .06 good, <= .08 acceptable
#     SRMR       <= .08
#   Use the ROBUST versions (cfi.robust, rmsea.robust) with MLR.
#
#   In multilevel models SRMR is reported separately by level. This matters:
#   the within level has far more observations, so it dominates the pooled
#   chi-square and a badly fitting between-level model can hide behind a good
#   overall CFI (Hsu, Kwok, Lin & Acosta, 2015). Always look at srmr_between
#   on its own. A large srmr_between with a small srmr_within means the
#   person-level structure is the problem.
#
# COMPARING NESTED MODELS — THE BENCHMARKS
#   The scaled chi-square difference test is sensitive to sample size, and ESM
#   data has thousands of level-1 observations, so it will flag trivial
#   misspecification as significant. Lean on the change in fit indices:
#
#     Cheung & Rensvold (2002):  DCFI   <= -.010  -> invariance supported
#     Chen (2007), loadings:     DCFI   <= -.010 AND
#                                DRMSEA <=  .015 AND DSRMR <= .030
#     Chen (2007), intercepts:   DCFI   <= -.010 AND
#                                DRMSEA <=  .015 AND DSRMR <= .010
#
#   (Chen's cutoffs assume n > 300 and roughly equal groups, which fits here at
#   the within level. At the between level, where n = number of persons, they
#   are more approximate — report the chi-square difference test alongside.)
#
#   Note that constraints can IMPROVE CFI slightly (positive DCFI). That is
#   fine; the concern is deterioration.
#
# WHAT EACH RESULT LICENSES
#   Configural holds only        -> the same two factors exist in both cultures,
#                                   but nothing quantitative is comparable.
#   + Metric within holds        -> you may compare WITHIN-PERSON associations
#                                   across cultures: momentary coupling of
#                                   positive and negative affect, within-person
#                                   slopes predicting SPANE from other states.
#   + Metric between holds       -> you may compare BETWEEN-PERSON correlations
#                                   and regressions (e.g. trait-level SPANE with
#                                   a person-level covariate) across cultures.
#   + Scalar between holds       -> you may compare LATENT MEANS. This is the
#                                   one you need for "Canadians report higher
#                                   positive affect than Japanese participants."
#                                   Without it, mean differences in spane_b are
#                                   confounded with response style — a serious
#                                   risk in Canada/Japan comparisons given
#                                   documented differences in extreme and
#                                   moderate responding.
#   Strict within                -> lets you compare observed-score reliability
#                                   and raw within-person variances. Not
#                                   required for latent mean comparison.
#
# IF SCALAR FAILS — PARTIAL INVARIANCE
#   You do not have to abandon the comparison. Partial scalar invariance
#   (Byrne, Shavelson & Muthen, 1989) is generally accepted if at least two
#   indicators per factor remain invariant. Find the offending intercepts:
#
#     lavTestScore(fit_scalar_b)                       # which constraint hurts
#     modindices(fit_scalar_b, sort. = TRUE, minimum.value = 10)
#
#   Free the worst offender by giving that item's intercept a DIFFERENT label
#   in the two group blocks of m_scalar_b (e.g. nu5_can in group 1 and nu5_jap
#   in group 2, or simply dropping the label in both), refit, and re-test.
#   Free constraints ONE AT A TIME and report every modification — sequential freeing is exploratory and
#   capitalizes on chance. Also report which items were non-invariant, since
#   that is usually substantively interesting (e.g. "afraid" and "contented"
#   are frequent culprits in cross-cultural affect work).
#
# ALSO WORTH REPORTING
#   - Standardized loadings at both levels (standardized = TRUE above). Between
#     -level loadings are usually higher than within-level ones.
#   - Multilevel omega reliability per level, if you report scale reliability.
#   - The Japan latent means from fit_scalar_b — these are your actual effect
#     estimates, in latent-variable units, after adjusting for measurement.
###############################################################################

## ---------------------------------------------------------------------------
## 7. LATENT MEAN DIFFERENCES (only interpret if scalar invariance held)
## ---------------------------------------------------------------------------
parameterEstimates(fit_scalar_b, standardized = TRUE) %>%
  filter(op == "~1", lhs %in% c("POSb", "NEGb"), level == 2) %>%
  select(group, lhs, est, se, z, pvalue, ci.lower, ci.upper, std.all)

## ---------------------------------------------------------------------------
## 8. TROUBLESHOOTING
## ---------------------------------------------------------------------------
# "not supported" error        -> update lavaan; multigroup + multilevel needs
#                                 0.6-9 or later.
# non-convergence at level 2   -> too few persons, or a factor with little
#                                 between-person variance. Try simplifying
#                                 (e.g. a single between-level factor), or
#                                 constrain between-level residuals to zero.
# negative residual variances  -> Heywood case. Inspect
#                                 lavInspect(fit, "theta") per block; often
#                                 caused by an item with near-zero within-person
#                                 variance (floor effects on "afraid"/"angry").
# very slow fitting            -> expected; two-level 12-indicator multigroup
#                                 models can take several minutes.
# subscript out of bounds      -> the multilevel syntax is missing its explicit
#   (ov.names.l[[g]])             group: blocks. Both groups must be written
#                                 out separately, each with its own level: 1
#                                 and level: 2 sections, as in section 3.
# groups nested within levels  -> group: must be the OUTER block and level: the
#                                 inner one. lavaan rejects the reverse.
###############################################################################
# SENSE OF BELONGING
###############################################################################
library(tidyverse)
library(lavaan)

# Multigroup + multilevel models require lavaan >= 0.6-9. Check this first;
# older versions will simply error out on cfa(..., cluster=, group=).
packageVersion("lavaan")

## ---------------------------------------------------------------------------
## 1. DATA SETUP
## ---------------------------------------------------------------------------

data_jap <- read.csv("data/japan_clean_items.csv")
data_can <- read.csv("data/canada_clean_items.csv")

data_can$culture <- "Canada"
data_jap$culture <- "Japan"

# Make sure pids don't collide across samples
data_can$pid <- paste0("CAN_", data_can$pid)
data_jap$pid <- paste0("JAP_", data_jap$pid)

d <- rbind(data_can, data_jap)
d$culture <- factor(d$culture)          # group 1 = Canada, group 2 = Japan
d <- d[order(d$culture, d$pid), ]       # lavaan wants rows sorted by cluster

data_can$belong_30m
data_can$valued_30m
data_jap$belong_30m
data_jap$valued_30m

library(lavaan)

# ------------------------------------------------------------
# M0: Baseline (equal loadings assumed, not tested)
# Both loadings fixed to 1 at each level. Item intercepts are
# free in each culture. This model is saturated (df = 0), so it
# has perfect fit and serves only as a reference.
# ------------------------------------------------------------
m0 <- "
group: Canada
level: 1
  Bel_w =~ 1*belong_30m + 1*valued_30m
level: 2
  Bel_b =~ 1*belong_30m + 1*valued_30m

group: Japan
level: 1
  Bel_w =~ 1*belong_30m + 1*valued_30m
level: 2
  Bel_b =~ 1*belong_30m + 1*valued_30m
"

fit0 <- cfa(m0, data = d, cluster = "pid", group = "culture",
            estimator = "MLR")

# ------------------------------------------------------------
# M1: Between-level scalar invariance
# Item intercepts (estimated only at level 2) constrained equal
# across cultures via shared labels. The latent mean is fixed to 0
# in Canada and freely estimated in Japan.
# ------------------------------------------------------------
m1 <- "
group: Canada
level: 1
  Bel_w =~ 1*belong_30m + 1*valued_30m
level: 2
  Bel_b =~ 1*belong_30m + 1*valued_30m
  belong_30m ~ i1*1
  valued_30m ~ i2*1
  Bel_b ~ 0*1

group: Japan
level: 1
  Bel_w =~ 1*belong_30m + 1*valued_30m
level: 2
  Bel_b =~ 1*belong_30m + 1*valued_30m
  belong_30m ~ i1*1
  valued_30m ~ i2*1
  Bel_b ~ NA*1
"

fit1 <- cfa(m1, data = d, cluster = "pid", group = "culture",
            estimator = "MLR")

# ------------------------------------------------------------
# Scalar test
# Because M0 is saturated, M1's scaled chi-square (1 df) is the
# test of scalar invariance. Non-significant = invariance supported.
# ------------------------------------------------------------
fitMeasures(fit1, c("chisq.scaled", "df", "pvalue.scaled"))

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------
# Latent mean difference (Japan vs Canada) under scalar invariance
subset(parameterEstimates(fit1), op == "~1" & lhs == "Bel_b")

# Residual variances: negative values (Heywood cases), common at
# the between level with 2 items, mean the model is misspecified
subset(parameterEstimates(fit0), op == "~~" & lhs == rhs)

