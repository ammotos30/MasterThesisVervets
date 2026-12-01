# ============================================================
# TFM — FOOD PROVISIONING & REPUTATION IN VERVET MONKEYS
# 01 — VARIABILITY: SOURCES OF VARIATION IN BASELINE
# Author: Antonio Martinez
# ============================================================
# 4A  Marginal confounder screening (Kruskal-Wallis per factor)
# 4A' Observer effects
# 4B  Joint confounder model (ordbeta GLMM) — each effect conditional
#     on the others
# 4C  Validation of the joint model (drop-one REs + DHARMa)
#
# Inputs : state_after_00.RData (session_rates, helpers)
# ============================================================
# ------------------------------------------------------------
# Packages
# ------------------------------------------------------------
# Every package used anywhere in the pipeline is declared once, in
# 00_setup_load_clean.R, and nowhere else. This script attaches none of
# its own.
#
# The guard exists because load() restores OBJECTS but not ATTACHED
# PACKAGES. A session that only loads the .RData snapshot therefore has
# the data and none of the namespaces, and the failure surfaces many
# lines later as an unrelated "could not find function" error. Attaching
# from the vector 00 defines keeps the declaration in one place while
# letting this script run on its own.
if (!"package:glmmTMB" %in% search()) {
  if (!exists("TFM_PACKAGES"))
    stop("Run 00_setup_load_clean.R first: it declares the package set.")
  invisible(lapply(TFM_PACKAGES, library, character.only = TRUE))
}
stopifnot(exists("TFM_PACKAGES"))

# ------------------------------------------------------------
# 4A — Sources of variation in baseline affiliative rates
# Possible confounds are identified here so that they can be
# controlled downstream.
# ------------------------------------------------------------

# Normal sessions only: experimental sessions are excluded to avoid
# contamination from experimental effects.
normal_sessions <- session_rates %>%
  filter(session_type == "normal")

cat("\n--- NAs in key variables of normal_sessions ---\n")
normal_sessions %>%
  summarise(n = n(),
            na_time_zone = sum(is.na(time_zone)),
            na_date      = sum(is.na(date)),
            na_group     = sum(is.na(Group)),
            na_observer  = sum(is.na(observer1))) %>%
  print()


# --- 4A.1 TimeZone ---
# Circadian confound, and the reason TimeZone is carried as a covariate
# in the models.
#
# About half the sessions record no affiliation at all, so both the
# proportion of zero sessions and the size of the positive rates
# contribute to the rank statistic. The summary table reports both.
cat("\n=== TIMEZONE ===\n")
ns_clean <- normal_sessions %>% filter(!is.na(time_zone))

cat("Sessions with zero affiliation:",
    sprintf("%.1f%%\n", 100 * mean(ns_clean$aff_rate == 0)))

# Non-parametric: rates are heavily zero-inflated and non-normal.
kw_tz <- kruskal.test(aff_rate ~ time_zone, data = ns_clean)
print(kw_tz)

# Post-hoc Dunn (Bonferroni; only 3 pairwise comparisons). The printed
# table truncates the level names, so the contrasts are, in order,
# TimeZone1 vs 2, TimeZone1 vs 3 and TimeZone2 vs 3.
dunn.test(x = ns_clean$aff_rate, g = ns_clean$time_zone, method = "bonferroni")

cat("\n - Affiliative rates per TimeZone -\n")
ns_clean %>%
  group_by(time_zone) %>%
  summarise(n = n(),
            pct_zero      = round(100 * mean(aff_rate == 0), 1),
            mean_aff_rate = round(mean(aff_rate), 4),
            mean_nonzero  = round(mean(aff_rate[aff_rate > 0]), 4),
            .groups = "drop") %>%
  print()


# --- Structural imbalance from the experimental protocol ---
# PRE0 focals precede provisioning and POS focals follow it, so the two
# phases are almost separated across time zones, as the table below
# shows. TimeZone2 is also the most affiliative window at baseline, so
# an uncontrolled PRE0 to POS comparison would absorb a circadian
# increase on top of any experimental effect. This is why TimeZone
# enters the models as a covariate.
#
# CAVEAT: the same near-separation makes TimeZone and experimental phase
# strongly collinear. Check VIF in the fitted models; TimeZone3 carries
# almost no experimental data and may need collapsing with TimeZone2 if
# convergence suffers.
cat("\n- Phase x time_zone (PRE0/POS imbalance) -\n")
file_analysis %>%
  filter(experimen_tag %in% exp_starts) %>%
  mutate(fase = case_when(experimen_tag == "PRE0"        ~ "PRE0",
                          grepl("POS",  experimen_tag)   ~ "POS",
                          grepl("CONT", experimen_tag)   ~ "CONT")) %>%
  count(fase, time_zone) %>%
  tidyr::pivot_wider(names_from = time_zone, values_from = n, values_fill = 0) %>%
  print()


# --- 4A.2 Month ---
# Seasonal variation in baseline affiliative rate: the reason a
# (1|month) random effect is carried downstream. No pairwise post-hoc is
# run, since no downstream analysis interprets month-to-month contrasts.
#
# Baseline rates are low and stable through the first year of data and
# rise from 2025-10 onwards. Observer numbers are stable throughout, so
# this is not a sampling artefact. The rise begins within the
# experimental period and outlasts it, so a naive before/after
# comparison would confound it with the experimental effect. The
# specialist-comparison contrast is unaffected, both male types being
# sampled within the same months, but any model estimating a level shift
# over time must carry a trend term common to both types.
cat("\n=== MONTH ===\n")
ns_month <- normal_sessions %>%
  mutate(month = format(date, "%Y-%m")) %>%
  filter(!is.na(month), month != "NA-NA")

kw_month <- kruskal.test(aff_rate ~ month, data = ns_month)
print(kw_month)

cat("\n - Affiliative rates per month -\n")
ns_month %>%
  group_by(month) %>%
  summarise(n         = n(),
            n_obs     = n_distinct(observer1),
            pct_zero  = round(100 * mean(aff_rate == 0), 1),
            mean_aff  = round(mean(aff_rate), 4),
            .groups   = "drop") %>%
  print(n = 20)


# --- 4A.3 Group ---
# Affiliative rates do not differ across Baie Dankie, Kubu and Noha at
# baseline, despite differing group sizes and composition. A group
# random effect is therefore optional and carried only as a safeguard.
cat("\n=== GROUP ===\n")
kw_group <- kruskal.test(aff_rate ~ Group, data = normal_sessions)
print(kw_group)

if (kw_group$p.value < 0.05) {
  cat("\n=== POST-HOC (Bonferroni) ===\n")
  dunn.test(x = normal_sessions$aff_rate, g = normal_sessions$Group,
            method = "bonferroni")
}

cat("\n - Affiliative rates per group -\n")
normal_sessions %>%
  group_by(Group) %>%
  summarise(n        = n(),
            pct_zero = round(100 * mean(aff_rate == 0), 1),
            mean_aff = round(mean(aff_rate), 4),
            .groups  = "drop") %>%
  print()


# --- 4A.4 Observer ---
# The marginal test cannot separate observer identity from what each
# observer sampled: observers differ in group, in period and in which
# individuals they followed. A significant result here is expected and
# uninformative on its own, which is why 4A' partitions the variance and
# checks the two confounds that would matter for the design.
cat("\n=== OBSERVER ===\n")
ns_observer <- normal_sessions %>% filter(!is.na(observer1))
kw_observer <- kruskal.test(aff_rate ~ observer1, data = ns_observer)
print(kw_observer)


# --- 4A summary ---
# Marginal tests only: the joint model in 4B re-evaluates each effect
# conditional on the others and takes precedence.
cat("\n=== SECTION 4A COMPLETE — marginal screening ===\n")
data.frame(
  variable = c("TimeZone", "Month", "Group", "Observer"),
  chi2     = round(c(kw_tz$statistic, kw_month$statistic,
                     kw_group$statistic, kw_observer$statistic), 1),
  p        = signif(c(kw_tz$p.value, kw_month$p.value,
                      kw_group$p.value, kw_observer$p.value), 2),
  decision = c("covariate", "(1|month)", "RE optional", "see 4A'")
) %>%
  print(row.names = FALSE)


# ============================================================
# 4A' — OBSERVER EFFECTS
# ============================================================
# All observers passed the standard IVP inter-observer reliability test
# (Cohen's kappa above 0.80 per behavioural category) before data
# collection, following the protocol used at this site (Dongre et al.
# 2024). Kappa certifies that two observers assign the same codes to the
# same events. It cannot detect systematic differences in mean recorded
# rate between observers who sampled different sessions, nor confounding
# between observer identity and study design. The three checks below
# address those two gaps.

# --- (a) Variance attributable to observer ---
# ICC = proportion of session-level variance explained by observer
# identity. A small value means observer identity is a minor source of
# variation relative to session-to-session noise.
cat("\n=== OBSERVER VARIANCE COMPONENT ===\n")
m_obs <- glmmTMB(aff_rate ~ 1 + (1 | observer1),
                 family = ordbeta, data = ns_observer)
print(performance::icc(m_obs))

# --- (b) Observer x group co-assignment ---
# Observers who work in a single group make observer and group variance
# partly non-separable. Of limited consequence here, since group shows no
# baseline effect (4A.3). The counts are printed below.
cat("\n=== OBSERVER-GROUP ASSIGNMENT ===\n")
observer_group_table <- normal_sessions %>%
  count(observer1, Group) %>%
  tidyr::pivot_wider(names_from = Group, values_from = n, values_fill = 0) %>%
  mutate(total    = `Baie Dankie` + Kubu + Noha,
         n_groups = (`Baie Dankie` > 0) + (Kubu > 0) + (Noha > 0)) %>%
  filter(total >= 5) %>%
  arrange(desc(total))
print(observer_group_table, n = 30)
cat("Observers with >= 5 sessions:", nrow(observer_group_table), "\n")
print(count(observer_group_table, n_groups))


# --- (c) Observer x male type ---
# If observers were confounded with male type, an observer effect could
# manufacture the specialist-comparison contrast. The counts below show
# how many observer x group combinations sampled only one type, and what
# share of sessions they hold.
cat("\n=== OBSERVER x MALE TYPE ===\n")
obs_by_type <- session_rates %>%
  filter(indi1 %in% manual_males, session_type == "normal",
         !is.na(observer1)) %>%
  mutate(type = ifelse(indi1 %in% specialists, "specialist", "comparison")) %>%
  count(Group, observer1, type) %>%
  tidyr::pivot_wider(names_from = type, values_from = n, values_fill = 0) %>%
  arrange(Group, desc(specialist + comparison))

n_single_type <- sum(obs_by_type$comparison[obs_by_type$specialist == 0]) +
  sum(obs_by_type$specialist[obs_by_type$comparison == 0])
n_total_sessions <- sum(obs_by_type$comparison + obs_by_type$specialist)

cat("Combinations with only comparison males:", sum(obs_by_type$specialist == 0),
    "| only specialists:", sum(obs_by_type$comparison == 0),
    "| of", nrow(obs_by_type), "\n")
cat("Sessions in single-type combinations:", n_single_type,
    "of", n_total_sessions,
    sprintf("(%.1f%%)\n", 100 * n_single_type / n_total_sessions))
print(obs_by_type, n = 45)


# ============================================================
# 4B — Joint confounder model (ordbeta GLMM)
# ============================================================
# The 4A tests evaluate each factor in isolation, but the factors are
# not independent: many observers work in a single group,
# pre-experimental months are TimeZone1-heavy while post-experimental
# months are TimeZone2-heavy, and sessions are nested within
# individuals. This model re-estimates each effect conditional on the
# others, using the same family as the main 5C models. Group and
# TimeZone stay fixed, having three interpretable levels each; month,
# individual and observer enter as random effects.
# Reference levels: TimeZone1 and Baie Dankie.
cat("\n=== 4B — Joint confounder model ===\n")

data_conf <- normal_sessions %>%
  mutate(month = format(date, "%Y-%m")) %>%
  filter(!is.na(time_zone), !is.na(month), !is.na(indi1),
         !is.na(observer1), !is.na(Group), !is.na(aff_rate))

cat(sprintf("n = %d sessions | %d individuals | %d observers | %d months\n",
            nrow(data_conf), n_distinct(data_conf$indi1),
            n_distinct(data_conf$observer1), n_distinct(data_conf$month)))

model_conf <- glmmTMB(
  aff_rate ~ time_zone + Group + (1 | month) + (1 | indi1) + (1 | observer1),
  data = data_conf, family = ordbeta()
)
print(summary(model_conf))

# Odds ratios for the fixed effects
fe <- summary(model_conf)$coefficients$cond
cat("\nOdds ratios:\n")
print(round(data.frame(OR = exp(fe[, 1]), p = fe[, 4]), 3))

# Multicollinearity among FIXED effects only. The observer-group
# confound is absorbed by (1|observer1), so a low VIF here does not rule
# it out. This model contains normal sessions only, so the TimeZone x
# phase collinearity flagged in 4A.1 must be re-checked in the 5C
# models.
print(performance::check_collinearity(model_conf))

# Conditional results: TimeZone survives both contrasts; Group is null
# marginally and conditionally. Individual is the largest variance
# component and observer the smallest.


# ============================================================
# 4C — Model validation: drop-one REs + DHARMa
# ============================================================
# Same protocol (Section 1F helpers) is reused on every downstream GLMM.
#
# Drop-one asks whether each random effect earns its place; DHARMa asks
# whether the ordered beta family fits. All three random effects are
# justified and their ranking matches the variance components in 4B.
# Dispersion, outliers and zero-inflation pass; only the KS uniformity
# test flags, which is expected at this sample size, where it detects
# negligible departures. ordbeta is adequate for the confounder-
# screening purpose of this model.
cat("\n=== 4C — Validation of the 4B joint model ===\n")

null_models_drop_one(model_conf)
dharma_4B <- dharma_diagnostics(model_conf, plot = TRUE)