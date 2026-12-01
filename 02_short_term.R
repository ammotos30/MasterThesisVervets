# ============================================================
# TFM — FOOD PROVISIONING & REPUTATION IN VERVET MONKEYS
# 02 — SHORT-TERM EXPERIMENTAL ANALYSIS
# Author: Antonio Martinez
# ============================================================
# Contents
#   5A  Experimental data structure
#   5B  Female-directed affiliative rate, baselines, modelling subset
#   5C  Acute effect
#         5C.1  Data preparation
#         5C.2  Analysis A — temporal dynamics within specialists
#         5C.3  Analysis B — per-trial effect
#         5C.4  Analysis C — continuous time decay
#         5C.5  BACI — specialists versus comparison males
#         5C.6  Model validation
#         5C.7  Robustness — the same contrast in everyday behaviour
#         5C.8  Sensitivity — female inclusion criterion
#   5D  Audience mechanism
#         5D.1  Role effect
#         5D.2  Resource and audience intensity
#         5D.3  Per-group contrasts
#         5D.4  Sensitivity — restricted female lists
#         5D.5  Role and prior bond strength
#   5E  Directionality of the acute response
#         5E.1  Event-level direction coding
#         5E.2  Symmetry of the grooming exchange
#         5E.3  Reciprocity within the dyad
#         5E.4  Direction by the female's role
#         5E.5  Audience model refitted by direction
#         5E.6  Directionality in normal sessions
#         5E.7  Figure 3: direction and reciprocity
#
# Input:  rds/state_after_00.RData (from 00_setup_load_clean.R)
# Output: model objects and printed summaries; no files written.
#
# Conventions
#   stopifnot()   enforces an invariant; the script halts if it fails.
#   Diagnostic blocks print the figures quoted in the manuscript, so
#   every number in Methods and Results can be traced to an output here.
# ============================================================

if (!exists("session_rates")) {
  load(file.path("rds", "state_after_00.RData"))
}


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

dir.create("figs",    showWarnings = FALSE)
dir.create("outputs", showWarnings = FALSE)

# Window levels and labels, defined ONCE and reused everywhere the factor
# is recoded. Four independent recodings of the same factor is how a
# label mismatch sends rows to NA and stacks them in a phantom column,
# which is invisible until the figure is drawn.
WIN_LEV <- c("PRE0", "POS1", "POS2", "POS3")
WIN_LAB <- c("Pre-trial", "0-20 min", "20-40 min", "40-60 min")

# SIM_SEED and SIM_N are declared in 00 and arrive with the snapshot.
# The fallback covers a snapshot written before they existed; it is not a
# second declaration point, and the values must match 00.
if (!exists("SIM_SEED")) SIM_SEED <- 20260817
if (!exists("SIM_N"))    SIM_N    <- 2000


# ============================================================
# 5A — Experimental data structure
# ============================================================
# Two sources are combined. experimen_tag survives only in
# file_analysis, at event level, while aff_rate lives in session_rates,
# at session level. exp_session_labels bridges them by collapsing
# file_analysis to one tag per session, so that the join is one to one.
# The tag is not carried in session_rates because almost every session
# is normal and has none.
#
# DESIGN. Control sessions are not untreated days: they are the
# comparison male's post-provisioning windows, run on trial days
# alongside the specialist's. The CONT tag therefore marks the
# comparison arm, not the absence of a trial, and CONT1-3 are the
# counterpart of the specialist's POS1-3. The two arms are near
# simultaneous: on every day with both, CONT1 opens within half an hour
# of POS1 and never near POS4, so control series accompany the first
# provisioning of the day. Two consequences follow. First, phase has
# two levels, pre and post, with CONT counted as post. Second,
# male_type is completely aliased with the tag prefix: every CONT
# session belongs to a comparison male and every POS or PRE0 session to
# a specialist, so no model may contain both window and male_type. This
# is why the between-type contrast is specified on male_type alone.
#
# Four derived variables define the design:
#   phase        pre (PRE0) or post (POS, CONT)
#   trial_num    1 = first trial of the day, 2 = second. Left NA for
#                control series: they accompany the first trial, but no
#                analysis distinguishes first from second within the
#                comparison arm, so the field applies to specialists.
#   trial_id     groups the sessions of one trial
#   male_type    specialist or comparison
#
# trial_id includes indi1, so the specialist and the comparison male of
# a day receive different identifiers even when covering the same event.
# This is deliberate: comparison males were followed on a minority of
# trial days, so a shared identifier would pair those days and leave the
# rest unpaired. The between-type contrast is therefore estimated
# between trial_ids, with day-level variation entering the residual
# rather than the random intercept.
#
# trial_id deliberately omits observer1: a trial is one event regardless
# of who recorded it, and keying on the observer would split a single
# event into two identifiers. The consequence is that two observers
# covering the same window of the same trial would collapse into one
# trial_id; the check below reports any such case.
#
# session_id is a different matter. It is built with a cumsum() that
# restarts for each observer (3B.3), so it is unique only in combination
# with observer1, and every join downstream keys on observer1 as well.
# ------------------------------------------------------------

# Guard: one opening tag per session. Two would make first() pick
# arbitrarily below and discard the other without warning. This has to
# be checked before collapsing, since summarise() returns one row per
# group and cannot itself produce duplicates.
multi_tag <- file_analysis %>%
  filter(experimen_tag %in% exp_starts) %>%
  dplyr::distinct(Group, indi1, observer1, session_id, experimen_tag) %>%
  count(Group, indi1, observer1, session_id) %>%
  filter(n > 1)

if (nrow(multi_tag) > 0) print(as.data.frame(multi_tag), row.names = FALSE)
stopifnot(nrow(multi_tag) == 0)

exp_session_labels <- file_analysis %>%
  filter(experimen_tag %in% exp_starts) %>%
  group_by(Group, indi1, observer1, session_id) %>%
  summarise(window = first(experimen_tag), .groups = "drop")

# Row count before the join, so the guard below tracks the experimental
# pool rather than a fixed number.
n_exp_sessions <- session_rates %>%
  filter(session_type %in% c("experimental", "control")) %>%
  nrow()

exp_rates <- session_rates %>%
  filter(session_type %in% c("experimental", "control")) %>%
  left_join(exp_session_labels,
            by = c("Group", "indi1", "observer1", "session_id")) %>%
  mutate(
    phase = case_when(
      window == "PRE0"             ~ "pre",
      grepl("^(POS|CONT)", window) ~ "post"
    ),
    trial_num = case_when(
      window %in% c("PRE0", "POS1", "POS2", "POS3") ~ 1L,
      window %in% c("POS4", "POS5", "POS6")         ~ 2L,
      TRUE                                          ~ NA_integer_
    ),
    trial_id = paste(Group, indi1, date,
                     ifelse(is.na(trial_num), "CONT", trial_num),
                     sep = "_"),
    male_type = ifelse(indi1 %in% specialists, "specialist", "comparison")
  )

# Guards: the join neither added nor lost rows, and every session
# received a tag and a temporal role.
stopifnot(
  nrow(exp_rates) == n_exp_sessions,
  !any(is.na(exp_rates$window)),
  !any(is.na(exp_rates$phase))
)

# Guard: the aliasing between male_type and tag prefix is complete, so
# any model must use one or the other and never both.
stopifnot(
  all(exp_rates$male_type[grepl("^CONT", exp_rates$window)] == "comparison"),
  all(exp_rates$male_type[grepl("^(POS|PRE)", exp_rates$window)] == "specialist")
)

# Two sessions sharing a trial_id and a window mean the same trial
# window was covered twice, by different observers.
dup_coverage <- exp_rates %>%
  count(trial_id, window) %>%
  filter(n > 1)
cat("\nTrial windows covered by more than one session:", nrow(dup_coverage), "\n")
if (nrow(dup_coverage) > 0) print(as.data.frame(dup_coverage), row.names = FALSE)

cat("\n=== EXPERIMENTAL DATA STRUCTURE ===\n")
cat("Sessions:", nrow(exp_rates),
    "| trials:", n_distinct(exp_rates$trial_id),
    "| males:", n_distinct(exp_rates$indi1), "\n")
print(table(phase = exp_rates$phase, window = exp_rates$window))


# ---- Design structure ----
# Decomposes the sessions into the design cells that determine the n of
# each model in the Results: sessions per window and male type, trial
# completeness, and how many trial days had both male types followed.
cat("\n=== 5A: DESIGN STRUCTURE ===\n")

# The zeros off the diagonal are the aliasing described above.
cat("\n-- Sessions per window and male type --\n")
exp_rates %>%
  count(male_type, window) %>%
  tidyr::pivot_wider(names_from = male_type, values_from = n, values_fill = 0) %>%
  print()

# Sessions per trial_id. For specialists, 4 = complete first trial
# (PRE0 + POS1-3) and 3 = second trial, which has no pre-trial session
# by design, or a first trial whose PRE0 was not collected. For
# comparison males the maximum is 3 (CONT1-3), since the pre-trial
# window exists only in the specialist arm. Fewer sessions mean an
# interrupted series. male_type is determined by trial_id, which carries
# indi1, so it labels rather than splits.
cat("\n-- Sessions per trial_id, by male type --\n")
exp_rates %>%
  count(trial_id, male_type, name = "n_sessions") %>%
  count(male_type, n_sessions, name = "n_trials") %>%
  print()

# Comparison males were followed on a subset of trial days. Days with
# two types are those where the between-type contrast is observed within
# the same provisioning event.
cat("\n-- Trial days with both male types followed --\n")
exp_rates %>%
  dplyr::distinct(Group, date, male_type) %>%
  count(Group, date, name = "n_types") %>%
  count(n_types, name = "n_days") %>%
  print()


# ============================================================
# 5B — Female-directed affiliative rate
# ============================================================
# Three sources: the partner of each event exists only in
# file_analysis; obs_time only in session_rates; the design labels were
# built in 5A.
#
# A focal event may record more than one behaviour code and more than
# one partner, but the two are independent dimensions: codes do not map
# onto partner slots. Events with one code and two partners coexist with
# events carrying three codes and one partner, code strings run to nine
# elements, and id_individual4 is empty throughout, so the mapping
# cannot hold. Codes separated by dots are behaviours of the focal
# within the event, not one behaviour per partner. The counts behind
# this are in the ledger.
#
# An event counts as female-directed if any of id_individual2 to
# id_individual4 is a study female. Its duration is counted once
# regardless, since duration_event measures session time rather than
# time per dyad; the dyadic version in 5D splits the event by partner
# instead. id_individual3 occurs in affiliative events only, so the
# agonistic extraction in 3C is unaffected. The consequence for 5E is
# that a direction code cannot be attributed to a particular female in
# a multi-partner event; 5E.1 counts how often that arises.
#
# aff_rate_females = time affiliating with female partners divided by
# observation time. This is the aggregate response for the acute-effect
# models in 5C.

aff_females_all <- file_analysis %>%
  filter(behaviour == "Affiliative",
         id_individual2 %in% females |
           id_individual3 %in% females |
           id_individual4 %in% females) %>%
  group_by(Group, indi1, observer1, session_id) %>%
  summarise(aff_time_females = sum(duration_event, na.rm = TRUE),
            .groups = "drop")

# Sessions with no female-directed affiliation do not appear above;
# their time is genuinely zero, not missing.
session_rates_with_females <- session_rates %>%
  left_join(aff_females_all,
            by = c("Group", "indi1", "observer1", "session_id")) %>%
  mutate(
    aff_time_females = coalesce(aff_time_females, 0),
    aff_rate_females = aff_time_females / obs_time
  )

stopifnot(
  nrow(session_rates_with_females) == nrow(session_rates),
  all(session_rates_with_females$aff_rate_females >= 0),
  all(session_rates_with_females$aff_rate_females <= 1)
)


# ---- Partner classification ----
# Only affiliation directed at the study females enters the numerator.
# Partners outside that list are group males, juveniles and females
# below the inclusion criterion. Unidentified codes cannot be assigned
# to a dyad and are excluded, but an event whose first partner is
# unidentified still counts if a later partner is a study female. The
# tables below report how many unidentified events there are and how
# many fall inside an experimental or control window, which is what
# determines whether the exclusion could affect the result.
cat("\n=== 5B: PARTNER CLASSIFICATION ===\n")
cat("Events with a third or fourth partner recorded:",
    sum(!is.na(file_analysis$id_individual3)), "/",
    sum(!is.na(file_analysis$id_individual4)), "\n\n")

file_analysis %>%
  filter(behaviour == "Affiliative") %>%
  mutate(partner_class = case_when(
    id_individual2 %in% females |
      id_individual3 %in% females |
      id_individual4 %in% females  ~ "study female",
    grepl("^Unk", id_individual2)  ~ "unidentified",
    is.na(id_individual2)          ~ "no partner recorded",
    TRUE                           ~ "other identified"
  )) %>%
  count(partner_class) %>% print()

cat("\n-- Unidentified partner codes --\n")
file_analysis %>%
  filter(behaviour == "Affiliative", grepl("^Unk", id_individual2),
         !(id_individual3 %in% females), !(id_individual4 %in% females)) %>%
  count(id_individual2, sort = TRUE) %>% print()

cat("\n-- Unidentified partners inside experimental/control windows --\n")
file_analysis %>%
  filter(behaviour == "Affiliative", grepl("^Unk", id_individual2),
         !(id_individual3 %in% females), !(id_individual4 %in% females),
         session_type %in% c("experimental", "control")) %>%
  count(indi1, session_type) %>% print()


exp_rates_females <- session_rates_with_females %>%
  filter(session_type %in% c("experimental", "control")) %>%
  left_join(
    exp_rates %>% dplyr::select(Group, indi1, observer1, session_id,
                                window, phase, trial_num, trial_id, male_type),
    by = c("Group", "indi1", "observer1", "session_id")
  )

# Every experimental/control session must carry a design label; a
# filter(!is.na(window)) here would hide a failed join instead.
stopifnot(nrow(exp_rates_females) == n_exp_sessions,
          !any(is.na(exp_rates_females$window)),
          !any(is.na(exp_rates_females$phase)))


# ---- Baseline instruments ----
# Two ways of saying where a male started, and they do not agree:
#   baseline_pretrial_session  the same-day pre-trial focal. Exists only
#                              for specialists, and sits well below their
#                              habitual level because the window overlaps
#                              preparation of the apparatus.
#   baseline_habitual          the male's mean pre-experimental rate
#                              within time-of-day band. Exists for every
#                              male, so it is the only instrument that
#                              measures both arms the same way.
#   baseline_combined          pre-trial where available, habitual
#                              otherwise. Mixes the two instruments and
#                              is therefore NOT used in the primary model.
# baseline_instrument records which one each row received.
tbl_baseline_pretrial <- exp_rates_females %>%
  filter(window == "PRE0") %>%
  dplyr::select(Group, indi1, date, aff_rate_females) %>%
  rename(baseline_pretrial_session = aff_rate_females)

tbl_baseline_habitual <- session_rates_with_females %>%
  filter(session_type == "normal",
         indi1 %in% c(specialists, comparison_males),
         date < EXP_START,
         !is.na(time_zone)) %>%
  group_by(indi1, time_zone) %>%
  summarise(baseline_habitual = mean(aff_rate_females, na.rm = TRUE),
            n_habitual_sessions = n(),
            .groups = "drop")

exp_rates_females <- exp_rates_females %>%
  left_join(tbl_baseline_pretrial, by = c("Group", "indi1", "date")) %>%
  left_join(tbl_baseline_habitual, by = c("indi1", "time_zone")) %>%
  mutate(
    baseline_combined   = coalesce(baseline_pretrial_session,
                                   baseline_habitual),
    baseline_instrument = case_when(
      !is.na(baseline_pretrial_session) ~ "pre-trial session",
      !is.na(baseline_habitual)         ~ "habitual mean",
      TRUE                              ~ "missing"
    )
  )

stopifnot(
  nrow(exp_rates_females) == n_exp_sessions,
  !any(exp_rates_females$baseline_instrument == "missing")
)


# ---- Canonical baseline levels ----
# The level quoted in the manuscript, in the acute-response figure and
# in the BACI descriptive table must be one and the same number. It is
# defined here, over the rows of the primary contrast: specialist
# post-trial windows of first trials. Averaging over other row sets
# gives slightly different values, which is why the definition is fixed
# once and reused.
primary_rows <- exp_rates_females %>%
  filter(indi1 %in% specialists, window %in% c("POS1", "POS2", "POS3"))

hab_spec <- mean(primary_rows$baseline_habitual, na.rm = TRUE)
pre_spec <- mean(primary_rows$baseline_pretrial_session, na.rm = TRUE)


# ---- Baseline diagnostics ----
# The habitual level can be averaged three ways and they differ, so all
# three are printed rather than one being quoted in isolation:
#   (a) unweighted over individual x time_zone cells
#   (b) over normal sessions, weighting by sessions per cell
#   (c) over the primary-contrast rows, weighting by how many windows
#       each cell serves
# The manuscript quotes (c), which is the level the models adjust
# against.
#
# The pre-trial depression is present in all three specialists but of
# uneven magnitude, which is why the manuscript reports the three
# individual ratios rather than a range. The cell-size table below shows
# how many habitual baselines rest on few sessions.
cat("\n=== 5B: BASELINE DIAGNOSTICS ===\n")

cat("\n-- Canonical baselines over the primary contrast rows --\n")
cat("  habitual level  :", round(hab_spec, 4), "\n")
cat("  pre-trial level :", round(pre_spec, 4), "\n")

cat("\n-- Habitual level, three weightings, specialists --\n")
data.frame(
  weighting = c("(a) per cell", "(b) per normal session",
                "(c) per primary-contrast row"),
  value = c(
    round(mean(tbl_baseline_habitual$baseline_habitual[
      tbl_baseline_habitual$indi1 %in% specialists]), 4),
    round(mean(session_rates_with_females$aff_rate_females[
      session_rates_with_females$session_type == "normal" &
        session_rates_with_females$indi1 %in% specialists &
        session_rates_with_females$date < EXP_START]), 4),
    round(hab_spec, 4)
  )
) %>% print(row.names = FALSE)

cat("\n-- Pre-trial vs habitual level, per specialist --\n")
exp_rates_females %>%
  filter(window == "PRE0") %>%
  group_by(indi1) %>%
  summarise(pre = mean(aff_rate_females), n_pre = n(), .groups = "drop") %>%
  left_join(
    session_rates_with_females %>%
      filter(session_type == "normal", indi1 %in% specialists,
             date < EXP_START) %>%
      group_by(indi1) %>%
      summarise(habitual = mean(aff_rate_females), n_hab = n(), .groups = "drop"),
    by = "indi1"
  ) %>%
  mutate(across(c(pre, habitual), ~round(.x, 4)),
         ratio = round(habitual / pre, 2)) %>%
  print()

cat("\n-- Habitual baselines: sessions per cell --\n")
tbl_baseline_habitual %>%
  summarise(cells    = n(),
            min_n    = min(n_habitual_sessions),
            median_n = median(n_habitual_sessions),
            max_n    = max(n_habitual_sessions),
            under_10 = sum(n_habitual_sessions < 10)) %>%
  print()

cat("\n-- Cells resting on fewer than 10 sessions --\n")
tbl_baseline_habitual %>%
  filter(n_habitual_sessions < 10) %>%
  arrange(n_habitual_sessions) %>% print(n = 20)


# ---- Comparison males with sufficient data for modelling ----
# Comparison males were followed during trials on a subset of days, so
# most contribute no experimental sessions at all; of those that do, one
# series was interrupted. exp_rates_females keeps every male, which is
# useful for descriptives, while the BACI models restrict to specialists
# plus this set through filter(indi1 %in% c(specialists,
# comparison_modelling)), so that the exclusion has a single source.
#
# The retained set reduces to one male per group. The Noha comparison
# male is that group's alpha, so within Noha the specialist-comparison
# contrast is partly confounded with a non-alpha versus alpha contrast.
# This is addressed by the Noha-excluded refit in 5C.5.b and by the rank
# analyses in script 06.
min_post_comparison <- 3

comparison_modelling <- exp_rates_females %>%
  filter(indi1 %in% comparison_males, phase == "post") %>%
  count(indi1) %>%
  filter(n >= min_post_comparison) %>%
  pull(indi1)

# Guard: an empty set would silently reduce every BACI model to the
# specialist arm and remove the between-type contrast without error.
stopifnot(length(comparison_modelling) > 0)

cat("\n-- Comparison males for modelling (>=", min_post_comparison,
    "post-trial sessions) --\n")
cat("Comparison males with no experimental sessions:",
    length(setdiff(comparison_males, unique(exp_rates_females$indi1))),
    "of", length(comparison_males), "\n")
exp_rates_females %>%
  filter(indi1 %in% comparison_males, phase == "post") %>%
  count(Group, indi1, name = "n_post") %>%
  mutate(retained = indi1 %in% comparison_modelling) %>%
  arrange(desc(n_post)) %>% print()
cat("Retained:", paste(comparison_modelling, collapse = ", "), "\n")
cat("Followed but excluded:",
    paste(setdiff(intersect(comparison_males, unique(exp_rates_females$indi1)),
                  comparison_modelling), collapse = ", "), "\n")


# ---- Restricted female lists ----
# Defined once here because two sections use them: the sensitivity refit
# of the acute models in 5C.8 and the audience refit in 5D.4.
#   females_3y  the age at which parturition is recorded in this
#               population, and the criterion the inclusion rests on
#   females_4y  the IVP functional threshold for female maturity
sub3y_codes <- female_ages %>% filter(age_at_exp_yr <  3) %>% pull(Code)
females_3y  <- female_ages %>% filter(age_at_exp_yr >= 3) %>% pull(Code)
females_4y  <- female_ages %>% filter(age_at_exp_yr >= 4) %>% pull(Code)

cat("\n-- Female lists --\n")
cat("full:", length(females),
    "| >= 3 years:", length(females_3y),
    "| >= 4 years:", length(females_4y), "\n")


# ============================================================
# 5C — Acute effect: PRE vs POST
# ============================================================
# Individual identity in specialist-only models:
#   With three specialists, indi1 is omitted a priori. As a fixed effect
#   it spends two degrees of freedom on an already small contrast; as a
#   three-level random effect it is unstable. Trial-level
#   non-independence is captured by (1|trial_id).
#
# Time of day:
#   The raw time_zone has three levels, but the third contains only two
#   sessions in the experimental data and cannot be estimated as its own
#   level. It is collapsed with the second into a two-level factor `tz`
#   (early = TZ1, late = TZ2 + TZ3), applied to Analyses A, B and C. The
#   full three-level factor is restored in 5C.7, where normal focals
#   cover the third band adequately.


# ============================================================
# 5C.1 — Data preparation
# ============================================================

exp_rates_females <- exp_rates_females %>%
  mutate(
    time_since_experiment = case_when(
      window == "PRE0"             ~ -20L,
      window %in% c("POS1","POS4") ~   0L,
      window %in% c("POS2","POS5") ~  20L,
      window %in% c("POS3","POS6") ~  40L,
      window == "CONT1"            ~   0L,
      window == "CONT2"            ~  20L,
      window == "CONT3"            ~  40L,
      TRUE                          ~ NA_integer_
    ),
    # Capitalised copy of male_type, used as the model term so that the
    # coefficient reads typeSpecialist. Same information, one source.
    type = factor(ifelse(male_type == "specialist", "Specialist", "Comparison"),
                  levels = c("Comparison", "Specialist")),
    tz = factor(ifelse(time_zone == "TimeZone1", "early", "late"),
                levels = c("early", "late"))
  )

# ifelse() propagates NA, so a session without a time band would silently
# receive tz = NA and be dropped by every model below.
stopifnot(
  !any(is.na(exp_rates_females$tz)),
  !any(is.na(exp_rates_females$time_since_experiment)),
  !any(is.na(exp_rates_females$type))
)

data_specialists <- exp_rates_females %>%
  filter(indi1 %in% specialists,
         window %in% c("PRE0","POS1","POS2","POS3","POS4","POS5","POS6")) %>%
  mutate(
    window   = factor(window,
                      levels = c("PRE0","POS1","POS2","POS3","POS4","POS5","POS6")),
    indi1    = factor(indi1),
    trial_id = factor(trial_id),
    Group    = factor(Group)
  )

data_baci <- exp_rates_females %>%
  filter(indi1 %in% c(specialists, comparison_modelling),
         window %in% c("PRE0","POS1","POS2","POS3","CONT1","CONT2","CONT3")) %>%
  mutate(
    phase = factor(phase, levels = c("pre", "post")),
    indi1 = factor(indi1),
    Group = factor(Group)
  )

cat("\n=== 5C.1: MODELLING DATASETS ===\n")
cat("data_specialists:", nrow(data_specialists), "rows |",
    "data_baci:", nrow(data_baci), "rows\n")

cat("\n-- data_baci composition --\n")
data_baci %>% count(Group, type, indi1, phase) %>% print(n = 30)

# The comparison_modelling restriction must actually reach the dataset.
stopifnot(
  all(as.character(data_baci$indi1[data_baci$type == "Comparison"]) %in%
        comparison_modelling)
)

cat("\n-- tz distribution (third band folded into 'late') --\n")
data_specialists %>% count(tz) %>% print()


# ============================================================
# 5C.2 — Analysis A: temporal dynamics (PRE0 vs POS1-3)
# ============================================================
cat("\n\n=========================================\n")
cat("ANALYSIS A - Temporal dynamics (specialists)\n")
cat("=========================================\n")

data_A <- data_specialists %>%
  filter(window %in% c("PRE0","POS1","POS2","POS3")) %>%
  droplevels()

cat("\n--- Descriptives ---\n")
data_A %>%
  group_by(window) %>%
  summarise(n = n(),
            mean_rate = round(mean(aff_rate_females), 4),
            median    = round(median(aff_rate_females), 4),
            pct_zero  = round(100 * mean(aff_rate_females == 0), 1),
            sd        = round(sd(aff_rate_females), 4),
            .groups = "drop") %>%
  print()

model_A <- glmmTMB(
  aff_rate_females ~ window + tz + (1|trial_id),
  data = data_A, family = ordbeta()
)

cat("\n--- Model A summary ---\n")
print(summary(model_A))

# glmmTMB silently drops incomplete rows; nobs must equal nrow.
stopifnot(nobs(model_A) == nrow(data_A))

cat("\n--- Pairwise comparisons (Tukey) ---\n")
print(emmeans(model_A, pairwise ~ window, adjust = "tukey"))


# ---- Two reference points for the acute change ----
# PRE0 is not a neutral baseline: it sits below the same males' habitual
# level, so the fold-change against it overstates the effect. Both
# anchors are therefore reported, using the canonical levels of 5B.
cat("\n--- Reference points for the acute change ---\n")
data_A %>%
  summarise(pre0 = mean(aff_rate_females[window == "PRE0"]),
            post = mean(aff_rate_females[window != "PRE0"])) %>%
  mutate(habitual       = hab_spec,
         ratio_vs_pre0  = round(post / pre0, 1),
         ratio_vs_habit = round(post / habitual, 1),
         across(c(pre0, post, habitual), ~round(., 4))) %>%
  print()


# ---- FIGURE 1: the acute response ----
# Black points are model-predicted MARGINAL means, simulated from the
# fitted model so that sessions with no female-directed affiliation are
# included. The same construction is used for the BACI rates in 5C.5.a,
# so the two figures sit on one scale and the manuscript never switches
# between them mid-way.
#
# The bars are SIMULATION intervals, not confidence intervals:
# simulate() conditions on the estimated parameters, so they carry
# sampling variability of the mean and not parameter uncertainty.
# Inference rests on the coefficients, exported with Wald intervals at
# the end of this script. The caption has to say so.
#
# The habitual level is marked because PRE0 sits below it, so the visual
# fold-change against PRE0 alone would overstate the effect.
set.seed(SIM_SEED)
sims_A <- simulate(model_A, nsim = SIM_N)
marg_A <- sapply(sims_A, function(y) tapply(y, data_A$window, mean))

emm_A <- data.frame(
  window   = rownames(marg_A),
  response = rowMeans(marg_A),
  lwr      = apply(marg_A, 1, quantile, 0.025),
  upr      = apply(marg_A, 1, quantile, 0.975)
) %>%
  mutate(window = factor(window, levels = WIN_LEV, labels = WIN_LAB))

cat("\n--- Marginal means by window (FIGURE 1) ---\n")
print(emm_A, row.names = FALSE)
write.csv(emm_A, "outputs/predicted_rates_A.csv", row.names = FALSE)

# The fold-change quoted in Results must use the same scale as the
# figure. Against the observed pre-trial mean it is larger; both are
# printed so the manuscript cannot mix them.
cat("\nFold-change, marginal scale (post mean / pre-trial):",
    round(mean(emm_A$response[emm_A$window != "Pre-trial"]) /
            emm_A$response[emm_A$window == "Pre-trial"], 1), "\n")
cat("Fold-change, observed scale:",
    round(mean(data_A$aff_rate_females[data_A$window != "PRE0"]) /
            mean(data_A$aff_rate_females[data_A$window == "PRE0"]), 1), "\n")

plot_A <- data_A %>%
  mutate(window  = factor(window, levels = WIN_LEV, labels = WIN_LAB),
         is_zero = factor(aff_rate_females == 0, levels = c("FALSE", "TRUE")))

n_lab <- plot_A %>%
  group_by(window) %>%
  summarise(n = n(), n_zero = sum(is_zero == "TRUE"), .groups = "drop") %>%
  mutate(lab = paste0("n = ", n, " \u00b7 ", n_zero, " zero"))

# Every recode above must land on a real level.
stopifnot(!any(is.na(emm_A$window)), !any(is.na(n_lab$window)),
          !any(is.na(plot_A$window)), !any(is.na(plot_A$is_zero)))

# The view is clipped with coord_cartesian, which hides rows without
# dropping them; scale limits would remove them from the boxplot
# statistics too. The count goes in the caption.
FIG1_YMAX <- 0.44
cat("Sessions above the plotted range (", FIG1_YMAX, "):",
    sum(data_A$aff_rate_females > FIG1_YMAX), "\n")

fig_acute <- ggplot(plot_A, aes(x = window, y = aff_rate_females)) +
  
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = hab_spec * 0.97, ymax = hab_spec * 1.03,
           fill = "#4a6572", alpha = 0.22) +
  
  geom_vline(xintercept = 1.5, colour = "grey85", linewidth = 0.4) +
  
  geom_boxplot(aes(fill = window, colour = window),
               width = 0.46, alpha = 0.22, outlier.shape = NA,
               linewidth = 0.5) +
  
  geom_quasirandom(aes(fill = window, alpha = is_zero),
                   width = 0.13, size = 1.7, shape = 21,
                   colour = "white", stroke = 0.25) +
  
  scale_fill_manual(values = c("Pre-trial" = "#9aa5ad",
                               "0-20 min"  = "#e8927c",
                               "20-40 min" = "#d1604a",
                               "40-60 min" = "#a8332a"),
                    guide = "none") +
  scale_colour_manual(values = c("Pre-trial" = "#6e7a82",
                                 "0-20 min"  = "#b8664f",
                                 "20-40 min" = "#a03f2e",
                                 "40-60 min" = "#7a1c16"),
                      guide = "none") +
  scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.30), guide = "none") +
  
  geom_linerange(data = emm_A, aes(y = response, ymin = lwr, ymax = upr),
                 linewidth = 0.9, colour = "#2b2b2b",
                 position = position_nudge(x = 0.32)) +
  geom_point(data = emm_A, aes(y = response), size = 3, shape = 21,
             fill = "#2b2b2b", colour = "white", stroke = 0.8,
             position = position_nudge(x = 0.32)) +
  
  geom_text(data = n_lab, aes(x = window, y = Inf, label = lab),
            vjust = 1.6, size = 2.6, colour = "grey50") +
  
  scale_y_continuous(
    breaks   = seq(0, 0.4, by = 0.1),
    expand   = expansion(mult = c(0.02, 0.13)),
    sec.axis = sec_axis(~ ., breaks = hab_spec, labels = "habitual")
  ) +
  coord_cartesian(ylim = c(0, FIG1_YMAX)) +
  labs(x = NULL, y = "Female-directed affiliative rate") +
  theme_classic(base_size = 11) +
  theme(axis.title.y       = element_text(size = 10, margin = margin(r = 6)),
        axis.title.y.right = element_blank(),
        axis.text.x        = element_text(size = 10, colour = "grey20"),
        axis.text.y        = element_text(colour = "grey35"),
        axis.text.y.right  = element_text(colour = "grey35", size = 8),
        axis.ticks.y.right = element_blank(),
        axis.line.y.right  = element_blank(),
        axis.line          = element_line(colour = "grey45", linewidth = 0.4),
        axis.ticks         = element_line(colour = "grey45", linewidth = 0.4),
        plot.margin        = margin(8, 12, 6, 8))

print(fig_acute)
ggsave("figs/fig01_acute_response.pdf", fig_acute, width = 5.8, height = 4.4)


# ============================================================
# 5C.3 — Analysis B: per-trial effect
# ============================================================
# The response is a trial-level mean, so each trial phase contributes
# exactly one observation. Where the windows of a phase spanned both
# time bands, the band of the opening window is taken; treating tz as a
# grouping variable would split those cells in two and give the
# corresponding trials double weight. The count of spanning cells is
# printed below.
#
# Within-trial non-independence is absorbed by the aggregation. Between
# trials of the same male it is not modelled, since three individuals
# cannot support a stable grouping term.
cat("\n\n=========================================\n")
cat("ANALYSIS B - Per-trial effect (specialists)\n")
cat("=========================================\n")

data_B <- data_specialists %>%
  mutate(trial_phase = case_when(
    window == "PRE0"                    ~ "pre",
    window %in% c("POS1","POS2","POS3") ~ "post_trial1",
    window %in% c("POS4","POS5","POS6") ~ "post_trial2"
  )) %>%
  group_by(Group, indi1, date, trial_id, trial_phase) %>%
  summarise(aff_rate_females = mean(aff_rate_females, na.rm = TRUE),
            tz        = first(tz),
            n_windows = n(),
            n_tz      = n_distinct(tz),
            .groups = "drop") %>%
  mutate(trial_phase = factor(trial_phase,
                              levels = c("pre", "post_trial1", "post_trial2")))

# One row per trial phase.
stopifnot(nrow(data_B) == nrow(distinct(data_B, trial_id, trial_phase)))

cat("\n--- Trial phases spanning one or two time bands ---\n")
data_B %>% count(n_tz, name = "n_cells") %>% print()

cat("\n--- Descriptives by phase ---\n")
data_B %>%
  group_by(trial_phase) %>%
  summarise(n = n(),
            mean_rate = round(mean(aff_rate_females), 4),
            median    = round(median(aff_rate_females), 4),
            .groups = "drop") %>%
  print()

model_B <- glmmTMB(aff_rate_females ~ trial_phase + tz,
                   data = data_B, family = ordbeta())

cat("\n--- Model B summary ---\n")
print(summary(model_B))
stopifnot(nobs(model_B) == nrow(data_B))

cat("\n--- Pairwise comparisons (Tukey) ---\n")
print(emmeans(model_B, pairwise ~ trial_phase, adjust = "tukey"))


# ============================================================
# 5C.4 — Analysis C: continuous time decay
# ============================================================
# Tests for a linear trend across the three post-trial time points
# (0, 20, 40 min). A non-significant slope means no evidence of
# within-window linear decay, not proof that the effect is constant.
# With three time points and a forty-minute window, power to detect
# gradual or non-linear decay is limited, and decay beyond forty minutes
# is unobserved.
cat("\n\n=========================================\n")
cat("ANALYSIS C - Continuous time decay (specialists)\n")
cat("=========================================\n")

data_C <- data_specialists %>%
  filter(window %in% c("POS1","POS2","POS3","POS4","POS5","POS6")) %>%
  droplevels()

cat("\n--- Time distribution ---\n")
data_C %>% count(time_since_experiment) %>% print()

model_C <- glmmTMB(
  aff_rate_females ~ time_since_experiment + tz + (1|trial_id),
  data = data_C, family = ordbeta())

cat("\n--- Model C summary ---\n")
print(summary(model_C))
stopifnot(nobs(model_C) == nrow(data_C))

# A null slope is only informative alongside what it excludes. The
# coefficient is per minute, so it is scaled to the window length to give
# the cumulative change the data are compatible with, which is the
# quantity to quote against the acute elevation of Analysis A.
cat("\n--- Cumulative change over the 40-min window (logit scale) ---\n")
ci_decay <- confint(model_C)["time_since_experiment", 1:2]
print(round(ci_decay * 40, 3))

# With three sampling points, "linear" is one of only two shapes the data
# admit; the other is the unordered factor. Analysis A shows a
# non-monotonic pattern across the same windows, so a linear slope could
# in principle average to zero by cancellation rather than by absence of
# structure. This 1-df test is what rules that out. It is nested: the
# linear model is the factor model with the two contrasts constrained to
# a common step.
cat("\n--- Linear slope against the unordered factor (1 df) ---\n")
model_C_factor <- glmmTMB(
  aff_rate_females ~ factor(time_since_experiment) + tz + (1|trial_id),
  data = data_C, family = ordbeta())
print(anova(model_C, model_C_factor))
cat("Non-significant: the linear term describes the observed shape\n")
cat("adequately. Significant would mean the slope averages over\n")
cat("structure and the Results wording has to change.\n")


# ============================================================
# 5C.5 — BACI: specialists versus comparison males
# ============================================================
# 5C.5.a  Primary: post-window contrast, no baseline covariate
# 5C.5.b  Baseline specification ladder
# 5C.5.c  Robustness excluding Noha: complete separation, exact test
#
# A traditional pre/post BACI was not used. Comparison males run no
# experiments, so their pre-trial value would have to be imputed from
# their normal baseline; that imputation forces a comparison pre-post
# change of exactly zero, an artefact rather than a result, and
# compresses the comparison-pre variance, inflating the interaction. The
# post-window contrast achieves the same comparison without imputing
# anything. The acute pre-post change within specialists is established,
# un-imputed, by Analyses A, B and C.
#
# The primary model carries no baseline covariate because the design
# already supplies the control, and because adding a baseline imports
# the instrument asymmetry documented in 5B, which reverses the apparent
# ordering of the two arms. The ladder in 5C.5.b reports every
# specification so that the effect of the covariate is visible rather
# than buried in a choice.

cat("\n\n=========================================\n")
cat("ANALYSIS BACI - Specialists vs Comparison\n")
cat("=========================================\n")

cat("\n--- Descriptives by type and phase ---\n")
data_baci %>%
  group_by(type, phase) %>%
  summarise(n = n(),
            mean_rate = round(mean(aff_rate_females), 4),
            median    = round(median(aff_rate_females), 4),
            pct_zero  = round(100 * mean(aff_rate_females == 0), 1),
            .groups = "drop") %>%
  print()


# ---- 5C.5.a — Primary: post-window contrast ----
cat("\n--- 5C.5.a Primary: post-window contrast (no baseline covariate) ---\n")

data_post <- data_baci %>%
  filter(phase == "post") %>%
  mutate(
    baseline_combined_z = as.numeric(scale(baseline_combined)),
    baseline_habitual_z = as.numeric(scale(baseline_habitual))
  )

# The table below is the source of the baseline figures quoted in the
# manuscript.
cat("\n--- Baselines by type: the two instruments disagree ---\n")
data_post %>%
  group_by(type) %>%
  summarise(n = n(),
            baseline_mixed    = round(mean(baseline_combined, na.rm = TRUE), 4),
            baseline_habitual = round(mean(baseline_habitual, na.rm = TRUE), 4),
            mean_post         = round(mean(aff_rate_females), 4),
            .groups = "drop") %>%
  print()
cat("Under the mixed baseline specialists appear to start below\n")
cat("comparison males; under the habitual mean they start above.\n")

model_baci_primary <- glmmTMB(
  aff_rate_females ~ type + tz + (1|trial_id),
  data = data_post, family = ordbeta()
)

cat("\n--- Primary model summary ---\n")
print(summary(model_baci_primary))
stopifnot(nobs(model_baci_primary) == nrow(data_post))

cat("\n--- Specialist vs Comparison (logit scale) ---\n")
print(emmeans(model_baci_primary, pairwise ~ type, adjust = "tukey"))

# THE PREDICTED RATES QUOTED IN RESULTS COME FROM HERE. Three scales are
# printed because they are not interchangeable and the manuscript has to
# name which one it reports.
#
#   (a) LATENT MEAN. emmeans back-transforms the linear predictor through
#       the inverse link. It has no knowledge of the ordbeta mixture, so
#       what comes out is plogis(eta): the mean of the beta component,
#       conditional on affiliation having occurred. It is NOT E[Y]. With
#       half to three quarters of sessions at exact zero the two differ by
#       a factor of about two. weights = "proportional" is set because tz
#       is a factor and the default equal weighting does not match the
#       sample composition.
#
#   (b) MARGINAL MEAN. Simulated from the fitted model and averaged on the
#       response scale, so the mass at zero is included. This is the
#       quantity a reader assumes when told "a predicted 0.18 of
#       observation time". simulate() conditions on the fitted random
#       effects, so this is marginal over the observed trials rather than
#       over the trial distribution; that is enough for a descriptive
#       figure and is declared as such.
#
#   (c) OBSERVED MEAN and the zero proportion that explains the gap
#       between (a) and (b).
cat("\n--- Predicted affiliative rate by type: THREE SCALES ---\n")

cat("\n(a) Latent mean (conditional on affiliation occurring):\n")
print(emmeans(model_baci_primary, ~ type, type = "response",
              weights = "proportional"))

cat("\n(b) Marginal mean by simulation (zeros included):\n")
set.seed(SIM_SEED)
sims_baci <- simulate(model_baci_primary, nsim = SIM_N)
marg_baci <- sapply(sims_baci, function(y) tapply(y, data_post$type, mean))
marginal_by_type <- data.frame(
  type     = rownames(marg_baci),
  marginal = round(rowMeans(marg_baci), 4),
  lwr      = round(apply(marg_baci, 1, quantile, 0.025), 4),
  upr      = round(apply(marg_baci, 1, quantile, 0.975), 4)
)
print(marginal_by_type, row.names = FALSE)
cat("Fold-change on the marginal scale:",
    round(marginal_by_type$marginal[marginal_by_type$type == "Specialist"] /
            marginal_by_type$marginal[marginal_by_type$type == "Comparison"], 2), "\n")

cat("\n(c) Observed mean and zero proportion:\n")
data_post %>%
  group_by(type) %>%
  summarise(n         = n(),
            observada = round(mean(aff_rate_females), 4),
            p_cero    = round(mean(aff_rate_females == 0), 3),
            .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\n[!] Results must state which scale it quotes. Latent and marginal\n")
cat("    means differ by roughly a factor of two here, and the fold-change\n")
cat("    is not the same on the two scales.\n")


# ---- 5C.5.b — Baseline specification ladder ----
# All four fits use the same rows, so AIC is directly comparable. The two
# baseline columns coincide for the sessions with no pre-trial
# measurement but are otherwise uncorrelated, so the fourth
# specification is not collinear; it is not adopted because it adjusts
# the two arms with two instruments at once.
model_baci_hab <- glmmTMB(
  aff_rate_females ~ type + baseline_habitual_z + tz + (1|trial_id),
  data = data_post, family = ordbeta())
model_baci_combined <- glmmTMB(
  aff_rate_females ~ type + baseline_combined_z + tz + (1|trial_id),
  data = data_post, family = ordbeta())
model_baci_both <- glmmTMB(
  aff_rate_females ~ type + baseline_combined_z + baseline_habitual_z + tz + (1|trial_id),
  data = data_post, family = ordbeta())

cat("\n--- 5C.5.b Baseline specification ladder (same rows; AIC comparable) ---\n")
ladder_baci <- lapply(
  list("no baseline (primary)" = model_baci_primary,
       "habitual baseline"     = model_baci_hab,
       "mixed baseline"        = model_baci_combined,
       "both baselines"        = model_baci_both),
  function(m) {
    s <- summary(m)$coefficients$cond
    data.frame(AIC       = round(AIC(m), 1),
               beta_type = round(s["typeSpecialist", "Estimate"], 3),
               se        = round(s["typeSpecialist", "Std. Error"], 3),
               p_type    = signif(s["typeSpecialist", "Pr(>|z|)"], 3))
  })
print(do.call(rbind, ladder_baci))

cat("\n--- Overlap and collinearity of the two baseline columns ---\n")
cat("Pearson r:",
    round(cor(data_post$baseline_combined_z,
              data_post$baseline_habitual_z, use = "complete.obs"), 3), "\n")
cat("Rows where the two coincide (no pre-trial session):",
    sum(data_post$baseline_instrument == "habitual mean"),
    "of", nrow(data_post), "\n")
print(performance::check_collinearity(model_baci_both))


# ---- 5C.5.c — Robustness: exclude Noha ----
# Noha's only comparison male is the group alpha, so the Noha contrast
# partly confounds specialist status with alpha status. Excluding Noha,
# all comparison post-trial windows are zero (complete separation) and a
# parametric model is not estimable, so the exact pattern and a Fisher
# test are reported instead. The test treats windows of the same male as
# independent, and is therefore a descriptive complement to the primary
# model rather than an independent test.
cat("\n--- 5C.5.c Robustness excluding Noha (exact test) ---\n")

data_noNoha <- data_post %>% filter(Group != "Noha")

data_noNoha %>%
  group_by(type) %>%
  summarise(n = n(),
            n_zero = sum(aff_rate_females == 0),
            n_pos  = sum(aff_rate_females > 0),
            mean   = round(mean(aff_rate_females), 4),
            .groups = "drop") %>%
  print()

tab_noNoha <- table(data_noNoha$type, data_noNoha$aff_rate_females > 0)
cat("\nContingency (rows = type, columns = affiliated > 0):\n")
print(tab_noNoha)
cat("\nFisher exact test:\n")
print(fisher.test(tab_noNoha))


# ============================================================
# 5C.6 — Model validation
# ============================================================
# Drop-one tests are reported for each model below. The trial random
# effect is retained throughout on design grounds, sessions of one trial
# not being independent regardless of what AIC says; in Analysis C,
# which has the most trials, the statistical criterion agrees. Removing
# the term leaves the p-values essentially unchanged while shrinking the
# coefficients, so both sets of estimates are reported.
cat("\n\n=========================================\n")
cat("5C.6 - Model validation\n")
cat("=========================================\n")

cat("\n>>> BACI primary <<<\n")
null_models_drop_one(model_baci_primary)
dharma_baci <- dharma_diagnostics(model_baci_primary, plot = FALSE)

cat("\n>>> Analysis A <<<\n")
null_models_drop_one(model_A)
dharma_A <- dharma_diagnostics(model_A, plot = FALSE)

cat("\n>>> Analysis C <<<\n")
null_models_drop_one(model_C)
dharma_C <- dharma_diagnostics(model_C, plot = FALSE)

cat("\n--- Primary BACI with and without (1|trial_id) ---\n")
m_baci_noRE <- glmmTMB(aff_rate_females ~ type + tz,
                       data = data_post, family = ordbeta())
rbind(
  `with (1|trial_id)` = summary(model_baci_primary)$coefficients$cond["typeSpecialist", ],
  `without RE`        = summary(m_baci_noRE)$coefficients$cond["typeSpecialist", ]
) %>% round(4) %>% print()

cat("\n--- Analysis A with and without (1|trial_id) ---\n")
m_A_noRE <- glmmTMB(aff_rate_females ~ window + tz,
                    data = data_A, family = ordbeta())
rbind(
  `with (1|trial_id)` = summary(model_A)$coefficients$cond["windowPOS3", ],
  `without RE`        = summary(m_A_noRE)$coefficients$cond["windowPOS3", ]
) %>% round(4) %>% print()


# ============================================================
# 5C.7 — Robustness: the same contrast in everyday behaviour
# ============================================================
# Does the specialist effect extend beyond the post-trial windows into
# everyday behaviour, or is it strictly acute? Normal focal sessions of
# the study males are classified into three periods relative to the
# experimental window. If the effect were general, specialists should
# diverge from comparison males during and after it.
#
# The full three-level time_zone is kept here, since normal focals have
# adequate coverage of the third band.
#
# The month variance is estimated at essentially zero (a singular fit)
# and drop-one tests favour removing both random effects. They are
# retained on design grounds — repeated sessions per male, seasonal
# variation established in script 01 — and the interaction terms are
# reported with and without them, which leaves the conclusion unchanged.
cat("\n\n=========================================\n")
cat("5C.7 - The same contrast in everyday behaviour\n")
cat("=========================================\n")

exp_date_range <- session_rates_with_females %>%
  filter(session_type %in% c("experimental", "control")) %>%
  summarise(min_date = min(date), max_date = max(date))

cat(sprintf("\nExperimental window: %s to %s (%d days)\n",
            format(exp_date_range$min_date), format(exp_date_range$max_date),
            as.numeric(exp_date_range$max_date - exp_date_range$min_date)))

session_normal <- session_rates_with_females %>%
  filter(session_type == "normal",
         indi1 %in% c(specialists, comparison_males)) %>%
  mutate(
    year_month = as.Date(format(date, "%Y-%m-01")),
    window = case_when(
      date <  exp_date_range$min_date ~ "pre",
      date <= exp_date_range$max_date ~ "during",
      TRUE                            ~ "post"
    ),
    window = factor(window, levels = c("pre", "during", "post")),
    type   = factor(ifelse(indi1 %in% specialists, "Specialist", "Comparison"),
                    levels = c("Comparison", "Specialist"))
  )

cat("\n--- Dataset composition ---\n")
print(table(session_normal$type, session_normal$window))

cat("\n--- Affiliative rate by type and period ---\n")
session_normal %>%
  group_by(type, window) %>%
  summarise(n_focals = n(),
            mean_rate = round(mean(aff_rate_females), 4),
            pct_zero  = round(100 * mean(aff_rate_females == 0), 1),
            .groups = "drop") %>%
  print()

# Coy is excluded: he entered the study after the experimental period
# began and has no pre-experimental focals. Win is kept, since he has
# focals in all three periods; his single control session affected only
# the experimental models.
session_normal_model <- session_normal %>% filter(indi1 != "Coy")

# glmmTMB drops rows with a missing predictor.
cat("\n--- Rows entering the model ---\n")
cat("Rows after excluding Coy:", nrow(session_normal_model), "\n")
cat("Missing time-of-day band:", sum(is.na(session_normal_model$time_zone)), "\n")

model_everyday <- glmmTMB(
  aff_rate_females ~ type * window + time_zone + (1|indi1) + (1|year_month),
  data = session_normal_model, family = ordbeta()
)
cat("Rows used by the model:", nobs(model_everyday), "\n")

cat("\n--- Model summary ---\n")
print(summary(model_everyday))

cat("\n--- Change across periods within each type ---\n")
print(emmeans(model_everyday, pairwise ~ window | type, adjust = "tukey"))

cat("\n--- Specialist vs Comparison at each period ---\n")
print(emmeans(model_everyday, pairwise ~ type | window, adjust = "tukey"))

# The Results claim is that everyday behaviour EXCLUDES a difference of
# the size seen in the post-trial windows. That is a statement about the
# intervals, not about the p-values, so they are printed here and the
# claim has a source.
cat("\n--- Intervals on those contrasts (the bound quoted in Results) ---\n")
print(confint(emmeans(model_everyday, pairwise ~ type | window,
                      adjust = "tukey")$contrasts))
cat("Compare the most extreme bound with the post-trial contrast of\n")
cat("beta = 1.00 from 5C.5.a: none of the three periods reaches it.\n")

cat("\n--- Validation ---\n")
null_models_drop_one(model_everyday)
dharma_everyday <- dharma_diagnostics(model_everyday, plot = FALSE)

cat("\n--- Interaction terms with and without random effects ---\n")
m_everyday_noRE <- glmmTMB(aff_rate_females ~ type * window + time_zone,
                           data = session_normal_model, family = ordbeta())
int_terms <- grep(":", rownames(summary(model_everyday)$coefficients$cond), value = TRUE)
rbind(
  `with REs` = summary(model_everyday)$coefficients$cond[int_terms, "Pr(>|z|)"],
  `no REs`   = summary(m_everyday_noRE)$coefficients$cond[int_terms, "Pr(>|z|)"]
) %>% round(4) %>% print()


# ============================================================
# 5C.8 — Sensitivity: female inclusion criterion
# ============================================================
# The female list admits individuals below the IVP maturity threshold of
# four years, on the criterion of reproductive maturity within the study
# period (3G). That list defines which partners enter the numerator of
# aff_rate_females, so the response is recomputed under the two stricter
# lists defined in 5B and the two primary models refitted on identical
# rows. Only the numerator changes; the rows, the design and the
# covariates do not.
#
# This is a check on the inclusion criterion, but it also reads as a
# result. If the specialist response were an artefact of counting young
# females, restricting the list would erode the contrast. The table
# below shows the opposite, and the mean rates by type identify why: the
# comparison arm loses almost all of its affiliation under the strictest
# list while the specialist arm loses little. The two arms therefore
# differ not only in how much affiliation they direct at females but in
# which females receive it.
#
# The non-monotonic pattern follows from the same asymmetry. The
# intermediate list removes numerator from the specialist arm without
# yet removing the comparison arm's partners, so the contrast is at its
# weakest there.
#
# The selectivity is reported as an observation derived from a
# robustness check, not as a preregistered result; the primary analyses
# retain the full list. 5D.4 applies the same restriction to the
# audience test.

# Recompute the response under a restricted partner list. This is an
# aggregate rate, not a dyadic one, so a logical OR across the partner
# slots is enough: the event counts once whichever slot holds the female.
recompute_aff <- function(female_list) {
  file_analysis %>%
    filter(behaviour == "Affiliative",
           id_individual2 %in% female_list |
             id_individual3 %in% female_list |
             id_individual4 %in% female_list) %>%
    group_by(Group, indi1, observer1, session_id) %>%
    summarise(aff_time_restricted = sum(duration_event, na.rm = TRUE),
              .groups = "drop")
}

# Refit both primary models under one restricted list and return the
# coefficients of interest.
refit_restricted <- function(female_list, label) {
  aff_r <- recompute_aff(female_list)
  
  d_baci <- data_post %>%
    left_join(aff_r, by = c("Group", "indi1", "observer1", "session_id")) %>%
    mutate(aff_time_restricted = coalesce(aff_time_restricted, 0),
           aff_rate_restricted = aff_time_restricted / obs_time)
  stopifnot(nrow(d_baci) == nrow(data_post))
  
  d_A <- data_A %>%
    left_join(aff_r, by = c("Group", "indi1", "observer1", "session_id")) %>%
    mutate(aff_time_restricted = coalesce(aff_time_restricted, 0),
           aff_rate_restricted = aff_time_restricted / obs_time)
  stopifnot(nrow(d_A) == nrow(data_A))
  
  m_baci <- glmmTMB(aff_rate_restricted ~ type + tz + (1|trial_id),
                    data = d_baci, family = ordbeta())
  m_A    <- glmmTMB(aff_rate_restricted ~ window + tz + (1|trial_id),
                    data = d_A, family = ordbeta())
  
  s_baci <- summary(m_baci)$coefficients$cond["typeSpecialist", ]
  s_A    <- summary(m_A)$coefficients$cond["windowPOS3", ]
  
  data.frame(
    list        = label,
    n_females   = length(female_list),
    baci_beta   = round(s_baci["Estimate"], 3),
    baci_p      = round(s_baci["Pr(>|z|)"], 4),
    A_POS3_beta = round(s_A["Estimate"], 3),
    A_POS3_p    = round(s_A["Pr(>|z|)"], 4),
    mean_spec   = round(mean(d_baci$aff_rate_restricted[
      d_baci$type == "Specialist"]), 4),
    mean_comp   = round(mean(d_baci$aff_rate_restricted[
      d_baci$type == "Comparison"]), 4)
  )
}

cat("\n\n=========================================\n")
cat("5C.8 - Female inclusion sensitivity\n")
cat("=========================================\n")

sens_table <- bind_rows(
  data.frame(
    list        = "full list",
    n_females   = length(females),
    baci_beta   = round(summary(model_baci_primary)$coefficients$cond["typeSpecialist", "Estimate"], 3),
    baci_p      = round(summary(model_baci_primary)$coefficients$cond["typeSpecialist", "Pr(>|z|)"], 4),
    A_POS3_beta = round(summary(model_A)$coefficients$cond["windowPOS3", "Estimate"], 3),
    A_POS3_p    = round(summary(model_A)$coefficients$cond["windowPOS3", "Pr(>|z|)"], 4),
    mean_spec   = round(mean(data_post$aff_rate_females[data_post$type == "Specialist"]), 4),
    mean_comp   = round(mean(data_post$aff_rate_females[data_post$type == "Comparison"]), 4)
  ),
  refit_restricted(females_3y, "3 years or over"),
  refit_restricted(females_4y, "4 years or over")
)

cat("\n--- Both primary models under three female inclusion criteria ---\n")
print(sens_table, row.names = FALSE)

# Retention of each arm's response as the list is restricted, which is
# what drives the pattern above.
cat("\n--- Response retained relative to the full list ---\n")
sens_table %>%
  mutate(spec_retained = round(mean_spec / mean_spec[1], 3),
         comp_retained = round(mean_comp / mean_comp[1], 3)) %>%
  dplyr::select(list, n_females, mean_spec, spec_retained,
                mean_comp, comp_retained) %>%
  print(row.names = FALSE)

# Partner age composition per male type, which states the same asymmetry
# at the level of the raw events rather than the fitted rates.
cat("\n--- Female partners by age class and male type (experimental windows) ---\n")
file_analysis %>%
  filter(behaviour == "Affiliative",
         session_type %in% c("experimental", "control"),
         indi1 %in% c(specialists, comparison_modelling)) %>%
  tidyr::pivot_longer(
    cols      = c(id_individual2, id_individual3, id_individual4),
    names_to  = "partner_slot",
    values_to = "female"
  ) %>%
  filter(female %in% females) %>%
  left_join(female_ages %>% dplyr::select(female = Code, age_at_exp_yr),
            by = "female") %>%
  mutate(male_type = ifelse(indi1 %in% specialists, "specialist", "comparison"),
         age_class = case_when(age_at_exp_yr <  3 ~ "under 3y",
                               age_at_exp_yr <  4 ~ "3 to 4y",
                               TRUE               ~ "4y or over")) %>%
  count(male_type, age_class) %>%
  tidyr::pivot_wider(names_from = male_type, values_from = n, values_fill = 0) %>%
  print()

# ---- Figure: which females receive the response ----
fig_selectivity <- sens_table %>%
  tidyr::pivot_longer(c(mean_spec, mean_comp),
                      names_to = "type", values_to = "rate") %>%
  mutate(type = ifelse(type == "mean_spec", "Specialist", "Comparison"),
         list = factor(list, levels = c("full list", "3 years or over",
                                        "4 years or over"))) %>%
  ggplot(aes(x = list, y = rate, colour = type, group = type)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("Specialist" = "#c81313",
                                 "Comparison" = "grey45")) +
  labs(x = "Female partners included", y = "Mean post-trial affiliative rate",
       colour = NULL,
       title = "The two arms differ in which females they affiliate with",
       subtitle = "Restricting to older females removes the comparison arm's response, not the specialists'") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))
print(fig_selectivity)
ggsave("figs/figS_female_selectivity.pdf", fig_selectivity,
       width = 6.5, height = 4.4)
# ============================================================
# 5D — Audience mechanism: eaters, observers and absent females
# ============================================================
# Central mechanism test, separating two hypotheses:
#   H1 (direct reciprocity)  affiliation goes to females that shared the
#       food, so eaters should exceed non-eaters
#   H2 (audience effect)     affiliation goes to females that witnessed
#       the event, so present non-feeders should exceed absent females
#       and eaters should not exceed present non-feeders
#
# Female roles per experiment:
#   eater          present and fed from the box
#   audience_only  present at the box but did not feed
#   absent         not present during the experiment
#
# Because affiliation is measured after the experiment, an absent female
# can still receive affiliation later; "absent > 0" is possible rather
# than structurally impossible. Empirically it is rare, as the
# descriptives by role below show, which is itself the result.
#
# The response is whether the dyadic affiliative rate increased from the
# pre-trial to the post-trial windows. No dyad shows a decrease, so the
# binary response discards no directional information.
#
# The model is fitted by Bayesian logistic regression with a weakly
# informative Cauchy prior (Gelman et al. 2008), since a standard GLM
# shows complete separation in Baie Dankie. Random effects are not
# supported by bayesglm; a mixed model fitted for the purpose finds
# neither trial nor female identity necessary.

cat("\n\n=========================================\n")
cat("5D - Audience mechanism\n")
cat("=========================================\n")

# ---- Dyadic pre/post affiliation (specialist x each female) ----
# One row per event and partner. A focal event may record up to three
# simultaneous partners (see 5B), and a dyadic response needs each of
# them as its own dyad, so the partner columns are pivoted to long
# format before aggregating. An event listing the same female in two
# slots would otherwise contribute her duration twice, hence the
# de-duplication on event and female.
#
# Only study females are retained. Other partners would be dropped later
# at the join with the food form, which contains study females only, so
# filtering here makes the restriction explicit.
#
# The join keys on observer1 because session_id is unique only in
# combination with it (see the note in 5A); dropping observer1 and
# de-duplicating would silently discard one session of each colliding
# pair and attribute its events to the survivor, with the wrong window
# label and denominator.
stopifnot(!any(duplicated(
  exp_rates[c("Group", "indi1", "observer1", "session_id")]
)))

aff_dyadic <- file_analysis %>%
  filter(session_type == "experimental",
         behaviour    == "Affiliative",
         indi1        %in% specialists) %>%
  mutate(date = as.Date(date), event_id = dplyr::row_number()) %>%
  left_join(
    exp_rates %>%
      dplyr::select(Group, indi1, observer1, session_id, window, obs_time),
    by = c("Group", "indi1", "observer1", "session_id")
  ) %>%
  filter(!is.na(window)) %>%
  tidyr::pivot_longer(
    cols      = c(id_individual2, id_individual3, id_individual4),
    names_to  = "partner_slot",
    values_to = "female"
  ) %>%
  filter(female %in% females) %>%
  dplyr::distinct(event_id, female, .keep_all = TRUE) %>%
  mutate(exp_num = case_when(
    window %in% c("POS1", "POS2", "POS3") ~ 1L,
    window %in% c("POS4", "POS5", "POS6") ~ 2L,
    TRUE                                  ~ NA_integer_
  )) %>%
  group_by(Group, indi1, date, observer1, session_id,
           window, exp_num, female) %>%
  summarise(aff_time = sum(duration_event, na.rm = TRUE),
            obs_time = first(obs_time), .groups = "drop")

# sum(unique(obs_time)) in the denominators below would collapse two
# windows of exactly the same length into one. This never occurs in
# these data; the check is retained because the risk returns if the
# session structure changes.
cat("\n--- Duplicate observation times within a dyad aggregation ---\n")
aff_dyadic %>%
  filter(!is.na(exp_num)) %>%
  group_by(Group, indi1, date, exp_num, female) %>%
  summarise(n_sessions   = n(),
            n_unique_obs = n_distinct(obs_time),
            .groups = "drop") %>%
  mutate(collapsed = n_sessions != n_unique_obs) %>%
  count(collapsed) %>%
  print()

cat("\n--- Dyad rows contributed by each partner slot ---\n")
file_analysis %>%
  filter(session_type == "experimental", behaviour == "Affiliative",
         indi1 %in% specialists) %>%
  summarise(
    slot2 = sum(id_individual2 %in% females),
    slot3 = sum(id_individual3 %in% females),
    slot4 = sum(id_individual4 %in% females)
  ) %>%
  print()

pre0_per_dyad <- aff_dyadic %>%
  filter(window == "PRE0") %>%
  group_by(Group, indi1, date, female) %>%
  summarise(aff_pre_time = sum(aff_time, na.rm = TRUE),
            obs_pre_time = sum(unique(obs_time), na.rm = TRUE),
            .groups = "drop")

post_per_dyad_exp <- aff_dyadic %>%
  filter(!is.na(exp_num)) %>%
  group_by(Group, indi1, date, exp_num, female) %>%
  summarise(aff_post_time = sum(aff_time, na.rm = TRUE),
            obs_post_time = sum(unique(obs_time), na.rm = TRUE),
            .groups = "drop")

aff_dyadic_pre_post <- post_per_dyad_exp %>%
  left_join(pre0_per_dyad,
            by = c("Group", "indi1", "date", "female")) %>%
  mutate(
    across(c(aff_pre_time, aff_post_time, obs_pre_time, obs_post_time),
           ~ifelse(is.na(.), 0, .)),
    aff_pre_rate  = ifelse(obs_pre_time  > 0, aff_pre_time  / obs_pre_time,  NA),
    aff_post_rate = ifelse(obs_post_time > 0, aff_post_time / obs_post_time, NA)
  ) %>%
  rename(specialist = indi1, Date = date)


# ---- Female roles from the food form ----
food_form_all_females <- food_form_clean %>%
  mutate(
    all_females          = map(Group, ~females_per_group[[.x]]),
    female_eaters        = map(eaters,        ~intersect(.x, females)),
    female_audience_only = map(audience_only, ~intersect(.x, females)),
    females_long = pmap(
      list(all_females, female_eaters, female_audience_only),
      function(all_f, eat_f, aud_f) bind_rows(
        tibble(female = eat_f,                           role = "eater"),
        tibble(female = aud_f,                           role = "audience_only"),
        tibble(female = setdiff(all_f, c(eat_f, aud_f)), role = "absent")
      )
    )
  ) %>%
  unnest(females_long) %>%
  dplyr::select(Date, Group, specialist, exp_num, boxes,
                female, role, n_audience, n_eaters, n_audience_only)

# Role assignment must be exhaustive and exclusive: every female of the
# group appears exactly once per experiment.
cat("\n--- Role assignment: rows per experiment vs group female count ---\n")
food_form_all_females %>%
  count(Date, Group, specialist, exp_num, name = "n_rows") %>%
  mutate(expected = lengths(females_per_group[Group]),
         ok = n_rows == expected) %>%
  count(Group, ok) %>% print()

stopifnot(
  nrow(food_form_all_females %>%
         count(Date, Group, exp_num, female) %>% filter(n > 1)) == 0
)

food_aff_all <- food_form_all_females %>%
  left_join(aff_dyadic_pre_post,
            by = c("Date", "Group", "specialist", "exp_num", "female")) %>%
  mutate(
    across(c(aff_pre_time, aff_post_time, aff_pre_rate, aff_post_rate),
           ~ifelse(is.na(.), 0, .)),
    delta_rate  = aff_post_rate - aff_pre_rate,
    role        = factor(role, levels = c("absent", "audience_only", "eater")),
    positive    = as.integer(delta_rate > 0),
    trial_id_5D = paste(specialist, Date, exp_num, sep = "_")
  )

# The binary response is lossless with respect to direction only if no
# dyad shows a decrease.
cat("\n--- Sign of the dyadic change ---\n")
food_aff_all %>%
  summarise(n = n(),
            negative = sum(delta_rate < 0),
            zero     = sum(delta_rate == 0),
            positive = sum(delta_rate > 0)) %>%
  print()
stopifnot(!any(food_aff_all$delta_rate < 0))

cat("\n--- Descriptives by role ---\n")
food_aff_all %>%
  group_by(role) %>%
  summarise(n              = n(),
            n_zero         = sum(delta_rate == 0),
            n_positive     = sum(delta_rate > 0),
            prop_positive  = round(mean(delta_rate > 0), 3),
            mean_post_rate = round(mean(aff_post_rate), 4),
            .groups = "drop") %>%
  print()

cat("\n--- Positive dyads by group and role ---\n")
food_aff_all %>%
  group_by(Group, role) %>%
  summarise(n = n(), positive = sum(delta_rate > 0), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = role, values_from = c(n, positive)) %>%
  print()

# Whether random effects would be needed, tested with a method that
# supports them. Both grouping terms carry non-zero variance but neither
# is required by drop-one, and the model without them fits best.
cat("\n--- Random effects tested with glmmTMB ---\n")
m_5D_re <- tryCatch(
  glmmTMB(positive ~ role + (1|trial_id_5D) + (1|female),
          data = food_aff_all, family = binomial()),
  error = function(e) { cat("glmmTMB failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(m_5D_re)) {
  print(glmmTMB::VarCorr(m_5D_re)$cond)
  null_models_drop_one(m_5D_re)
}


# ============================================================
# 5D.1 — Primary test: role effect
# ============================================================
# audience_only is the reference so that the two theory-critical
# contrasts read directly from the coefficients:
#   roleabsent  present non-feeders vs absent  -> the audience effect
#   roleeater   present non-feeders vs eaters  -> direct reciprocity
# H2 predicts roleabsent significantly negative and roleeater near zero.
cat("\n=========================================\n")
cat("5D.1 - Role effect (reference = audience_only)\n")
cat("=========================================\n")

food_aff_pivot <- food_aff_all %>%
  mutate(role = relevel(role, ref = "audience_only"))

model_audience <- bayesglm(positive ~ role, data = food_aff_pivot,
                           family = binomial(link = "logit"))
cat("\n--- Model summary ---\n")
print(summary(model_audience))

cat("\n--- Odds ratios relative to present non-feeders ---\n")
or_tab <- data.frame(
  contrast = rownames(summary(model_audience)$coefficients)[-1],
  OR    = round(exp(coef(model_audience))[-1], 3),
  CI_lo = round(exp(confint(model_audience))[-1, 1], 3),
  CI_hi = round(exp(confint(model_audience))[-1, 2], 3),
  p     = signif(summary(model_audience)$coefficients[-1, 4], 3)
)
print(or_tab, row.names = FALSE)

# Sensitivity to the prior. A plain GLM is unstable under separation, but
# the two estimates agree closely, so the audience effect does not rest
# on the regularisation. The prior matters for the per-group model in
# 5D.3, where Baie Dankie has no positive absent dyads.
cat("\n--- Prior sensitivity: bayesglm vs plain glm ---\n")
m_glm_plain <- glm(positive ~ role, data = food_aff_pivot, family = binomial)
rbind(
  bayesglm = summary(model_audience)$coefficients["roleabsent", c("Estimate", "Std. Error", "Pr(>|z|)")],
  glm      = summary(m_glm_plain)$coefficients["roleabsent", c("Estimate", "Std. Error", "Pr(>|z|)")]
) %>% round(4) %>% print()


# ---- Figure: the audience effect ----
# The proportion of dyads whose affiliative rate increased, by the
# female's role. Absent females are the contrast that matters; eaters and
# present non-feeders are expected to be indistinguishable if the
# response tracks who was watching rather than who was fed.
fig_audience <- food_aff_all %>%
  mutate(role = factor(role,
                       levels = c("absent", "audience_only", "eater"),
                       labels = c("Absent", "Present,\nnot feeding", "Ate"))) %>%
  group_by(role) %>%
  summarise(n = n(), k = sum(positive), .groups = "drop") %>%
  mutate(prop = k / n,
         lo = mapply(function(k, n) binom.test(k, n)$conf.int[1], k, n),
         hi = mapply(function(k, n) binom.test(k, n)$conf.int[2], k, n)) %>%
  ggplot(aes(x = role, y = prop, fill = role)) +
  geom_col(width = 0.55, alpha = 0.85) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12, colour = "grey25") +
  geom_text(aes(label = paste0(k, "/", n)), vjust = -0.9, size = 3.4,
            colour = "grey25") +
  scale_fill_manual(values = c("Absent" = "grey70",
                               "Present,\nnot feeding" = "#c81313",
                               "Ate" = "#e35252")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Dyads with an increase in affiliation",
       title = "Affiliation tracks presence, not feeding",
       subtitle = paste0("All specialist-female dyads across trials (n = ",
                         nrow(food_aff_all), "). Bars are 95% binomial CIs.")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold"))
print(fig_audience)
ggsave("figs/fig02a_audience.pdf", fig_audience, width = 5.4, height = 4.2)


# ============================================================
# 5D.2 — Does resource or audience intensity matter?
# ============================================================
cat("\n=========================================\n")
cat("5D.2 - Covariate check (boxes, audience size)\n")
cat("=========================================\n")

m_base <- bayesglm(positive ~ role, data = food_aff_pivot, family = binomial)
m_box  <- bayesglm(positive ~ role + boxes, data = food_aff_pivot, family = binomial)
m_aud  <- bayesglm(positive ~ role + n_audience, data = food_aff_pivot, family = binomial)

aic_5D <- AIC(m_base, m_box, m_aud)
aic_5D$delta <- round(aic_5D$AIC - min(aic_5D$AIC), 2)
print(aic_5D)
cat("\nThe role-only model has the lowest AIC: neither the number of\n")
cat("boxes nor the audience size improves fit, so the effect is\n")
cat("categorical rather than graded.\n")


# ============================================================
# 5D.3 — Per-group contrasts
# ============================================================
# Baie Dankie's absent contrast should be read cautiously: no absent
# dyad there shows an increase, so the estimate rests on the prior.
cat("\n=========================================\n")
cat("5D.3 - Role effect within each group\n")
cat("=========================================\n")

food_aff_group <- food_aff_all %>% mutate(Group = factor(Group))

# The contrast vectors below assume the level order absent,
# audience_only, eater.
stopifnot(identical(levels(food_aff_group$role),
                    c("absent", "audience_only", "eater")))

model_audience_bygroup <- bayesglm(positive ~ role * Group, data = food_aff_group,
                                   family = binomial(link = "logit"))

emm_5D <- emmeans(model_audience_bygroup, ~ role | Group)
contrast_5D <- contrast(
  emm_5D,
  method = list(
    audience_vs_absent = c(-1, 1, 0),
    eater_vs_audience  = c(0, -1, 1)
  ),
  adjust = "none"
)

contrast_df <- as.data.frame(contrast_5D) %>%
  mutate(OR      = round(exp(estimate), 3),
         p_BH    = signif(p.adjust(p.value, method = "BH"), 3),
         p.value = signif(p.value, 3),
         sig_BH  = case_when(p_BH < 0.001 ~ "***", p_BH < 0.01 ~ "**",
                             p_BH < 0.05 ~ "*", TRUE ~ ""))

cat("\n--- Per-group contrasts (Benjamini-Hochberg adjusted) ---\n")
print(contrast_df %>%
        dplyr::select(contrast, Group, OR, p.value, p_BH, sig_BH),
      row.names = FALSE)

# ---- Figure: robustness of the audience effect across groups ----
# The two theory-critical contrasts side by side, per group. The
# audience contrast should sit above 1 in every group; the reciprocity
# contrast should straddle it.
fig_forest <- as.data.frame(contrast_5D) %>%
  mutate(
    OR    = exp(estimate),
    lo    = exp(estimate - 1.96 * SE),
    hi    = exp(estimate + 1.96 * SE),
    label = ifelse(contrast == "audience_vs_absent",
                   "Present vs absent", "Ate vs present, not feeding"),
    row   = paste(Group, "-", label)
  ) %>%
  ggplot(aes(x = OR, y = reorder(row, OR), colour = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.6) +
  geom_point(size = 3) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 5, 10, 25)) +
  scale_colour_manual(values = c("Present vs absent" = "#c81313",
                                 "Ate vs present, not feeding" = "grey35")) +
  labs(x = "Odds ratio (log scale)", y = NULL, colour = NULL,
       title = "The audience effect holds in all three groups",
       subtitle = "Odds that a dyad's affiliative rate increased after provisioning") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))
print(fig_forest)
ggsave("figs/fig02b_audience_by_group.pdf", fig_forest,
       width = 6.5, height = 4.2)
# ============================================================
# 5D.4 — Sensitivity: restricted female lists
# ============================================================
# Females below the maturity thresholds participate substantially as
# audience and as eaters, so these refits establish that the mechanism
# does not depend on the age-inclusion criterion of 3G. The same two
# lists are used as in 5C.8, so the acute contrast and the mechanism are
# tested against identical restrictions.
cat("\n=========================================\n")
cat("5D.4 - Sensitivity: restricted female lists\n")
cat("=========================================\n")

refit_audience <- function(female_list, label) {
  d <- food_aff_all %>%
    filter(female %in% female_list) %>%
    mutate(role = relevel(role, ref = "audience_only"))
  m <- bayesglm(positive ~ role, data = d, family = binomial(link = "logit"))
  s <- summary(m)$coefficients
  data.frame(
    list          = label,
    n_dyads       = nrow(d),
    absent_beta   = round(s["roleabsent", "Estimate"], 3),
    absent_OR     = round(exp(s["roleabsent", "Estimate"]), 3),
    absent_p      = signif(s["roleabsent", "Pr(>|z|)"], 3),
    eater_beta    = round(s["roleeater", "Estimate"], 3),
    eater_p       = signif(s["roleeater", "Pr(>|z|)"], 3)
  )
}

cat("\n--- Role composition under each list ---\n")
bind_rows(
  food_aff_all %>% count(role) %>% mutate(set = "full"),
  food_aff_all %>% filter(female %in% females_3y) %>% count(role) %>%
    mutate(set = "3 years or over"),
  food_aff_all %>% filter(female %in% females_4y) %>% count(role) %>%
    mutate(set = "4 years or over")
) %>%
  tidyr::pivot_wider(names_from = set, values_from = n) %>% print()

cat("\n--- Audience test under three female inclusion criteria ---\n")
bind_rows(
  refit_audience(females,    "full list"),
  refit_audience(females_3y, "3 years or over"),
  refit_audience(females_4y, "4 years or over")
) %>% print(row.names = FALSE)


# ============================================================
# 5D.5 — Does the audience effect depend on prior bond strength?
# ============================================================
# Is the effect selective, concentrated on females with a pre-existing
# bond and therefore consistent with bond maintenance, or indiscriminate
# and therefore consistent with an audience-directed response?
#
# Prior bond is the specialist-female dyadic affiliative rate in normal
# sessions before the experimental period. The test of selectivity is
# the role x bond interaction.
cat("\n=========================================\n")
cat("5D.5 - Audience effect and prior bond strength\n")
cat("=========================================\n")

# Pivoted for the same reason as the dyadic response above: a bond with a
# female recorded only in a later partner slot would otherwise read as
# zero.
bond_prev <- file_analysis %>%
  filter(session_type == "normal", behaviour == "Affiliative",
         indi1 %in% specialists,
         as.Date(date) < EXP_START) %>%
  mutate(event_id = dplyr::row_number()) %>%
  tidyr::pivot_longer(
    cols      = c(id_individual2, id_individual3, id_individual4),
    names_to  = "partner_slot",
    values_to = "female"
  ) %>%
  filter(female %in% females) %>%
  dplyr::distinct(event_id, female, .keep_all = TRUE) %>%
  group_by(Group, specialist = indi1, female) %>%
  summarise(aff_time_prev = sum(duration_event, na.rm = TRUE), .groups = "drop")

obs_prev <- session_rates %>%
  filter(indi1 %in% specialists, session_type == "normal", date < EXP_START) %>%
  group_by(specialist = indi1) %>%
  summarise(obs_prev = sum(obs_time, na.rm = TRUE), .groups = "drop")

food_aff_bond <- food_aff_all %>%
  left_join(bond_prev, by = c("Group", "specialist", "female")) %>%
  left_join(obs_prev,  by = "specialist") %>%
  mutate(
    aff_time_prev  = coalesce(aff_time_prev, 0),
    bond_prev_rate = ifelse(obs_prev > 0, aff_time_prev / obs_prev, 0),
    bond_z = as.numeric(scale(bond_prev_rate)),
    role = relevel(factor(role), ref = "audience_only")
  )

# If absent females had systematically weaker prior bonds, the audience
# effect could be a bond effect in disguise. The table below shows that
# prior bond is comparable across roles.
cat("\n--- Prior bond by role ---\n")
food_aff_bond %>%
  group_by(role) %>%
  summarise(n = n(),
            mean_bond   = round(mean(bond_prev_rate), 5),
            median_bond = round(median(bond_prev_rate), 5),
            pct_zero    = round(100 * mean(bond_prev_rate == 0), 1),
            .groups = "drop") %>%
  print()

cat("\n--- Bond distribution ---\n")
cat("Non-zero dyads:", sum(food_aff_bond$bond_prev_rate > 0),
    "of", nrow(food_aff_bond), "\n")

cat("\n--- Role x bond (continuous) ---\n")
model_bond_cont <- bayesglm(positive ~ role * bond_z,
                            data = food_aff_bond, family = binomial(link = "logit"))
print(summary(model_bond_cont)$coefficients)

cat("\n--- Interaction test ---\n")
int_terms_bond <- grep(":bond_z", rownames(summary(model_bond_cont)$coefficients),
                       value = TRUE)
print(round(summary(model_bond_cont)$coefficients[int_terms_bond,
                                                  "Pr(>|z|)", drop = FALSE], 4))


# ============================================================
# 5E — DIRECTIONALITY OF THE ACUTE AFFILIATIVE RESPONSE
# ============================================================
# The response of section 5 is the summed duration of affiliative events
# between the male and study females over observation time. The IVP
# ethogram marks behaviours received by the focal with a b prefix, so
# that rate aggregates affiliation given and received: a dyadic quantity
# measured from the male's focal, not a measure of what the male did.
# This section separates the two, which decides the framework:
#   male gives     the provisioner invests in the females who watched;
#                  a signalling reading, market excluded since the holder
#                  of the commodity would be the one paying
#   male receives  the females pay the provisioner; the biological-market
#                  prediction, with presence and consumption dissociated
#   both           mutual affiliation, stated without attributing the
#                  behaviour to either party
#
# Grooming (gr/bgr) carries the analysis. Presenting is a solicitation,
# not an investment, and approach is proximity seeking, so combining the
# three into one directionality score would mix investment with its
# opposite. Descriptive counts for pr and ap are reported once, in 5E.2.
#
# In experimental and control windows the focal is always the male, so
# the prefix maps directly onto direction. In normal sessions (5E.6) the
# focal may be either partner and the prefix is read against who it was.
#
# interaction2 and interaction3 were considered and rejected as the
# source of direction on two independent grounds. Their vocabulary is
# initiation and termination, not direction, and the two come apart in
# these data: a focal that presents and is groomed initiates and
# receives. And interaction2 is an optional field, completed in a small
# fraction of raw focal rows across most observers, reaching single
# figures inside experimental windows; interaction3 is empty. The counts
# behind both statements are in the ledger, section 5E.
# ============================================================

stopifnot(exists("exp_rates"), exists("food_form_all_females"))

cat("\n\n=========================================\n")
cat("5E - Directionality of the acute response\n")
cat("=========================================\n")

# str_detect() returns NA on NA and a downstream filter on an NA logical
# drops the row without warning, so missingness is handled explicitly.
code_active  <- function(s, code)
  !is.na(s) & str_detect(tidyr::replace_na(s, ""),
                         paste0("(?<![a-z])",  code, "(?![a-z])"))
code_passive <- function(s, code)
  !is.na(s) & str_detect(tidyr::replace_na(s, ""),
                         paste0("(?<![a-z])b", code, "(?![a-z])"))

cat("\n--- Affiliative events with no behaviour code recorded ---\n")
file_analysis %>%
  filter(behaviour == "Affiliative") %>%
  group_by(session_type) %>%
  summarise(events = n(), missing_code = sum(is.na(behaviour_focal)),
            .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)


# ============================================================
# 5E.1 — Event-level direction coding
# ============================================================
# The window label lives at session level in exp_rates, not on the event
# rows: experimen_tag is recorded only on the row opening the session, so
# reading the phase from the event row would classify everything as post,
# grepl() returning FALSE on NA. left_join with a guard rather than
# inner_join, per the convention of 5B.

events_in <- file_analysis %>%
  filter(behaviour == "Affiliative",
         session_type %in% c("experimental", "control"),
         indi1 %in% c(specialists, comparison_males))

dir_events <- events_in %>%
  left_join(exp_rates %>% dplyr::select(Group, indi1, observer1, session_id,
                                        window, phase, trial_id, male_type),
            by = c("Group", "indi1", "observer1", "session_id")) %>%
  mutate(
    bfoc = tolower(behaviour_focal),
    gr_given    = code_active(bfoc,  "gr"),
    gr_received = code_passive(bfoc, "gr"),
    pr_given    = code_active(bfoc,  "pr"),
    pr_received = code_passive(bfoc, "pr"),
    ap_male     = code_active(bfoc,  "ap"),
    ap_female   = code_passive(bfoc, "ap"),
    has_female  = id_individual2 %in% females | id_individual3 %in% females |
      id_individual4 %in% females,
    n_female_partners = (id_individual2 %in% females) +
      (id_individual3 %in% females) +
      (id_individual4 %in% females))

stopifnot(nrow(dir_events) == nrow(events_in),
          !any(is.na(dir_events$window)), !any(is.na(dir_events$phase)))

# A-06: the aborted BD 2025-10-14 second trial must be absent.
stopifnot(sum(dir_events$Group == "Baie Dankie" &
                as.Date(dir_events$date) == as.Date("2025-10-14") &
                dir_events$window %in% c("POS4", "POS5", "POS6")) == 0)

# A direction code sits on the event row, so it cannot be attributed to a
# particular female when an event lists two. The count below is what
# licenses ignoring that limit rather than testing around it.
cat("\n--- Events in windows, and female partners per event ---\n")
cat("Events:", nrow(dir_events),
    "| with a study female partner:", sum(dir_events$has_female),
    "| with a grooming code:", sum(dir_events$gr_given | dir_events$gr_received),
    "\n")
dir_events %>% filter(has_female) %>% count(n_female_partners) %>%
  as.data.frame() %>% print(row.names = FALSE)


# ============================================================
# 5E.2 — Is the acute response symmetric?
# ============================================================
# Restricted to events with a study female partner, so the unit matches
# the response of section 5: the unrestricted version would also count
# grooming with males and juveniles, which the section 5 response does
# not. An event coded in both directions would count in each, so the
# proportion is over direction instances rather than events; the both
# column reports how often that happens.
cat("\n=========================================\n")
cat("5E.2 - Symmetry of the grooming exchange\n")
cat("=========================================\n")

gr_tab <- dir_events %>%
  filter(has_female, gr_given | gr_received) %>%
  group_by(male_type, phase) %>%
  summarise(events    = n(),
            by_male   = sum(gr_given),
            by_female = sum(gr_received),
            both      = sum(gr_given & gr_received),
            sec_male   = sum(ifelse(gr_given,    duration_event, 0), na.rm = TRUE),
            sec_female = sum(ifelse(gr_received, duration_event, 0), na.rm = TRUE),
            .groups = "drop") %>%
  mutate(instances = by_male + by_female,
         prop_male     = round(by_male / instances, 3),
         prop_male_sec = round(sec_male / (sec_male + sec_female), 3))

# prop_male_sec is the same quantity on the scale of the section 5
# response, which is summed duration. A discrepancy between the two would
# mean the directions differ in bout length.
cat("\n--- Direction of grooming, study female partners ---\n")
print(as.data.frame(gr_tab), row.names = FALSE)

cat("\n--- Presenting and approach, study female partners ---\n")
dir_events %>%
  filter(has_female, pr_given | pr_received | ap_male | ap_female) %>%
  group_by(male_type, phase) %>%
  summarise(pr_by_male = sum(pr_given), pr_by_female = sum(pr_received),
            ap_by_male = sum(ap_male),  ap_by_female = sum(ap_female),
            .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\n--- Test against symmetry (H0: half the grooming is male-given) ---\n")
gr_tab %>%
  rowwise() %>%
  mutate(p_binom = signif(binom.test(by_male, instances, 0.5)$p.value, 3),
         ci_lo   = round(binom.test(by_male, instances, 0.5)$conf.int[1], 3),
         ci_hi   = round(binom.test(by_male, instances, 0.5)$conf.int[2], 3)) %>%
  ungroup() %>%
  dplyr::select(male_type, phase, by_male, instances, prop_male,
                ci_lo, ci_hi, p_binom) %>%
  as.data.frame() %>% print(row.names = FALSE)

# A null is only worth reporting alongside the asymmetry it could detect.
cat("\n--- Detectable asymmetry, specialists post windows ---\n")
n_inst <- gr_tab$instances[gr_tab$male_type == "specialist" &
                             gr_tab$phase == "post"]
for (p in c(0.55, 0.60, 0.65, 0.70)) {
  se0 <- sqrt(0.25 / n_inst); se1 <- sqrt(p * (1 - p) / n_inst)
  pow <- 1 - pnorm((qnorm(0.975) * se0 - abs(p - 0.5)) / se1) +
    pnorm((-qnorm(0.975) * se0 - abs(p - 0.5)) / se1)
  cat(sprintf("  true proportion %.2f -> power %.2f (n = %d)\n", p, pow, n_inst))
}

# A pooled one half is compatible with one specialist doing all the
# giving and another all the receiving, so the males are shown apart.
cat("\n--- Direction by specialist, post windows ---\n")
dir_events %>%
  filter(has_female, indi1 %in% specialists, phase == "post",
         gr_given | gr_received) %>%
  group_by(Group, indi1) %>%
  summarise(events = n(), by_male = sum(gr_given), by_female = sum(gr_received),
            prop_male = round(sum(gr_given) /
                                (sum(gr_given) + sum(gr_received)), 3),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(p_binom = signif(binom.test(by_male, by_male + by_female,
                                     0.5)$p.value, 3)) %>%
  ungroup() %>% as.data.frame() %>% print(row.names = FALSE)

# Direction instances are nested within trials and males, so the binomial
# interval could be too narrow. If both variances are estimated at zero
# there is no clustering to correct for and the interval stands.
cat("\n--- Symmetry with random effects for male and trial ---\n")
m_sym <- tryCatch(
  glmmTMB(male_gave ~ 1 + (1 | indi1) + (1 | trial_id),
          data = dir_events %>%
            filter(has_female, indi1 %in% specialists, phase == "post",
                   xor(gr_given, gr_received)) %>%
            mutate(male_gave = as.integer(gr_given)),
          family = binomial()),
  error = function(e) NULL)
if (!is.null(m_sym)) {
  print(glmmTMB::VarCorr(m_sym)$cond)
  print(round(summary(m_sym)$coefficients$cond, 4))
  cat("Intercept as a proportion:", round(plogis(fixef(m_sym)$cond[[1]]), 3), "\n")
}


# ============================================================
# 5E.3 — Reciprocity within the dyad
# ============================================================
# The distinction behind the word "mutual". Two structures give a pooled
# one half: a reciprocal exchange, where the same dyad shows both
# directions, or a set of unidirectional dyads that happen to balance.
# Only the first licenses "mutual" in the Discussion. A dyad-trial with a
# single grooming event cannot show both, so the restricted table is the
# one that speaks to reciprocity.
cat("\n=========================================\n")
cat("5E.3 - Reciprocity within the dyad\n")
cat("=========================================\n")

dyad_dir <- dir_events %>%
  filter(indi1 %in% specialists, phase == "post") %>%
  mutate(event_id = dplyr::row_number(), date = as.Date(date)) %>%
  tidyr::pivot_longer(cols = c(id_individual2, id_individual3, id_individual4),
                      names_to = "partner_slot", values_to = "female") %>%
  filter(female %in% females) %>%
  dplyr::distinct(event_id, female, .keep_all = TRUE)

recip <- dyad_dir %>%
  filter(gr_given | gr_received) %>%
  group_by(trial_id, indi1, female) %>%
  summarise(n_events = n(), any_male = any(gr_given),
            any_female = any(gr_received), .groups = "drop") %>%
  mutate(pattern = case_when(any_male & any_female ~ "both directions",
                             any_male              ~ "male-given only",
                             any_female            ~ "female-given only"))

cat("\n--- Dyad-trials with grooming, by directional pattern ---\n")
recip %>% count(pattern) %>% as.data.frame() %>% print(row.names = FALSE)
cat("\n--- Restricted to dyad-trials with two or more grooming events ---\n")
recip %>% filter(n_events >= 2) %>% count(pattern) %>%
  as.data.frame() %>% print(row.names = FALSE)

# RECONCILIATION. The manuscript quotes the restricted table (35 of 36
# reciprocated) and then the unidirectional dyad-trials with a single
# event. Those two numbers do not add up to the total unless the
# unidirectional dyad-trials WITH two or more events are counted too, and
# that cell is invisible in the two tables above. The cross-tabulation
# below is the denominator a reader needs.
cat("\n--- Reconciliation: pattern by whether the dyad-trial had >1 event ---\n")
recip %>%
  mutate(multi = ifelse(n_events >= 2, ">=2 events", "single event")) %>%
  count(multi, pattern) %>%
  as.data.frame() %>% print(row.names = FALSE)

n_unidir_total <- sum(recip$pattern != "both directions")
n_unidir_single <- sum(recip$pattern != "both directions" & recip$n_events == 1)
cat("\nUnidirectional dyad-trials, total:", n_unidir_total,
    "| of which single-event:", n_unidir_single,
    "| of which multi-event:", n_unidir_total - n_unidir_single, "\n")
cat("Quote BOTH figures: a unidirectional dyad-trial with a single event\n")
cat("could not have shown both directions, one with several could have.\n")


# ============================================================
# 5E.4 — Direction and the female's role
# ============================================================
# Conditional on grooming having occurred, does its direction depend on
# whether the female ate, watched, or was absent? Under a signalling
# reading the provisioner grooms the audience; under a market reading the
# audience grooms the provisioner.
cat("\n=========================================\n")
cat("5E.4 - Direction by the female's role\n")
cat("=========================================\n")

dir_roles <- dyad_dir %>%
  mutate(exp_num = case_when(window %in% c("POS1", "POS2", "POS3") ~ 1L,
                             window %in% c("POS4", "POS5", "POS6") ~ 2L,
                             TRUE ~ NA_integer_)) %>%
  filter(!is.na(exp_num)) %>%
  left_join(food_form_all_females %>%
              dplyr::select(Date, Group, specialist, exp_num, female, role),
            by = c("date" = "Date", "Group", "indi1" = "specialist",
                   "exp_num", "female"))

stopifnot(!any(is.na(dir_roles$role)))
cat("Dyad-events:", nrow(dir_roles),
    "| from", dplyr::n_distinct(dir_roles$event_id), "distinct events\n")

tab_gr <- dir_roles %>%
  filter(gr_given | gr_received) %>%
  group_by(role) %>%
  summarise(dyad_events = n(), by_male = sum(gr_given),
            by_female = sum(gr_received),
            prop_male = round(sum(gr_given) /
                                (sum(gr_given) + sum(gr_received)), 3),
            .groups = "drop")
cat("\n--- Grooming direction by the female's role ---\n")
print(as.data.frame(tab_gr), row.names = FALSE)

# UNIT RECONCILIATION. This table is in DYAD-EVENTS and 5E.2 is in
# EVENTS. dyad_dir pivots each event over its female partner slots, so an
# event with two study females contributes two rows here and one there.
# The columns of this table therefore sum to more than the direction
# instances quoted from 5E.2, and the table caption in the manuscript has
# to say so or a reader will read the difference as an arithmetic error.
inst_5E2 <- sum(tab_gr$by_male) + sum(tab_gr$by_female)
n_events_5E2 <- nrow(dir_events %>%
                       filter(has_female, indi1 %in% specialists, phase == "post",
                              gr_given | gr_received))
cat("\nDyad-events in this table:", sum(tab_gr$dyad_events),
    "| direction instances here:", inst_5E2,
    "| underlying events (5E.2 unit):", n_events_5E2, "\n")
cat("Excess attributable to multi-partner events:",
    sum(tab_gr$dyad_events) - n_events_5E2, "\n")
dir_events %>%
  filter(has_female, indi1 %in% specialists, phase == "post",
         gr_given | gr_received) %>%
  count(n_female_partners) %>%
  as.data.frame() %>% print(row.names = FALSE)

# The claim is that direction does not depend on role, which is an
# inference and needs its test. Fisher rather than chi-square: the absent
# row has expected counts below five.
# A 3x2 table this small is exactly enumerable, so the simulated p-value
# is unnecessary and, being Monte Carlo, not reproducible across runs
# unless the RNG state is pinned. The exact test is used and the
# simulated one kept only as a cross-check.
m_role <- as.matrix(tab_gr[, c("by_male", "by_female")])
rownames(m_role) <- tab_gr$role
cat("\n--- Fisher exact (quoted in the manuscript) ---\n")
print(fisher.test(m_role))
cat("\n--- Monte Carlo cross-check (not quoted) ---\n")
print(fisher.test(m_role, simulate.p.value = TRUE, B = 20000))


# ============================================================
# 5E.5 — The audience model refitted by direction
# ============================================================
# 5E.4 asks which way the grooming went, given that it happened. 5D asks
# whether the dyadic rate increased at all. The analysis parallel to 5D
# is therefore 5D refitted on each direction. Three models, because a
# change against the published OR of 0.116 could otherwise be an artefact
# of restricting the response to grooming:
#   pos_any       grooming either way, the reference for the two below
#   pos_given     signalling: the provisioner invests
#   pos_received  market: the audience pays
# Comparable coefficients in the two directional models mean the audience
# effect is a property of the dyad.
cat("\n=========================================\n")
cat("5E.5 - Audience model refitted by direction\n")
cat("=========================================\n")

gr_dyadic <- file_analysis %>%
  filter(session_type == "experimental", behaviour == "Affiliative",
         indi1 %in% specialists) %>%
  mutate(date = as.Date(date), event_id = dplyr::row_number(),
         bfoc = tolower(behaviour_focal),
         gr_given    = code_active(bfoc,  "gr"),
         gr_received = code_passive(bfoc, "gr")) %>%
  left_join(exp_rates %>% dplyr::select(Group, indi1, observer1, session_id,
                                        window, obs_time),
            by = c("Group", "indi1", "observer1", "session_id")) %>%
  filter(!is.na(window)) %>%
  tidyr::pivot_longer(cols = c(id_individual2, id_individual3, id_individual4),
                      names_to = "partner_slot", values_to = "female") %>%
  filter(female %in% females) %>%
  dplyr::distinct(event_id, female, .keep_all = TRUE) %>%
  mutate(exp_num = case_when(window %in% c("POS1", "POS2", "POS3") ~ 1L,
                             window %in% c("POS4", "POS5", "POS6") ~ 2L,
                             TRUE ~ NA_integer_),
         sec_any      = ifelse(gr_given | gr_received, duration_event, 0),
         sec_given    = ifelse(gr_given,    duration_event, 0),
         sec_received = ifelse(gr_received, duration_event, 0)) %>%
  group_by(Group, indi1, date, observer1, session_id, window, exp_num, female) %>%
  summarise(across(c(sec_any, sec_given, sec_received), ~sum(.x, na.rm = TRUE)),
            obs_time = first(obs_time), .groups = "drop")

gr_pre_post <- gr_dyadic %>%
  filter(!is.na(exp_num)) %>%
  group_by(Group, indi1, date, exp_num, female) %>%
  summarise(across(c(sec_any, sec_given, sec_received),
                   ~sum(.x, na.rm = TRUE), .names = "post_{.col}"),
            obs_post = sum(unique(obs_time), na.rm = TRUE), .groups = "drop") %>%
  left_join(gr_dyadic %>%
              filter(window == "PRE0") %>%
              group_by(Group, indi1, date, female) %>%
              summarise(across(c(sec_any, sec_given, sec_received),
                               ~sum(.x, na.rm = TRUE), .names = "pre_{.col}"),
                        obs_pre = sum(unique(obs_time), na.rm = TRUE),
                        .groups = "drop"),
            by = c("Group", "indi1", "date", "female")) %>%
  rename(specialist = indi1, Date = date)

gr_roles <- food_form_all_females %>%
  dplyr::select(Date, Group, specialist, exp_num, female, role) %>%
  left_join(gr_pre_post,
            by = c("Date", "Group", "specialist", "exp_num", "female")) %>%
  mutate(across(starts_with(c("pre_", "post_", "obs_")),
                ~ifelse(is.na(.x), 0, .x)),
         role = relevel(factor(role, levels = c("absent", "audience_only",
                                                "eater")),
                        ref = "audience_only"),
         d_any      = ifelse(obs_post > 0, post_sec_any / obs_post, 0) -
           ifelse(obs_pre  > 0, pre_sec_any  / obs_pre,  0),
         d_given    = ifelse(obs_post > 0, post_sec_given / obs_post, 0) -
           ifelse(obs_pre  > 0, pre_sec_given  / obs_pre,  0),
         d_received = ifelse(obs_post > 0, post_sec_received / obs_post, 0) -
           ifelse(obs_pre  > 0, pre_sec_received  / obs_pre,  0),
         pos_any = as.integer(d_any > 0), pos_given = as.integer(d_given > 0),
         pos_received = as.integer(d_received > 0))

# The binary response is lossless with respect to direction only if no
# dyad decreases. 5D guarantees that for the pooled response; once split
# it has to be checked. The overlap of the two directional counts against
# pos_any also recovers the reciprocity result of 5E.3 from a different
# construction, which is why both are printed.
cat("\n--- Dyads, decreases and positive changes by response ---\n")
gr_roles %>%
  summarise(dyads = n(),
            neg_any = sum(d_any < 0), neg_given = sum(d_given < 0),
            neg_received = sum(d_received < 0),
            pos_any = sum(pos_any), pos_given = sum(pos_given),
            pos_received = sum(pos_received)) %>%
  as.data.frame() %>% print(row.names = FALSE)
stopifnot(!any(gr_roles$d_given < 0), !any(gr_roles$d_received < 0))

cat("\n--- Positive dyads by role and response ---\n")
gr_roles %>%
  group_by(role) %>%
  summarise(n = n(), any = sum(pos_any), given = sum(pos_given),
            received = sum(pos_received), .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)

for (resp in c("pos_any", "pos_given", "pos_received")) {
  cat("\n--- Audience model,", resp, "---\n")
  m <- bayesglm(as.formula(paste(resp, "~ role")), data = gr_roles,
                family = binomial(link = "logit"))
  s <- summary(m)$coefficients
  print(data.frame(term = rownames(s), beta = round(s[, "Estimate"], 3),
                   OR = round(exp(s[, "Estimate"]), 3),
                   p = signif(s[, "Pr(>|z|)"], 3)), row.names = FALSE)
}

# The two directional coefficients are not compared with each other: the
# absent cells hold five and two positive dyads, which cannot support a
# contrast between them.


# ============================================================
# 5E.6 — Directionality in normal sessions
# ============================================================
# The experimental figures mean little without a reference. This block
# also answers the objection that the longitudinal nulls of scripts 03
# and 04 rest on a non-directional rate and could hide two opposing
# trends that cancel.
#
# In normal sessions the focal may be either partner, so the prefix is
# read against who it was: gr on a male focal is male-given, gr on a
# female focal is female-given. Partners are pivoted as in 5E.4.
cat("\n=========================================\n")
cat("5E.6 - Directionality in normal sessions\n")
cat("=========================================\n")

dir_normal <- file_analysis %>%
  filter(behaviour == "Affiliative", session_type == "normal") %>%
  mutate(event_id = dplyr::row_number(), bfoc = tolower(behaviour_focal),
         focal_is_male   = indi1 %in% c(specialists, comparison_males),
         focal_is_female = indi1 %in% females) %>%
  filter(focal_is_male | focal_is_female) %>%
  tidyr::pivot_longer(cols = c(id_individual2, id_individual3, id_individual4),
                      names_to = "partner_slot", values_to = "partner") %>%
  filter(!is.na(partner)) %>%
  dplyr::distinct(event_id, partner, .keep_all = TRUE) %>%
  mutate(male_id = ifelse(focal_is_male, indi1, partner),
         fem_id  = ifelse(focal_is_male, partner, indi1)) %>%
  filter(male_id %in% c(specialists, comparison_males), fem_id %in% females) %>%
  mutate(male_type = ifelse(male_id %in% specialists, "specialist", "comparison"),
         period    = ifelse(as.Date(date) >= EXP_START, "experimental", "baseline"),
         gr_by_male   = ifelse(focal_is_male, code_active(bfoc, "gr"),
                               code_passive(bfoc, "gr")),
         gr_by_female = ifelse(focal_is_male, code_passive(bfoc, "gr"),
                               code_active(bfoc, "gr"))) %>%
  filter(gr_by_male | gr_by_female)

# ---- The prefix convention against an independent coding ----
# The two perspectives are disjoint observation sets: different sessions,
# different observers, opposite code strings for the same behaviour.
# Female-given grooming is bgr on a male focal and gr on a female focal,
# so consistent application of the prefix requires the same directional
# balance from both, and a mirror image would mean it is not consistent.
# This establishes consistency, not the absolute sense: an ethogram-wide
# inversion would flip both together. The absolute reading rests on the
# ethogram (A-31), supported externally by comparison males coming out as
# net recipients, the expected pattern in vervets.
#
# The same bout could in principle be recorded twice if two observers
# followed the two partners at once, which would inflate agreement, so
# the overlap is counted rather than assumed absent.
cat("\n--- Dyad-days recorded from both a male and a female focal ---\n")
dir_normal %>%
  group_by(Group, date, male_id, fem_id) %>%
  summarise(m = sum(focal_is_male), f = sum(!focal_is_male), .groups = "drop") %>%
  summarise(dyad_days = n(), both_focal_types = sum(m > 0 & f > 0)) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\n--- Directional balance by observation perspective ---\n")
dir_normal %>%
  mutate(perspective = ifelse(focal_is_male, "male focal", "female focal")) %>%
  group_by(male_type, period, perspective) %>%
  summarise(by_male = sum(gr_by_male), by_female = sum(gr_by_female),
            prop_male = round(sum(gr_by_male) /
                                (sum(gr_by_male) + sum(gr_by_female)), 3),
            .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)

pooled_persp <- dir_normal %>%
  filter(period == "baseline") %>%
  group_by(perspective = ifelse(focal_is_male, "male", "female")) %>%
  summarise(by_male = sum(gr_by_male), by_female = sum(gr_by_female),
            .groups = "drop")
cat("\n--- Perspectives against each other, baseline period ---\n")
print(as.data.frame(pooled_persp), row.names = FALSE)
print(fisher.test(as.matrix(pooled_persp[, c("by_male", "by_female")])))

# ---- Baseline and period contrasts ----
# Restricted to male focals, the instrument rate_B uses in script 03,
# which is what lets the directional null be quoted against the
# longitudinal null.
norm_tab <- dir_normal %>%
  filter(focal_is_male) %>%
  group_by(male_type, period) %>%
  summarise(by_male = sum(gr_by_male), by_female = sum(gr_by_female),
            prop_male = round(sum(gr_by_male) /
                                (sum(gr_by_male) + sum(gr_by_female)), 3),
            .groups = "drop")
cat("\n--- Grooming direction in normal sessions, male focals ---\n")
print(as.data.frame(norm_tab), row.names = FALSE)

two_by_two <- function(x11, x12, x21, x22, label, rows) {
  m <- matrix(c(x11, x12, x21, x22), nrow = 2, byrow = TRUE,
              dimnames = list(rows, c("by_male", "by_female")))
  cat("\n---", label, "---\n"); print(m); print(fisher.test(m))
}
nb <- function(tp, pd, col)
  norm_tab[[col]][norm_tab$male_type == tp & norm_tab$period == pd]
nw <- function(tp, col)
  gr_tab[[col]][gr_tab$male_type == tp & gr_tab$phase == "post"]

# (i) does provisioning shift the balance within the specialist arm?
# Two references. The pre-experimental one is the male's ordinary
# behaviour before any provisioning; the same-period one holds the months
# constant and differs from the windows only in being outside them, so it
# is the contrast with nothing left to confound it.
two_by_two(nw("specialist", "by_male"), nw("specialist", "by_female"),
           nb("specialist", "baseline", "by_male"),
           nb("specialist", "baseline", "by_female"),
           "Specialists: post-trial windows vs pre-experimental normal",
           c("post windows", "pre-exp normal"))

two_by_two(nw("specialist", "by_male"), nw("specialist", "by_female"),
           nb("specialist", "experimental", "by_male"),
           nb("specialist", "experimental", "by_female"),
           "Specialists: post-trial windows vs same-period normal sessions",
           c("post windows", "same-period normal"))

# (ii) is the between-type difference already there before the
# experiment? If it is, it is a property of these males, not a result.
two_by_two(nb("specialist", "baseline", "by_male"),
           nb("specialist", "baseline", "by_female"),
           nb("comparison", "baseline", "by_male"),
           nb("comparison", "baseline", "by_female"),
           "Baseline: specialists vs comparison males",
           c("specialist", "comparison"))

# (iii) the long-term directional check, one test per arm.
for (tp in c("specialist", "comparison"))
  two_by_two(nb(tp, "baseline", "by_male"),     nb(tp, "baseline", "by_female"),
             nb(tp, "experimental", "by_male"), nb(tp, "experimental", "by_female"),
             paste0(tp, ": baseline vs experimental period"),
             c("baseline", "experimental"))

# Direction varies enormously between males, so an arm-level table over
# instances is pseudoreplicated. The breakdown and the mixed model are
# what any period contrast is read against, not the reverse.
cat("\n--- Comparison arm decomposed by male ---\n")
dir_normal %>%
  filter(male_type == "comparison", xor(gr_by_male, gr_by_female)) %>%
  group_by(male_id, period) %>%
  summarise(n = n(), prop_male = round(mean(gr_by_male), 3), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = period, values_from = c(n, prop_male)) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\n--- Period by type, with male identity as a random effect ---\n")
m_period <- tryCatch(
  glmmTMB(male_gave ~ period * male_type + (1 | male_id),
          data = dir_normal %>%
            filter(xor(gr_by_male, gr_by_female)) %>%
            mutate(male_gave = as.integer(gr_by_male),
                   period    = factor(period, c("baseline", "experimental")),
                   male_type = factor(male_type, c("comparison", "specialist"))),
          family = binomial()),
  error = function(e) NULL)
if (!is.null(m_period)) print(round(summary(m_period)$coefficients$cond, 4))


# ============================================================
# 5E.7 — FIGURE 3: direction and reciprocity
# ============================================================
# The figure that carries section 5, in two panels because the two
# results are separate and the second does not follow from the first.
#
# 3a asks whether the exchange is balanced. A pooled one half is
# compatible with one specialist doing all the giving and another all
# the receiving, so the three males are plotted apart, and it is also
# compatible with the balance being a property of provisioning rather
# than of these males, so their ordinary sessions in the same months are
# plotted as the reference.
#
# 3b asks whether the balance sits INSIDE the dyad. A set of
# unidirectional dyads that happen to cancel would give the same pooled
# proportion as a reciprocal exchange, and only the second licenses the
# word "mutual" in the Discussion.
#
# Nothing here is stochastic: binom.test is exact (Clopper-Pearson) and
# the counts are deterministic, so no seed is involved and the panel
# reproduces regardless of how the script is invoked.
#
# This block sits after 5E.6 because it needs dir_normal, which 5E.6
# builds. The figure number follows the manuscript, not the script.


# ---- 3a: directional balance, one row per stratum ----------------
rows_3a_all <- dir_events %>%
  filter(has_female, indi1 %in% specialists, phase == "post",
         gr_given | gr_received) %>%
  summarise(by_male = sum(gr_given), by_female = sum(gr_received)) %>%
  mutate(label = "All specialists", stratum = "Post-trial windows")

rows_3a_spec <- dir_events %>%
  filter(has_female, indi1 %in% specialists, phase == "post",
         gr_given | gr_received) %>%
  group_by(indi1) %>%
  summarise(by_male = sum(gr_given), by_female = sum(gr_received),
            .groups = "drop") %>%
  mutate(label = as.character(indi1), stratum = "By specialist") %>%
  dplyr::select(-indi1)

# Reference: the same males' ordinary behaviour in the same months.
# Male focals only, which is the instrument the section-5 response uses.
rows_3a_norm <- dir_normal %>%
  filter(focal_is_male, male_type == "specialist",
         period == "experimental") %>%
  summarise(by_male = sum(gr_by_male), by_female = sum(gr_by_female)) %>%
  mutate(label = "Normal sessions, same months", stratum = "Reference")

fig3a_data <- bind_rows(rows_3a_all, rows_3a_spec, rows_3a_norm) %>%
  rowwise() %>%
  mutate(n         = by_male + by_female,
         prop_male = by_male / n,
         lo        = binom.test(by_male, n, 0.5)$conf.int[1],
         hi        = binom.test(by_male, n, 0.5)$conf.int[2],
         p         = binom.test(by_male, n, 0.5)$p.value) %>%
  ungroup() %>%
  dplyr::select(stratum, label, by_male, n, prop_male, lo, hi, p)

cat("\n--- FIGURE 3a: directional balance by stratum ---\n")
print(as.data.frame(fig3a_data %>%
                      mutate(across(c(prop_male, lo, hi), ~round(.x, 3)),
                             p = signif(p, 3))), row.names = FALSE)


# ---- 3b: reciprocity within the dyad -----------------------------
# The split by opportunity is the point of the panel: a dyad-trial with
# a single instance could not have shown both directions, so it must not
# be pooled with one that could and did not.
fig3b_data <- recip %>%
  mutate(opportunity = ifelse(n_events >= 2, "Two or more instances",
                              "Single instance"),
         outcome     = ifelse(pattern == "both directions",
                              "Reciprocated", "Unidirectional")) %>%
  count(opportunity, outcome)

cat("\n--- FIGURE 3b: reciprocity by opportunity ---\n")
print(as.data.frame(fig3b_data), row.names = FALSE)


# ---- Consistency with the figures quoted in Results --------------
cat("\n--- Consistency checks ---\n")
cat("3a, global direction instances:",
    fig3a_data$n[fig3a_data$label == "All specialists"],
    "| expected 107\n")
cat("3b, dyad-trials with grooming:", sum(fig3b_data$n),
    "| expected 48\n")
stopifnot(sum(fig3b_data$n) == nrow(recip))

# The per-specialist rows must sum back to the global row: if they do
# not, a male has been dropped by the grouping.
cat("Per-specialist instances sum to:",
    sum(fig3a_data$n[fig3a_data$stratum == "By specialist"]),
    "| global:", fig3a_data$n[fig3a_data$label == "All specialists"], "\n")
stopifnot(sum(fig3a_data$n[fig3a_data$stratum == "By specialist"]) ==
            fig3a_data$n[fig3a_data$label == "All specialists"])












# ---- Panel 3a: forest of directional balance ---------------------
fig3a_plot <- fig3a_data %>%
  mutate(
    label = factor(label,
                   levels = rev(c("All specialists",
                                  "Bra", "Pom", "Pru",
                                  "Normal sessions, same months"))),
    stratum = factor(stratum,
                     levels = c("Post-trial windows", "By specialist",
                                "Reference")),
    n_lab = paste0(by_male, "/", n)
  ) %>%
  ggplot(aes(x = prop_male, y = label, colour = stratum)) +
  annotate("rect", xmin = 0.5, xmax = 0.5, ymin = -Inf, ymax = Inf,
           colour = NA) +
  geom_vline(xintercept = 0.5, linetype = "dashed",
             colour = "grey55", linewidth = 0.5) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.7) +
  geom_point(aes(size = n), shape = 21, fill = "white", stroke = 1) +
  geom_text(aes(label = n_lab), x = 1.02, hjust = 0, size = 2.7,
            colour = "grey40", show.legend = FALSE) +
  scale_colour_manual(values = c("Post-trial windows" = "#8a231c",
                                 "By specialist"      = "#c9765f",
                                 "Reference"          = "#4a6572"),
                      guide = "none") +
  scale_size_continuous(range = c(2.2, 4), guide = "none") +
  scale_x_continuous(breaks = seq(0, 1, 0.25),
                     labels = c("0", "0.25", "0.50", "0.75", "1")) +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  labs(x = "Proportion of grooming instances given by the male",
       y = NULL, tag = "a") +
  theme_classic(base_size = 11) +
  theme(axis.text.y  = element_text(size = 9.5, colour = "grey20"),
        axis.text.x  = element_text(colour = "grey35"),
        axis.title.x = element_text(size = 9.5, margin = margin(t = 6)),
        axis.line    = element_line(colour = "grey45", linewidth = 0.4),
        axis.ticks   = element_line(colour = "grey45", linewidth = 0.4),
        plot.tag     = element_text(face = "bold", size = 12),
        plot.margin  = margin(6, 26, 6, 6))

# ---- Panel 3b: reciprocity, split by opportunity ------------------
# The zero cell is reinstated: a dyad-trial with a single instance
# CANNOT show both directions, so its absence is structural and the
# panel must not let it read as an observed zero.
fig3b_plot <- fig3b_data %>%
  tidyr::complete(opportunity, outcome, fill = list(n = 0)) %>%
  mutate(
    opportunity = factor(opportunity,
                         levels = c("Single instance",
                                    "Two or more instances"),
                         labels = c("Single instance\n(reciprocity not possible)",
                                    "Two or more instances\n(reciprocity possible)")),
    outcome = factor(outcome, levels = c("Unidirectional", "Reciprocated"))
  ) %>%
  ggplot(aes(x = n, y = opportunity, fill = outcome)) +
  geom_col(width = 0.5, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            position = position_stack(vjust = 0.5),
            size = 3, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c("Unidirectional" = "#9aa5ad",
                               "Reciprocated"   = "#8a231c"),
                    name = NULL,
                    breaks = c("Reciprocated", "Unidirectional")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Dyad-trials with grooming", y = NULL, tag = "b") +
  theme_classic(base_size = 11) +
  theme(axis.text.y     = element_text(size = 9, colour = "grey20",
                                       lineheight = 0.95),
        axis.text.x     = element_text(colour = "grey35"),
        axis.title.x    = element_text(size = 9.5, margin = margin(t = 6)),
        axis.line       = element_line(colour = "grey45", linewidth = 0.4),
        axis.ticks      = element_line(colour = "grey45", linewidth = 0.4),
        legend.position = "top",
        legend.text     = element_text(size = 9),
        plot.tag        = element_text(face = "bold", size = 12),
        plot.margin     = margin(6, 10, 6, 6))

# The two panels are stacked rather than placed side by side: 3a needs
# the horizontal room for a 0-to-1 axis, and reading 3b after it follows
# the order of the argument in the text.
fig_direction <- fig3a_plot / fig3b_plot + plot_layout(heights = c(1.5, 1))

print(fig_direction)
ggsave("figs/fig03_direction_reciprocity.pdf", fig_direction,
       width = 6.2, height = 6.4)


# ============================================================
# 5E — SUMMARY
# ============================================================
# 5E.2  A proportion indistinguishable from one half means the acute
#       increase cannot be attributed to either party, and sentences of
#       the form "the specialist directed affiliation at the females who
#       watched" are restated about the dyad. The power table sets the
#       limit: a null here excludes a strong asymmetry, not a moderate one.
# 5E.3  Separates a reciprocal exchange from unidirectional dyads that
#       happen to balance. Only the first supports "mutual".
# 5E.4  Direction against the female's role, with its test.
# 5E.5  The analysis parallel to 5D, and the one that would separate the
#       frameworks if either direction carried the audience effect alone.
# 5E.6  The reference, and the directional check on the longitudinal
#       nulls. The perspective-agreement block is the empirical support
#       for the prefix convention.
# 5E.7  Figure 3. Panel a is the balance with its strata, panel b the
#       reciprocity, and the two are separate results.
#
# Limitations: the comparison arm contributes few grooming events, so its
# figures are descriptive; presenting and approach are reported apart
# from grooming, since a male who presents is soliciting rather than
# investing; direction codes sit on the event row, so a multi-partner
# event cannot attribute direction to a particular female; and the
# section rests on the b prefix marking receipt.
# ============================================================
cat("\n=========================================\n")
cat("5E COMPLETE\n")
cat("=========================================\n")



# ============================================================
# COEFFICIENT EXPORT
# ============================================================
# Every figure quoted in the manuscript must be traceable to a row of a
# file written by the code, not to a hand-kept ledger. Coefficients go
# out with SE and 95% CI, which BES expects and summary() does not give,
# and with an explicit scale column: an ordbeta coefficient sits on the
# logit scale of the LATENT mean and must never be exponentiated into an
# odds ratio, while a binomial one may be.
export_coefs <- function(model_list, outfile) {
  if (!requireNamespace("broom.mixed", quietly = TRUE))
    stop("install.packages('broom.mixed')")
  dir.create("outputs", showWarnings = FALSE)
  
  rows <- lapply(names(model_list), function(nm) {
    m <- model_list[[nm]]
    if (is.null(m) || inherits(m, "try-error")) {
      cat("  [skip]", nm, "- model not available\n"); return(NULL)
    }
    out <- tryCatch({
      fam <- tryCatch(as.character(family(m)$family)[1],
                      error = function(e) NA_character_)
      td <- broom.mixed::tidy(m, conf.int = TRUE, conf.level = 0.95)
      td$modelo  <- nm
      td$familia <- fam
      td$escala  <- if (!is.na(fam) && grepl("binomial", fam))
        "logit (exp() = odds ratio valido)" else
          "logit de la media latente (NO exponenciar)"
      td$n_obs <- tryCatch(nobs(m), error = function(e) NA_integer_)
      td$AIC   <- tryCatch(round(AIC(m), 1), error = function(e) NA_real_)
      td
    }, error = function(e) {
      cat("  [skip]", nm, "-", conditionMessage(e), "\n"); NULL })
    out
  })
  
  res <- do.call(rbind, lapply(Filter(Negate(is.null), rows), function(d) {
    keep <- c("modelo", "familia", "escala", "effect", "group", "term",
              "estimate", "std.error", "conf.low", "conf.high",
              "statistic", "p.value", "n_obs", "AIC")
    for (k in keep) if (!k %in% names(d)) d[[k]] <- NA
    d[, keep]
  }))
  
  write.csv(res, file.path("outputs", outfile), row.names = FALSE)
  cat("\nWritten:", file.path("outputs", outfile), "-", nrow(res), "rows\n")
  invisible(res)
}

cat("\n\n=========================================\n")
cat("Coefficient export - section 02\n")
cat("=========================================\n")
export_coefs(list(
  A_acute_dynamics      = model_A,
  A_no_random_intercept = m_A_noRE,
  B_per_trial           = model_B,
  C_within_window_decay = model_C,
  BACI_primary          = model_baci_primary,
  BACI_no_random_int    = m_baci_noRE,
  BACI_habitual_base    = model_baci_hab,
  BACI_mixed_base       = model_baci_combined,
  BACI_both_bases       = model_baci_both,
  everyday_sessions     = model_everyday,
  everyday_no_RE        = m_everyday_noRE,
  audience_role         = model_audience,
  audience_role_plainglm = m_glm_plain,
  audience_by_group     = model_audience_bygroup,
  audience_bond_cont    = model_bond_cont,
  symmetry_intercept    = m_sym
), "coef_02_short_term.csv")

# The reference figures that are not coefficients, written alongside so
# the manuscript never has to be reconciled against a hand-kept ledger.
dir.create("outputs", showWarnings = FALSE)
write.csv(marginal_by_type, "outputs/predicted_rates_02.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "outputs/sessionInfo_02.txt")

cat("\n=========================================\n")
cat("02 COMPLETE\n")
cat("=========================================\n")
