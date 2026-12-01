# ============================================================
# TFM — FOOD PROVISIONING & REPUTATION IN VERVET MONKEYS
# 00 — SETUP, DATA LOADING, CLEANING & PREPARATION
# Author: Antonio Martinez
# ============================================================
# Contains:
#   Section 1 — Setup: libraries, working dir, constants, helpers
#   Section 2 — Data loading: focals, agonistic, scans, food form, life history
#   Section 3 — Cleaning & preparation:
#                3A network members, 3B sessions, 3C agonistic + monthly Elo,
#                3D scans (proximity, monthly rates), 3E food form, 3F sanity.
#
# Inputs (Excel files in working dir):
#   focalsfinalboss.xlsx, agonistic_combined.xlsx, Scan_clean.xlsx,
#   FoodForm3.xlsx, life_history.xlsx
#
# Outputs:
#   rds/state_after_00.RData  (full environment snapshot)
#
# This script must be run BEFORE any of:
#   01_variability.R, 02_short_term.R, 03_long_term.R,
#   04_dominance_elo.R, 05_sri_spatial.R, 06_robustness.R
# ============================================================
getwd()
rm(list = ls())

# ============================================================
# SECTION 1 — SETUP
# ============================================================

# ------------------------------------------------------------
# 1A — Libraries
# ------------------------------------------------------------
# SINGLE DECLARATION POINT. Every package used anywhere in scripts 00 to
# 06 is listed here and nowhere else, so the dependency set of the
# analysis is one object rather than a search across seven files. The
# downstream scripts attach nothing; they carry a guard that re-attaches
# from this vector if the session has the data but not the namespaces,
# which is what happens when the .RData snapshot is loaded on its own.
TFM_PACKAGES <- c(
  # Data import and manipulation
  "readxl", "writexl", "dplyr", "tidyr", "purrr", "stringr", "lubridate",
  # Modelling
  "glmmTMB",      # ordered beta and binomial mixed models
  "emmeans",      # marginal means and contrasts
  "arm",          # bayesglm, for the separation-prone audience models
  "performance",  # collinearity checks
  "DHARMa",       # simulated residual diagnostics (see the 1E helpers)
  "broom.mixed",  # tidy() with confidence intervals, for the CSV export
  # Classical tests retained from earlier sections
  "coin",         # stratified Wilcoxon
  "dunn.test",    # post-hoc Kruskal-Wallis
  "Kendall",      # Mann-Kendall
  "EloRating",    # Elo ratings for the dominance sections
  # Figures
  "ggplot2", "scales",
  "ggbeeswarm",   # density-aware point spread; Figure 1 needs the zeros
                  # to be countable rather than overplotted
  "patchwork"     # panel assembly for Figure 3
)

missing_pkgs <- TFM_PACKAGES[
  !vapply(TFM_PACKAGES, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0)
  stop("Missing packages: install.packages(c(\"",
       paste(missing_pkgs, collapse = "\", \""), "\"))")

invisible(lapply(TFM_PACKAGES, library, character.only = TRUE))

# Force select from dplyr (avoids the conflict with MASS, attached by arm)
select <- dplyr::select

# ------------------------------------------------------------
# 1A.1 — Reproducibility
# ------------------------------------------------------------
# Two levels, because they answer different questions.
#
# The session seed below makes a full sequential run 00 -> 06 reproduce
# end to end. It is NOT sufficient on its own: it only holds if every
# script runs in order in one session, and running 02 again, or running
# a block by hand, moves the RNG state and changes any figure that
# depends on it.
#
# The simulation blocks therefore carry their own local seed, set
# immediately before each simulate() call, so that the marginal means
# quoted in Results reproduce however the script is invoked. The DHARMa
# helper in 1E does the same for its residual simulations.
set.seed(1)

# Constants for the simulation blocks in 02. Declared here so that the
# figure and the Methods statement cannot drift apart.
SIM_SEED <- 20260817
SIM_N    <- 2000
# ------------------------------------------------------------
# 1B — Working directory
# ------------------------------------------------------------
# Run from the folder that contains the five input files (not included:
# the field data belong to the Inkawu Vervet Project). For example:
# setwd("path/to/data")

# Check files
expect_files <- c(
  "focalsfinalboss.xlsx",
  "agonistic_combined.xlsx",
  "Scan_clean.xlsx",
  "FoodForm3.xlsx",
  "life_history.xlsx"
)

cat("=== Available files ===\n")
for (f in expect_files) {
  file.present <- file.exists(f)
  cat(f, "→", ifelse(file.present, "Found", "Not found"), "\n")
}

# ------------------------------------------------------------
# 1C — Individuals of interest and start of the experimental period for dowstream filtering
# ------------------------------------------------------------
# Study groups
groups <- c("Baie Dankie", "Kubu", "Noha")

#Males
# Specialist males
specialists <- c("Pru", "Pom", "Bra")

# Comparison males
comparison_males <- c(
  "Dri", "Tow", "Gha", "Dix",  # Baie Dankie
  "Lus",                       # Noha
  "Tev", "Win", "Coy"          # Kubu
)

# Adult males of interest. IMPORTANT NOTE: this manual list is cross-checked
# against life_history in Sec 3A, but it doesn't overwrite it.
manual_males <- c(specialists, comparison_males)

# --- Females ---
# Reproductively relevant females per group. This list is the single source:
# the flat `females` vector is derived from it, to avoid desynchronization.
#
# Inclusion criterion: females that are adult OR that reach reproductive
# maturity within the study period (old enough to conceive during
# the year after).Ages are verified empirically against EXP_START in Sec 3G; see the threshold-sensitivity table there.
females_per_group <- list(
  "Baie Dankie" = c("Aapi","Obse","Piep","Reen","Sirk",
                    "Rivi","Sitr","Olyf","Oase","Rooi","Pikk"),
  "Kubu"        = c("Aare","Aara","Yamu","Yara","Yelo",
                    "Moes","Yubb","Yodo","Yuba","Yaki","Alab","Yent"),
  "Noha"        = c("Gree","Gris","Xala","Xinp","Xeni",
                    "Palm","Udup","Griv","Gale","Prim",
                    "Riva","Grim","Xati","Prag")
)

# Flat vector derived from the per-group list (do not edit directly).
females <- unlist(females_per_group, use.names = FALSE)
#Start of the experimental period
EXP_START <- as.Date("2025-09-01")
#End of expeimental period
EXP_END <- as.Date("2025-11-13")

# Consistency checks. 
stopifnot(
  !any(duplicated(females)),                               # no female in two groups
  length(intersect(specialists, comparison_males)) == 0,   # no male in both roles
  all(names(females_per_group) %in% groups)                # group labels match
)

# ------------------------------------------------------------
# 1D — Auxiliary functions
# ------------------------------------------------------------
# Winner-loser assignment for agonistic interactions.
# Based on Create_WinnerLoser.R by Josefien Tankink, adapted for the
# IVP ethogram and the coding variants present in agonistic_combined.xlsx.
#
# The factory returns the decision function by default. Called with
# return_tools = TRUE it instead returns a list exposing tokenise(),
# the token map and the category sets, so the tokenisation can be
# audited without re-implementing it.

decide_win_factory <- function(return_tools = FALSE) {
  
  # --------------------------------------------------------
  # Behaviour category sets (ethogram codes only)
  # --------------------------------------------------------
  
  # Retreat / submission — losing the interaction.
  retreat <- c("fl","rt","av","ja","cr","ss","gu","re")
  # 're' is not in the current ethogram; it appears in 60 agonistic
  # records (5 within the male-male set) and is treated as retreat.
  
  # Aggression intensity, descending. First non-tied count decides.
  cat3 <- c("bi","gb","hi","fi","hh","so","fm")   # severe
  cat2 <- c("ch")                                  # chase
  cat1 <- c("ac","ag","at","dp","tp","st","su",
            "fh","sf","hb","bd")                   # mild threat
  
  
  # Codes that are present in the data but intentionally NOT scored
  # (spatial, vocal or affiliative — not dominance signals). Listed
  # explicitly so that a genuinely unknown code can be told apart from
  # one we deliberately exclude.
  non_agonistic <- c(
    "wb","wb0","wb1","wb2","wb3","wb4","wb5","wb10",          # walk-by (spatial)
    "ap","ap0","ap1","ap2","ap3","ap4","ap5",
    "ap10","ap15","ap20","ap30",                             # approach (spatial)
    "vo","vo2",                                              # vocalisation
    "ls",                                                    # lipsmack (affiliative, precedes grooming)
    "gr","sc","tc"                                           # groom, scratch, etc.
  )
  
  # --------------------------------------------------------
  # Token normalisation
  # --------------------------------------------------------
  # Maps documented data-specific variants to their canonical codes.
  # Tokens not listed here are kept as-is; if they are not canonical
  # they simply match no category and contribute 0 to all counts.
  
  # Distance modifiers: ap0-ap5 -> ap, ch2/ch5 -> ch, etc.
  # Distances >=10m are NOT mapped: they keep their own token, match
  # no category, and contribute nothing — effectively excluded from
  # dominance scoring. 'wb' variants are NOT mapped (walk-by, spatial).
  distance_map <- c(
    "ap0" = "ap", "ap1" = "ap", "ap2" = "ap",
    "ap3" = "ap", "ap4" = "ap", "ap5" = "ap",
    "ch2" = "ch", "ch5" = "ch",
    "hb1" = "hb",
    "vo2" = "vo"
  )
  
  # A-prefixed: map to base code. The 'a' marks an attempted action;
  # the underlying behaviour is the same as the base code.
  active_map <- c(
    "ahi" = "hi", "art" = "rt", "aih" = "ih", "amc" = "mc",
    "agb" = "gb", "abi" = "bi", "asf" = "sf", "atp" = "tp",
    "apl" = "pl", "arb" = "rb", "ato" = "to", "ahh" = "hh",
    "aii" = "ii", "afm" = "fm", "aat" = "at", "agr" = "gr",
    "aca" = "ca", "ahg" = "hg", "aap" = "ap", "amu" = "mu",
    "asg" = "sg", "ale" = "le"
  )
  
  # Combined normalisation map
  token_map <- c(distance_map, active_map)
  
  # --------------------------------------------------------
  # Tokenise and normalise a behaviour sequence
  # --------------------------------------------------------
  # Splits on dots and spaces, lower-cases, drops empties, applies map.
  tokenise <- function(s) {
    if (is.null(s) || length(s) == 0) return(character(0))
    raw <- s %>%
      paste(collapse = " ") %>%
      tolower() %>%
      strsplit("[\\. ]+") %>%
      unlist()
    raw <- raw[raw != "" & !is.na(raw)]
    ifelse(raw %in% names(token_map), token_map[raw], raw)
  }
  
  # --------------------------------------------------------
  # Count category matches via strict token equality
  # --------------------------------------------------------
  count_set <- function(s, codes) {
    sum(tokenise(s) %in% codes)
  }
  
  # --------------------------------------------------------
  # Decision function
  # --------------------------------------------------------
  # Hierarchical logic:
  #   1. More retreats -> loses
  #   2. More cat3     -> wins (severe aggression)
  #   3. More cat2     -> wins (chase)
  #   4. More cat1     -> wins (mild threat)
  #   5. All tied      -> 0L (unresolved)
  # Returns 1L (Indiv1 wins), 2L (Indiv2 wins), or 0L.
  decide_fn <- function(beh1, beh2) {
    r1 <- count_set(beh1, retreat)
    r2 <- count_set(beh2, retreat)
    if (r1 > r2) return(2L)
    if (r2 > r1) return(1L)
    
    for (cats in list(cat3, cat2, cat1)) {
      c1 <- count_set(beh1, cats)
      c2 <- count_set(beh2, cats)
      if (c1 > c2) return(1L)
      if (c2 > c1) return(2L)
    }
    return(0L)
  }
  
  if (return_tools) {
    return(list(
      decide        = decide_fn,
      tokenise      = tokenise,
      token_map     = token_map,
      sets          = list(retreat = retreat, cat3 = cat3, cat2 = cat2, cat1 = cat1),
      non_agonistic = non_agonistic
    ))
  }
  decide_fn
}

decide_win <- decide_win_factory()                     # normal use
.dw_tools  <- decide_win_factory(return_tools = TRUE)  # for auditing


# ------------------------------------------------------------
# Monthly Elo rating — 4-month sliding window
# ------------------------------------------------------------
# Based on Monthly_elo.R by Josefien Tankink. No presence files used.
#
# calculate_monthly_elo(winner_loser_df, group, target_month)
#
# Computes Elo ratings for one group at a target month, over a window
# spanning the 3 calendar months preceding target_month through the end
# of target_month (4 months total). Adjacent monthly windows overlap by
# 3 months, smoothing the temporal trajectory.
#
# Arguments
#   winner_loser_df : data.frame with Date (Date), Group (chr),
#                     winner (chr), loser (chr). One resolved
#                     agonistic interaction per row.
#   group           : character. Target group.
#   target_month    : Date. First day of the target month.
#
# Returns a data.frame with one row per individual present in the window:
#   Group, year_month, ID,
#   elo            : raw Elo rating (started at 1000)
#   elo_std        : standardised Elo rating in [0, 1], rescaled WITHIN
#                    the window's individuals — NOT comparable across
#                    windows with different n_individuals (see 04/06).
#   n_interactions : resolved interactions in the window
#   n_individuals  : individuals rated in the window (the elo_std scale)
#
# Returns NULL if fewer than 5 interactions are available, or if
# elo.seq() / extract_elo() error.
#
# Notes
#   - runcheck = FALSE: no presence files. Two comparison males
#     immigrated shortly before the experimental period (Gha Jun-2025,
#     Coy Jul-2025); their pre-immigration windows contain no
#     interactions, so this does not affect within-window scoring.
#   - k = 100 (EloRating default), stated explicitly for reproducibility.
# ------------------------------------------------------------
calculate_monthly_elo <- function(winner_loser_df, group, target_month) {
  
  dat <- winner_loser_df %>%
    filter(
      Group == group,
      Date  >= target_month %m-% months(3),
      Date  <  target_month %m+% months(1)
    ) %>%
    dplyr::select(Date, winner, loser) %>%
    arrange(Date)
  
  if (nrow(dat) < 5) return(NULL)
  
  elo_result <- tryCatch(
    elo.seq(winner = dat$winner, loser = dat$loser,
            Date = dat$Date, k = 100, runcheck = FALSE),
    error = function(e) NULL
  )
  if (is.null(elo_result)) return(NULL)
  
  last_date <- max(dat$Date)
  
  ratings <- tryCatch(
    extract_elo(elo_result, extractdate = last_date, standardize = FALSE),
    error = function(e) NULL
  )
  ratings_std <- tryCatch(
    extract_elo(elo_result, extractdate = last_date, standardize = TRUE),
    error = function(e) NULL
  )
  if (is.null(ratings) || is.null(ratings_std)) return(NULL)
  
  data.frame(
    Group          = group,
    year_month     = target_month,
    ID             = names(ratings),
    elo            = as.numeric(ratings),
    elo_std        = as.numeric(ratings_std),
    n_interactions = nrow(dat),
    n_individuals  = length(ratings)
  )
}

# ------------------------------------------------------------
# 1E — Experimental tags
# ------------------------------------------------------------
#
# Experimental window tags
#   exp_starts : opening tags marking the beginning of each window
#   exp_ends   : closing tags (same as starts + "E" suffix)
#
#   Vectors are aligned by position: exp_starts[i] pairs with exp_ends[i].
#   Modify at the same time when editing.
#
#   Window types:
#     PRE0          : baseline window before the experiment
#     POS1 - POS6   : post-experiment windows (track effect of experiment on the specialist)
#     CONT1 - CONT3 : control windows (simultaneous focal of another male of the group)
# ------------------------------------------------------------
exp_starts <- c("PRE0",  "POS1",  "POS2",  "POS3",
                "POS4",  "POS5",  "POS6",
                "CONT1", "CONT2", "CONT3")

exp_ends   <- c("PRE0E",  "POS1E",  "POS2E",  "POS3E",
                "POS4E",  "POS5E",  "POS6E",
                "CONT1E", "CONT2E", "CONT3E")

# Guard: the two vectors are matched BY POSITION, so a tag added to one
# and not the other would silently shift every subsequent pair.
stopifnot(
  length(exp_starts) == length(exp_ends),
  all(exp_ends == paste0(exp_starts, "E"))
)

# Months of interest for Elo calculation.
elo_months <- seq(as.Date("2024-10-01"), as.Date("2026-02-01"), by = "month")


# ------------------------------------------------------------
# 1F — Model validation helpers
# ------------------------------------------------------------
# Two functions used at the end of every GLMM in the pipeline:
#
#   null_models_drop_one(model)
#     Refits the model dropping ONE random effect at a time.
#     Reports AIC, delta-AIC and likelihood-ratio test (LRT) p-value
#     for each drop, telling us whether each RE earns its place.
#
#   dharma_diagnostics(model, plot = TRUE, seed = 1)
#     Runs the four canonical DHARMa tests (uniformity, dispersion,
#     outliers, zero-inflation) on simulated residuals. Uses a fixed
#     seed so reported p-values are reproducible. Outputs a compact
#     table with verdicts and optionally the QQ + residuals plot.
#
# Designed to be called identically at the end of any glmmTMB fit
# in the script, so model validation is uniform across sections.
# ------------------------------------------------------------

null_models_drop_one <- function(model) {
  # Returns an AIC / LRT comparison of:
  #   - the full model
  #   - each drop-one variant (each RE removed in turn)
  #   - the no-RE variant (only when the full model has >= 2 REs;
  #     with a single RE the drop-one row is already that comparison)
  #
  if (!inherits(model, "glmmTMB")) {
    stop("null_models_drop_one() currently requires a glmmTMB model.")
  }
  re_names <- names(glmmTMB::VarCorr(model)$cond)
  if (length(re_names) == 0) {
    cat("[i] Model has no random effects to drop.\n")
    return(invisible(NULL))
  }
  
  cat("\n=== Null models: drop-one RE comparison ===\n")
  cat("Full model REs:", paste(re_names, collapse = ", "), "\n\n")
  
  full_aic <- AIC(model)
  
  results <- data.frame(
    model        = "Full model",
    REs_kept     = paste(re_names, collapse = " + "),
    AIC          = round(full_aic, 1),
    delta_AIC    = 0,
    LRT_p        = NA_real_,
    stringsAsFactors = FALSE
  )
  
  # --- Drop-one comparisons ---
  for (re in re_names) {
    drop_term <- paste0("(1 | ", re, ")")
    reduced <- tryCatch(
      update(model, as.formula(paste(". ~ . -", drop_term))),
      error = function(e) {
        cat("[!] Failed to drop (1|", re, "):", conditionMessage(e), "\n", sep = "")
        NULL
      }
    )
    if (is.null(reduced)) next
    aic_r <- AIC(reduced)
    p_lrt <- anova(reduced, model)$`Pr(>Chisq)`[2]
    results <- rbind(results, data.frame(
      model        = paste0("- (1|", re, ")"),
      REs_kept     = paste(setdiff(re_names, re), collapse = " + "),
      AIC          = round(aic_r, 1),
      delta_AIC    = round(aic_r - full_aic, 1),
      LRT_p        = signif(p_lrt, 3),
      stringsAsFactors = FALSE
    ))
  }
  
  # --- No-REs comparison (only meaningful with >= 2 REs) ---
  if (length(re_names) >= 2) {
    drop_all_terms <- paste(paste0("- (1 | ", re_names, ")"), collapse = " ")
    no_re <- tryCatch(
      update(model, as.formula(paste(". ~ .", drop_all_terms))),
      error = function(e) {
        cat("[!] Failed to fit no-REs model:", conditionMessage(e), "\n")
        NULL
      }
    )
    if (!is.null(no_re)) {
      aic_n <- AIC(no_re)
      p_lrt_n <- anova(no_re, model)$`Pr(>Chisq)`[2]
      results <- rbind(results, data.frame(
        model        = "No REs (all dropped)",
        REs_kept     = "(none)",
        AIC          = round(aic_n, 1),
        delta_AIC    = round(aic_n - full_aic, 1),
        LRT_p        = signif(p_lrt_n, 3),
        stringsAsFactors = FALSE
      ))
    }
  }
  
  cat("--- Comparison ---\n")
  print(results, row.names = FALSE)
  cat("\nReading guide (delta_AIC = AIC of reduced model minus full model):\n")
  cat("  delta_AIC > 2   : dropping this RE worsens fit by >2 → the RE earns its place\n")
  cat("  delta_AIC > 10  : dropping this RE worsens fit badly → the RE is essential\n")
  cat("  LRT_p   < 0.05  : the drop is significantly worse than the full model\n")
  cat("  If delta_AIC <= 2 AND LRT_p >= 0.05 → the RE can safely be dropped.\n")
  if (length(re_names) >= 2) {
    cat("  The 'No REs' row tests the REs as a SET — relevant when\n")
    cat("  drop-one tests are inconclusive due to variance redistribution.\n")
  }
  
  invisible(results)
}


dharma_diagnostics <- function(model, plot = TRUE, n_sim = 1000, seed = 1) {
  # Standard DHARMa diagnostics for any GLMM (ordbeta / gaussian / etc.)
  # A fixed seed is used so the reported p-values are reproducible;
  # simulateResiduals() is stochastic and would otherwise vary run to run.
  if (!requireNamespace("DHARMa", quietly = TRUE)) {
    stop("Package 'DHARMa' required. Install with install.packages('DHARMa').")
  }
  
  cat("\n=== DHARMa diagnostics (seed =", seed, ") ===\n")
  set.seed(seed)
  sim_res <- DHARMa::simulateResiduals(model, n = n_sim, plot = FALSE)
  
  ks   <- DHARMa::testUniformity(sim_res, plot = FALSE)
  disp <- DHARMa::testDispersion(sim_res, plot = FALSE)
  out  <- DHARMa::testOutliers(sim_res, plot = FALSE, type = "bootstrap")
  zi   <- tryCatch(DHARMa::testZeroInflation(sim_res, plot = FALSE),
                   error = function(e) list(p.value = NA))
  
  verdict <- function(p, msg_ok, msg_bad) {
    if (is.na(p)) return("N/A")
    if (p < 0.05) return(msg_bad)
    return(msg_ok)
  }
  
  results <- data.frame(
    test = c("Uniformity (KS)", "Dispersion",
             "Outliers", "Zero-inflation"),
    p_value = signif(c(ks$p.value, disp$p.value,
                       out$p.value, zi$p.value), 4),
    verdict = c(
      verdict(ks$p.value,   "Residuals uniform — OK",
              "Residuals deviate from uniform — check fit"),
      verdict(disp$p.value, "Dispersion OK",
              paste0("Dispersion deviates (ratio=", round(disp$statistic, 2), ")")),
      verdict(out$p.value,  "Outliers OK",
              "More outliers than expected"),
      verdict(zi$p.value,   "Zero-inflation OK",
              "More zeros than expected by the model")
    ),
    stringsAsFactors = FALSE
  )
  print(results, row.names = FALSE)
  
  cat("\nReading guide:\n")
  cat("  All p > 0.05 -> model assumptions look fine.\n")
  cat("  Any p < 0.05 -> that aspect needs follow-up; inspect the\n")
  cat("                  diagnostic plot and the underlying data.\n")
  
  if (plot) {
    cat("\nGenerating DHARMa QQ + residuals-vs-predicted plots...\n")
    plot(sim_res)
  }
  
  invisible(sim_res)
}

cat("\n=== SETUP COMPLETE ===\n")
cat("Specialists:", paste(specialists, collapse = ", "), "\n")
cat("Comparison males:", paste(comparison_males, collapse = ", "), "\n")
cat("Groups:", paste(groups, collapse = ", "), "\n")
cat("Females:", length(females), "across",
    length(females_per_group), "groups (",
    paste(lengths(females_per_group), collapse = " / "), ")\n")
cat("Experiment start:", format(EXP_START), "\n")
cat("Experimental tags loaded:", length(exp_starts), "starts /",
    length(exp_ends), "ends\n")
cat("Elo months:", length(elo_months), "\n")
cat("Elo/winner-loser tools loaded:", !is.null(.dw_tools$decide), "\n")

# ============================================================
# SECTION 2 — DATA LOADING
# ============================================================

# ------------------------------------------------------------
# 2A — Focal data (focalsfinalboss.xlsx)
# ------------------------------------------------------------
# Main focal observation dataset (~136,148 rows). Each row is
# one behavioural event from one focal sample.
#
#   date     → Date (day only)
#   datetime → POSIXct UTC (full timestamp, needed to identify
#              experimental windows within the day)
#   group    → renamed to Group
# ------------------------------------------------------------
focal_raw <- read_xlsx("focalsfinalboss.xlsx", col_types = "text") %>%
  mutate(
    date     = as.Date(as.numeric(date), origin = "1899-12-30"),
    datetime = as.POSIXct(as.numeric(datetime) * 86400,
                          origin = "1899-12-30", tz = "UTC")
  ) %>%
  rename(Group = group) %>%
  filter(date >= as.Date("2024-10-01"))

cat("=== FOCAL DATA ===\n")
cat("Rows:", nrow(focal_raw), "\n")
cat("Columns:", ncol(focal_raw), "\n")
cat("Date range:",
    format(min(focal_raw$date, na.rm = TRUE)), "to",
    format(max(focal_raw$date, na.rm = TRUE)), "\n")
cat("Groups:\n")
print(table(focal_raw$Group))


# ------------------------------------------------------------
# 2B — Agonistic data (agonistic_combined.xlsx)
# ------------------------------------------------------------
# Combined adlib dataset from multiple source files with
# inconsistent column naming and date formats.
#
# Three normalisation steps:
#   1. Column names → lowercased, then mapped to canonical
#      CamelCase via col_dictionary. Unknown columns retain
#      their lowercase form.
#   2. Date column → parsed via case_when() with three
#      branches (slash format, dash format, Excel numeric).
#   3. datetime → reconstructed by pasting Date + Time.
#      Assumes Time is "HH:MM:SS".
# ------------------------------------------------------------

# Canonical column-name dictionary
col_dictionary <- c(
  "date"                 = "Date",
  "time"                 = "Time",
  "group"                = "Group",
  "data"                 = "Data",
  "context"              = "Context",
  "othercontext"         = "OtherContext",
  "idindividual1"        = "IDIndividual1",
  "behaviourindiv1"      = "BehaviourIndiv1",
  "idindividual2"        = "IDIndividual2",
  "behaviourindiv2"      = "BehaviourIndiv2",
  "redsup"               = "RedSup",
  "idredirection"        = "IDRedirection",
  "redirectionbehaviour" = "RedirectionBehaviour",
  "victimredresponse"    = "VictimRedResponse",
  "idsupporters"         = "IDSupporters",
  "supportersbehaviour"  = "SupportersBehaviour",
  "victimsupresponse"    = "VictimSupResponse",
  "remarks"              = "Remarks",
  "datainfo"             = "DataInfo",
  "deviceid"             = "DeviceId"
)

agonistic_raw <- read_xlsx("agonistic_combined.xlsx", col_types = "text")

# Normalise column names (lowercase first, then map via dictionary)
names(agonistic_raw) <- tolower(names(agonistic_raw))
names(agonistic_raw) <- ifelse(
  names(agonistic_raw) %in% names(col_dictionary),
  col_dictionary[names(agonistic_raw)],
  names(agonistic_raw)
)

# Convert dates (three possible formats) and build datetime
agonistic_raw <- agonistic_raw %>%
  mutate(
    # Date column arrives in three formats across source files.
    # NOTE: case_when() evaluates ALL branches for ALL rows before
    # selecting, so rows in slash/dash format also pass through
    # as.numeric() in the third branch and emit "NAs introduced by
    # coercion". Those NAs are discarded when the matching branch is
    # selected. Verified: 0 NAs in the parsed column BEFORE any
    # filtering (n = 10,759). The warning is expected and harmless.
    Date = case_when(
      grepl("/", Date) ~ as.Date(Date, format = "%Y/%m/%d"),
      grepl("-", Date) ~ as.Date(Date, format = "%Y-%m-%d"),
      TRUE             ~ as.Date(as.numeric(Date), origin = "1899-12-30")
    ),
    datetime = as.POSIXct(paste(Date, Time),
                          format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  ) %>%
  filter(Date >= as.Date("2024-10-01"))

# Sanity check: NAs after parsing
cat("\n=== AGONISTIC DATA ===\n")
cat("Rows:", nrow(agonistic_raw), "\n")
cat("NAs in Date:    ", sum(is.na(agonistic_raw$Date)), "\n")
cat("NAs in datetime:", sum(is.na(agonistic_raw$datetime)), "\n")
cat("Date range:",
    format(min(agonistic_raw$Date, na.rm = TRUE)), "to",
    format(max(agonistic_raw$Date, na.rm = TRUE)), "\n")
cat("Groups:\n")
print(table(agonistic_raw$Group))


# ------------------------------------------------------------
# 2C — Scan data (Scan_clean.xlsx)
# ------------------------------------------------------------
# Pre-cleaned instantaneous scan samples. Each row is one
# (focal individual, observed neighbour) pair within one scan.
#
#   scan_id  → sequential identifier per row (for grouping)
#   date     → Date (day only)
#   datetime → POSIXct UTC
#   group    → renamed to Group
# ------------------------------------------------------------
scan_raw <- read_xlsx("Scan_clean.xlsx", col_types = "text") %>%
  mutate(
    scan_id  = row_number(),
    date     = as.Date(as.numeric(date), origin = "1899-12-30"),
    datetime = as.POSIXct(as.numeric(datetime) * 86400,
                          origin = "1899-12-30", tz = "UTC")
  ) %>%
  rename(Group = group) %>%
  filter(date >= as.Date("2024-10-01"))

cat("\n=== SCAN DATA ===\n")
cat("Rows:", nrow(scan_raw), "\n")
cat("Date range:",
    format(min(scan_raw$date, na.rm = TRUE)), "to",
    format(max(scan_raw$date, na.rm = TRUE)), "\n")
cat("Groups:\n")
print(table(scan_raw$Group))

# ------------------------------------------------------------
# 2D — Food form data (FoodForm3.xlsx)
# ------------------------------------------------------------
# Records of food-provisioning experiments. One row per
# experimental event.
#
#   Date  → Date (day only)
# ------------------------------------------------------------
food_form <- read_xlsx("FoodForm3.xlsx", col_types = "text") %>%
  mutate(Date = as.Date(as.numeric(Date), origin = "1899-12-30")) %>%
  filter(Date >= as.Date("2025-09-03"))

cat("\n=== FOOD FORM DATA ===\n")
cat("Rows:", nrow(food_form), "\n")
cat("Columns:", ncol(food_form), "\n")
cat("Date range:",
    format(min(food_form$Date, na.rm = TRUE)), "to",
    format(max(food_form$Date, na.rm = TRUE)), "\n")
cat("Column names:\n")
print(names(food_form))


# ------------------------------------------------------------
# 2E — Life history (life_history.xlsx)
# ------------------------------------------------------------
# Biographical record for every individual in the colony: birth,
# maturation and last-seen dates, plus group membership. Not restricted
# to the study period. Group filtering is applied in 3A.
#
# Two properties of the source file require handling before use:
#   - Missing values are encoded as the literal strings "NA" and
#     "NULL". Read as text they are ordinary character values that
#     is.na() does not detect, so na_if() is applied to every
#     character column.
#   - The sheet's used range extends past the last real column,
#     producing unnamed columns that readxl names "...N". They are
#     dropped by name pattern rather than by emptiness, so that a
#     named but empty column would still be visible.
#
# Immigration dates are not parsed. The IVP record of arrival dates is
# irregular for resident males and enters no analysis; ImmigrationGp1
# is retained as a group label only.
#
# Group codes are two-letter (PresentGp, BirthGp, ImmigrationGp1).
# ------------------------------------------------------------
life_history <- read_xlsx("life_history.xlsx", col_types = "text") %>%
  dplyr::select(!matches("^\\.\\.\\.[0-9]+$")) %>%
  mutate(across(where(is.character), ~ na_if(na_if(.x, "NA"), "NULL"))) %>%
  mutate(
    DOB       = as.Date(DOB,       format = "%Y-%m-%d"),
    DateAdult = as.Date(DateAdult, format = "%Y-%m-%d"),
    LastSeen1 = as.Date(LastSeen1, format = "%Y-%m-%d")
  )

# Guard: sentinel strings must be absent from the group columns used in 3A.
stopifnot(!any(c(life_history$PresentGp,
                 life_history$BirthGp,
                 life_history$ImmigrationGp1) %in% c("NA", "NULL")))

cat("\n=== LIFE HISTORY ===\n")
cat("Rows:", nrow(life_history), " Columns:", ncol(life_history), "\n")
cat("PresentGp distribution:\n")
print(table(life_history$PresentGp, useNA = "ifany"))
cat("\nParsed dates (non-NA):\n")
cat("  DOB:       ", sum(!is.na(life_history$DOB)),       "\n")
cat("  DateAdult: ", sum(!is.na(life_history$DateAdult)), "\n")
cat("  LastSeen1: ", sum(!is.na(life_history$LastSeen1)), "\n")

# Joint coverage of the two membership fields. The residents carrying a
# LastSeen1 are the case handled by the two-branch rule in 3A.
cat("\nPresentGp x LastSeen1:\n")
print(table(PresentGp = ifelse(is.na(life_history$PresentGp), "absent", "present"),
            LastSeen1 = ifelse(is.na(life_history$LastSeen1), "absent", "present")))


# ============================================================
# SECTION 3 — CLEANING AND PREPARATION
# ============================================================
# Applies the methodological decisions to the loaded data: group and
# individual filtering, deduplication, session construction and
# validation, affiliative rates, agonistic resolution and monthly Elo,
# and scan proximity.
#
# 3A comes first because every later subsection filters on
# manual_males / females.
# ============================================================

# ------------------------------------------------------------
# 3A — Group membership and verification of individual lists
# ------------------------------------------------------------
# The manual lists of Section 1 (specialists, comparison_males,
# females) are the source of truth. life_history is used to verify
# them and to build full group membership for the network analyses.
#
# Membership is resolved temporally, not as a lookup of the current
# state: PresentGp records where an individual is now, so anyone who
# left the population after the study appears as NA despite having been
# a member throughout it. Individuals with no PresentGp are included
# only if they were still present at EXP_START, and are assigned to
# their last recorded group.
#
# LastSeen{N} is not a disappearance marker for resident individuals:
# for immigrant males it closes residency in an earlier group and may
# predate EXP_START. It is read only where PresentGp is absent.
#
# Immigration dates are not used as a filter. The IVP record of arrival
# dates is irregular for resident males, and the residency of the study
# males across the experimental window was established in the field
# rather than inferred from the record.
#
# The BB prefix does not identify all infants, since several
# individuals born during the study were sexed and carry no prefix, so
# age at EXP_START is used instead. Codes are not unique across groups,
# so a duplication guard is applied.
# ------------------------------------------------------------

grp_codes <- c("Baie Dankie" = "BD", "Kubu" = "KB", "Noha" = "NH")

# Minimum age (years at EXP_START) for network membership.
# Set at 1 year following the IVP convention: infants up to 1 year,
# juveniles from 1 year to adulthood (Borgeaud et al. 2016). Network
# studies at this site include juveniles alongside adults (Borgeaud
# et al. 2017; Vilette et al. 2022), so only infants are excluded.
#
# The IVP functional definition of adulthood (females: first
# parturition or age over four years; males: completion of natal
# dispersal) cannot serve as the membership filter, being recorded in
# DateAdult for only a minority of network members (reported below).
# It is used descriptively in 3G, where the individuals are known.
# This cutoff is a structural approximation, not a claim about
# adulthood.
NETWORK_MIN_AGE <- 1

# Excluded despite passing the structural filters. The is.na(DOB)
# allowance exists for immigrant males of known adult status; Yuna is a
# natal female born within the study period whose DOB is unrecorded.
network_exclusions <- c("Yuna")


# --- Temporal group membership ---
lh_membership <- life_history %>%
  mutate(
    study_group = case_when(
      !is.na(PresentGp)      ~ PresentGp,
      !is.na(ImmigrationGp1) ~ ImmigrationGp1,
      TRUE                   ~ BirthGp
    ),
    present_during_study = !is.na(PresentGp) |
      (!is.na(LastSeen1) & LastSeen1 >= EXP_START)
  )

# Individuals with neither membership field are dropped by the rule
# above; the count is reported so the exclusion is on record.
cat("\nDropped, no PresentGp and no LastSeen1:",
    sum(is.na(lh_membership$PresentGp) & is.na(lh_membership$LastSeen1)), "\n")


# --- Verification of the Section 1 lists ---
lh_in_study <- lh_membership %>%
  filter(study_group %in% grp_codes, present_during_study, !grepl("^BB", Code))

missing_males <- setdiff(
  manual_males,
  lh_in_study %>% filter(Sex == "M") %>% pull(Code)
)
if (length(missing_males) > 0) {
  print(lh_membership %>% filter(Code %in% missing_males) %>%
          dplyr::select(Code, Sex, PresentGp, study_group, LastSeen1))
  stop("Males in S1 absent from life_history membership: ",
       paste(missing_males, collapse = ", "))
}

# Females: warning only. A mismatch here indicates a life_history gap,
# not a design error, and is resolved case by case.
missing_females <- setdiff(
  females,
  lh_in_study %>% filter(Sex == "F") %>% pull(Code)
)
if (length(missing_females) > 0) {
  cat("\n!!! WARNING - females in S1 absent from life_history membership:\n   ",
      paste(missing_females, collapse = ", "), "\n\n")
  print(lh_membership %>% filter(Code %in% missing_females) %>%
          dplyr::select(Code, Sex, PresentGp, study_group, DOB, LastSeen1))
}


# --- Network membership (M + F, full group) ---
group_members_network <- lapply(grp_codes, function(code) {
  lh_in_study %>%
    filter(
      study_group == code,
      Sex %in% c("M", "F"),
      !Code %in% network_exclusions,
      is.na(DOB) | as.numeric(EXP_START - DOB) / 365.25 >= NETWORK_MIN_AGE
    ) %>%
    pull(Code)
})

network_all <- unlist(group_members_network, use.names = FALSE)

# Guards: codes are unique across groups (catches shared codes such as
# the two distinct infants recorded as "Riga"), and every individual of
# interest is retained.
stopifnot(
  !any(duplicated(network_all)),
  length(setdiff(manual_males, network_all)) == 0,
  length(setdiff(females,      network_all)) == 0
)


# --- Summary ---
cat("\n=== INDIVIDUAL LISTS ===\n")
cat("Males of interest (S1):  ", length(manual_males), "| all verified\n")
cat("Females of interest (S1):", length(females),
    "|", length(females) - length(missing_females), "verified\n")
cat("\nNetwork members per group (M+F, age >=", NETWORK_MIN_AGE,
    "y at EXP_START, present during the study):\n")
for (grp in names(group_members_network)) {
  cat("  ", grp, "(n =", length(group_members_network[[grp]]), "):",
      paste(group_members_network[[grp]], collapse = ", "), "\n")
}
cat("  Total:", length(network_all), "\n")

cat("\nNetwork composition by sex:\n")
print(lh_in_study %>% filter(Code %in% network_all) %>% count(study_group, Sex))

# Network members outside the Section 1 lists. Reported because the
# female study list covers nearly the whole female membership, which
# bears on how the sample is described in the Methods.
cat("\nNetwork members not in the Section 1 lists:\n")
print(as.data.frame(
  lh_in_study %>%
    filter(Code %in% setdiff(network_all, c(manual_males, females))) %>%
    dplyr::select(Code, Sex, study_group) %>%
    arrange(study_group, Sex, Code)),
  row.names = FALSE)

if (length(network_exclusions) > 0) {
  cat("\nExcluded from network membership:",
      paste(network_exclusions, collapse = ", "), "\n")
}

# Coverage of DateAdult among network members, by sex. Supports the
# statement above that the functional definition cannot be applied.
cat("\nDateAdult coverage among network members:\n")
print(lh_in_study %>%
        filter(Code %in% network_all) %>%
        count(Sex, has_DateAdult = !is.na(DateAdult)))

# Resident individuals whose LastSeen1 predates EXP_START. A single
# LastSeen cutoff applied to all individuals would have removed these,
# including two of the three specialists.
cat("\nResidents with LastSeen1 before EXP_START (retained by design):\n")
print(as.data.frame(
  lh_membership %>%
    filter(!is.na(PresentGp), !is.na(LastSeen1), LastSeen1 < EXP_START,
           Code %in% network_all) %>%
    dplyr::select(Code, Sex, PresentGp, LastSeen1)),
  row.names = FALSE)

# Individuals retained despite PresentGp = NA (left after EXP_START).
post_study_emigrants <- lh_in_study %>%
  filter(is.na(PresentGp), Code %in% network_all) %>%
  dplyr::select(Code, Sex, study_group, LastSeen1)
if (nrow(post_study_emigrants) > 0) {
  cat("\nRetained despite PresentGp = NA:\n")
  print(as.data.frame(post_study_emigrants), row.names = FALSE)
}

# ------------------------------------------------------------
# 3B — Focal data: deduplication, sessions, affiliative rate
# ------------------------------------------------------------

file <- focal_raw %>%
  filter(Group %in% groups)

n_before <- nrow(file)


# --- 3B.1 Remove duplicates between source files ---
# Two events from different source files within 2 seconds of each other
# are the same event logged twice. A row is dropped only if the gap to
# the previous row is at most 2 s, that row comes from a different
# source file, and a previous row exists.
file <- file %>%
  arrange(Group, indi1, observer1, date, datetime) %>%
  group_by(Group, indi1, observer1, date) %>%
  mutate(
    diff_prev   = as.numeric(difftime(datetime, lag(datetime), units = "secs")),
    source_prev = lag(source_file)
  ) %>%
  ungroup() %>%
  filter(!(!is.na(diff_prev) & diff_prev <= 2 & source_file != source_prev)) %>%
  dplyr::select(-diff_prev, -source_prev)

n_after <- nrow(file)
cat("\nRows before deduplication:", n_before, "\n")
cat("Duplicates removed:", n_before - n_after,
    sprintf("(%.2f%%)\n", 100 * (n_before - n_after) / n_before))


# --- 3B.2 Remove invalid rows ---
# Rows flagged for deletion and training focals recorded by IVP
# students. Events with no observer are kept, since the observer is not
# used as a variable; the count is reported for the Methods.
file <- file %>%
  filter(is.na(data_info) | data_info != "Delete") %>%
  filter(is.na(observer1) | observer1 != "Test") %>%
  filter(!is.na(indi1))

cat("\n=== FOCAL DATA AFTER CLEANING ===\n")
cat("Rows:", nrow(file), "\n")
cat("Events with NA observer retained:", sum(is.na(file$observer1)), "\n")


# --- 3B.3 Build session IDs ---
# A session opens on behaviour == "START" or when an experimental
# window opens. coalesce() prevents an NA behaviour from propagating
# through cumsum(), which would leave every later session of that
# individual and observer with session_id = NA.
file <- file %>%
  arrange(Group, indi1, observer1, datetime) %>%
  group_by(Group, indi1, observer1) %>%
  mutate(
    is_start   = coalesce(behaviour == "START", FALSE) |
      experimen_tag %in% exp_starts,
    session_id = cumsum(is_start)
  ) %>%
  ungroup()


# --- 3B.4 Classify session types ---
# any() tests each session for an opening tag of each kind; group_by
# propagates the label to every row of the session.
file <- file %>%
  group_by(Group, indi1, observer1, session_id) %>%
  mutate(
    session_type = case_when(
      any(experimen_tag %in% c("PRE0", exp_starts[grepl("POS", exp_starts)])) ~ "experimental",
      any(experimen_tag %in% exp_starts[grepl("CONT", exp_starts)])           ~ "control",
      TRUE                                                                    ~ "normal"
    )
  ) %>%
  ungroup()


# --- 3B.5 Validate sessions ---
# Normal sessions need a START or a STOP marker; experimental and
# control sessions need both an opening and a closing tag.
session_check <- file %>%
  group_by(Group, indi1, observer1, session_id, session_type) %>%
  summarise(
    has_start     = any(behaviour == "START", na.rm = TRUE),
    has_stop      = any(behaviour == "STOP",  na.rm = TRUE),
    has_exp_start = any(experimen_tag %in% exp_starts),
    has_exp_end   = any(experimen_tag %in% exp_ends),
    .groups = "drop"
  ) %>%
  mutate(
    valid = case_when(
      session_type == "normal" & (has_start | has_stop)                           ~ TRUE,
      session_type %in% c("experimental","control") & has_exp_start & has_exp_end ~ TRUE,
      TRUE ~ FALSE
    )
  )


# --- 3B.6 Session start/stop times and duration ---
# In the field protocol the START marker and the experimental opening
# tag are recorded in the same entry, so segmentation treats them as one
# boundary; the same holds for STOP and the closing tags. t_start and
# t_stop prefer the explicit markers and fall back to the session's
# first and last event.
#
# case_when() evaluates every branch before selecting, so branches that
# do not apply run min() or max() on empty subsets and emit "no
# non-missing arguments" warnings. Those values are discarded; the guard
# below confirms that no non-finite duration survives.
session_times <- file %>%
  group_by(Group, indi1, observer1, session_id, session_type) %>%
  summarise(
    t_start = case_when(
      any(behaviour == "START", na.rm = TRUE) ~
        min(datetime[behaviour == "START"], na.rm = TRUE),
      any(experimen_tag %in% exp_starts) ~
        min(datetime[experimen_tag %in% exp_starts], na.rm = TRUE),
      TRUE ~ min(datetime, na.rm = TRUE)
    ),
    t_stop = case_when(
      any(behaviour == "STOP", na.rm = TRUE) ~
        max(datetime[behaviour == "STOP"], na.rm = TRUE),
      any(experimen_tag %in% exp_ends) ~
        max(datetime[experimen_tag %in% exp_ends], na.rm = TRUE),
      TRUE ~ max(datetime, na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  mutate(duration_min = as.numeric(difftime(t_stop, t_start, units = "mins")))

stopifnot(all(is.finite(session_times$duration_min)))


# --- 3B.7 Remove aborted sessions, apply duration filter ---
# Valid sessions must last 15 to 25 minutes. A shorter session is an
# interrupted focal; a longer one has no STOP marker, so segmentation
# cannot close it and t_stop falls back to the last event before the
# next START, sometimes weeks later. Both tails are counted below and
# discarded rather than repaired.
bad_sessions <- file %>%
  filter(data_info == "Aborted") %>%
  dplyr::distinct(Group, indi1, observer1, session_id)

duration_pool <- session_times %>%
  left_join(
    session_check %>% dplyr::select(Group, indi1, observer1, session_id, valid),
    by = c("Group", "indi1", "observer1", "session_id")
  ) %>%
  anti_join(bad_sessions, by = c("Group", "indi1", "observer1", "session_id")) %>%
  filter(valid == TRUE, session_id > 0)

sessions_final <- duration_pool %>%
  filter(duration_min >= 15, duration_min <= 25)

# --- 3B.7b Experimental sessions excluded on field grounds ---
# BD 2025-10-14, POS4-POS5: a second provisioning was run in the
# afternoon (12:44 and 13:06, nearly two hours after POS3 closed) but the
# trial was aborted, only two of the three post-trial windows exist, and
# no food form was completed. The first trial of that day (09:42) is
# unaffected and is retained in full.
excluded_focal_windows <- tibble::tribble(
  ~Group,        ~date,                  ~experimen_tag,
  "Baie Dankie", as.Date("2025-10-14"),  "POS4",
  "Baie Dankie", as.Date("2025-10-14"),  "POS5"
)

excluded_sessions <- file %>%
  inner_join(excluded_focal_windows, by = c("Group", "date", "experimen_tag")) %>%
  dplyr::distinct(Group, indi1, observer1, session_id)

sessions_final <- sessions_final %>%
  anti_join(excluded_sessions, by = c("Group", "indi1", "observer1", "session_id"))

# Guard: the exclusion matches by group, date and tag, so a change
# upstream would silently return no rows and reinstate the sessions.
stopifnot(nrow(excluded_sessions) == 2)
# --- 3B.7c Interobserver-reliability duplicates ---
# Sessions recorded in parallel by two observers on the same focal
# individual on the same day. Nineteen pairs start within two minutes of
# each other and overlap almost entirely; these are interobserver-
# reliability tests under the IVP protocol. One further pair overlaps by
# 12.4 min. Retaining both members of a pair would double-count the same
# behaviour in the affiliative rate, so one session of each pair is
# dropped: the one with fewer recorded events, breaking ties on the
# later start time. A twenty-first pair overlaps by only 17 s, a
# boundary artefact between consecutive focals, and is retained.
IOR_MIN_OVERLAP <- 5   # minutes

# Event counts per session, used to decide which member of a pair to keep.
sess_n <- file %>%
  count(Group, indi1, observer1, session_id, name = "n_events")

# Self-join on group, individual and date; observer1.x < observer1.y
# keeps each pair once. Sessions overlap when each starts before the
# other ends.
overlap_pairs <- sessions_final %>%
  mutate(d = as.Date(t_start)) %>%
  inner_join(sessions_final %>% mutate(d = as.Date(t_start)),
             by = c("Group", "indi1", "d"), relationship = "many-to-many") %>%
  filter(observer1.x < observer1.y,
         t_start.x < t_stop.y, t_start.y < t_stop.x) %>%
  mutate(overlap_min = as.numeric(difftime(pmin(t_stop.x, t_stop.y),
                                           pmax(t_start.x, t_start.y),
                                           units = "mins"))) %>%
  left_join(sess_n, by = c("Group", "indi1",
                           "observer1.x" = "observer1",
                           "session_id.x" = "session_id")) %>%
  dplyr::rename(n_x = n_events) %>%
  left_join(sess_n, by = c("Group", "indi1",
                           "observer1.y" = "observer1",
                           "session_id.y" = "session_id")) %>%
  dplyr::rename(n_y = n_events)

ior_duplicates <- overlap_pairs %>%
  filter(overlap_min >= IOR_MIN_OVERLAP) %>%
  mutate(
    drop_obs = case_when(
      n_x < n_y             ~ observer1.x,
      n_y < n_x             ~ observer1.y,
      t_start.x > t_start.y ~ observer1.x,
      TRUE                  ~ observer1.y
    ),
    drop_sid = ifelse(drop_obs == observer1.x, session_id.x, session_id.y)
  ) %>%
  transmute(Group, indi1, observer1 = drop_obs, session_id = drop_sid) %>%
  distinct()

sessions_final <- sessions_final %>%
  anti_join(ior_duplicates, by = c("Group", "indi1", "observer1", "session_id"))

cat("\nOverlapping session pairs detected:", nrow(overlap_pairs), "\n")
cat("IOR duplicate sessions dropped:", nrow(ior_duplicates), "\n")
print(table(ior_duplicates$observer1))

# Guard: the detection depends on upstream segmentation, so a change
# there would silently alter the number of pairs found.
stopifnot(nrow(overlap_pairs) == 21, nrow(ior_duplicates) == 20)


cat("\n=== VALID SESSIONS ===\n")
cat("Experimental sessions excluded on field grounds:", nrow(excluded_sessions), "\n")
cat("Discarded on duration:",
    sum(duration_pool$duration_min < 15), "under 15 min,",
    sum(duration_pool$duration_min > 25), "over 25 min",
    sprintf("(of %d otherwise-valid sessions)\n", nrow(duration_pool)))
cat("Total valid sessions:", nrow(sessions_final), "\n")
print(table(sessions_final$session_type))


# --- 3B.8 Build analysis dataset ---
# inner_join keeps only events belonging to a valid session.
file_analysis <- file %>%
  dplyr::select(-session_type) %>%
  inner_join(
    sessions_final %>% dplyr::select(Group, indi1, observer1, session_id,
                                     session_type, t_start, t_stop, duration_min),
    by = c("Group", "indi1", "observer1", "session_id")
  )


# --- 3B.9 Event durations and affiliative rates ---
# An event lasts until the next event, capped at the time remaining to
# t_stop, since a behaviour cannot outlast its session. The cap handles
# orphan events recorded after a STOP without a new START. Negative and
# missing durations are set to zero.
file_analysis <- file_analysis %>%
  arrange(Group, indi1, observer1, session_id, datetime) %>%
  group_by(Group, indi1, observer1, session_id) %>%
  mutate(
    duration_event = pmin(
      as.numeric(difftime(lead(datetime), datetime, units = "secs")),
      as.numeric(difftime(t_stop, datetime, units = "secs")),
      na.rm = TRUE
    ),
    duration_event = ifelse(duration_event < 0 | is.na(duration_event), 0, duration_event)
  ) %>%
  ungroup()

# Affiliative time is the summed duration of events coded Affiliative;
# observation time is the session duration minus time out of sight
# (OOS). The OOS threshold of five minutes applies to normal sessions
# only: experimental and control sessions cannot be repeated and are
# retained regardless. Both counts are reported below, since OOS enters
# the denominator of the rate.
session_rates <- file_analysis %>%
  group_by(Group, indi1, observer1, session_id, session_type) %>%
  summarise(
    time_zone    = first(time_zone),
    duration_min = first(duration_min),
    date         = as.Date(first(datetime)),
    aff_time     = sum(duration_event[behaviour == "Affiliative"], na.rm = TRUE),
    oos_time     = sum(duration_event[behaviour == "OOS"],         na.rm = TRUE),
    obs_time     = (first(duration_min) * 60) - oos_time,
    .groups      = "drop"
  ) %>%
  filter(oos_time <= 300 | session_type %in% c("experimental", "control"))

cat("\nDropped, OOS over 5 min (normal sessions):",
    nrow(sessions_final) - nrow(session_rates), "\n")
cat("Experimental/control sessions retained despite OOS over 5 min:",
    sum(session_rates$oos_time > 300), "\n")

# Guard: a non-positive observation time would give an infinite rate.
n_bad_obs <- sum(session_rates$obs_time <= 0)
if (n_bad_obs > 0) {
  cat("[!] Dropping", n_bad_obs, "sessions with obs_time <= 0\n")
  session_rates <- session_rates %>% filter(obs_time > 0)
}

session_rates <- session_rates %>%
  mutate(aff_rate = aff_time / obs_time)

cat("\n=== SESSION RATES ===\n")
cat("Total sessions:", nrow(session_rates), "\n")
print(table(session_rates$session_type))


# ------------------------------------------------------------
# 3C — Agonistic data: cleaning, winner-loser, monthly Elo
# ------------------------------------------------------------

# --- 3C.1 Filter to study groups, deduplicate ---
# distinct() keeps one row per unique interaction. Elo needs both
# opponents identified, so records with a missing or unknown individual
# are dropped; the count is reported below.
agonistic_dedup <- agonistic_raw %>%
  filter(Group %in% groups) %>%
  dplyr::distinct(Date, Time, Group, IDIndividual1, IDIndividual2,
                  BehaviourIndiv1, BehaviourIndiv2, .keep_all = TRUE)

agonistic <- agonistic_dedup %>%
  filter(!is.na(IDIndividual1), !is.na(IDIndividual2)) %>%
  filter(!grepl("^Unk", IDIndividual1),
         !grepl("^Unk", IDIndividual2))

cat("\n=== AGONISTIC DATA AFTER CLEANING ===\n")
cat("Dropped, missing or unknown opponent:",
    nrow(agonistic_dedup) - nrow(agonistic), "\n")
agonistic %>%
  group_by(Group) %>%
  summarise(n = n(), first_date = min(Date), last_date = max(Date),
            .groups = "drop") %>%
  print()


# --- 3C.2 Extract agonistic events from focals ---
# Read from `file`, which has already been deduplicated and stripped of
# rows flagged for deletion and of training focals in 3B.
#
# In focal data the focal individual is not necessarily the actor:
# b-prefixed codes mark behaviours received by the focal. Each row is
# split into the codes the focal performed (Ind1Behaviour) and those it
# received (Ind2Behaviour, b-prefix stripped). The negative lookahead
# preserves the active codes that genuinely begin with b (bd broad-side
# display, bi bite, ba bark, bs bite-sexual), so only true passive
# codes move to Ind2.
focal_agonistic <- file %>%
  filter(behaviour == "Agonistic",
         Group %in% groups,
         is.na(id_supporters) | id_supporters == "") %>%
  mutate(
    Date = date,
    behaviour_focal_norm = str_replace_all(behaviour_focal, "\\.", " "),
    Ind1Behaviour = str_replace_all(behaviour_focal_norm, "\\bb(?![dias]\\b)\\w+", ""),
    Ind1Behaviour = str_squish(Ind1Behaviour),
    Ind2Behaviour = sapply(
      str_extract_all(behaviour_focal_norm, "\\bb(?![dias]\\b)\\w+"),
      paste, collapse = " "
    ),
    Ind2Behaviour = str_replace_all(Ind2Behaviour, "\\bb(\\w+)", "\\1"),
    Ind2Behaviour = str_squish(Ind2Behaviour)
  ) %>%
  rename(Ind1 = indi1, Ind2 = id_individual2, Time = time) %>%
  dplyr::select(Date, Time, Group, Ind1, Ind1Behaviour, Ind2, Ind2Behaviour) %>%
  filter(
    Ind1 %in% manual_males,
    Ind2 %in% manual_males,
    Ind1Behaviour != "" | Ind2Behaviour != ""
  )


# --- 3C.3 Prepare adlib agonistic ---
# Interactions involving coalitionary support are excluded because Elo
# assumes dyadic contests: a win obtained with a third party's support
# does not reflect the dyad's own competitive asymmetry. The same filter
# is applied to focal-derived events in 3C.2.
cat("Excluded, coalitionary support:",
    sum(!is.na(agonistic$IDSupporters) & agonistic$IDSupporters != ""), "\n")

agonistic_adlib <- agonistic %>%
  filter(is.na(IDSupporters) | IDSupporters == "") %>%
  rename(
    Ind1          = IDIndividual1,
    Ind1Behaviour = BehaviourIndiv1,
    Ind2          = IDIndividual2,
    Ind2Behaviour = BehaviourIndiv2
  ) %>%
  dplyr::select(Date, Time, Group, Ind1, Ind1Behaviour, Ind2, Ind2Behaviour) %>%
  filter(Ind1 %in% manual_males, Ind2 %in% manual_males)


# --- 3C.4 Combine adlibs + focals ---
# distinct() removes events logged in both streams. It matches on exact
# Time, so a pair of records of the same event seconds apart survives as
# two rows.
agonistic_combined <- bind_rows(
  agonistic_adlib %>% mutate(source = "adlib"),
  focal_agonistic %>% mutate(source = "focal")
) %>%
  dplyr::distinct(Date, Time, Group, Ind1, Ind2,
                  Ind1Behaviour, Ind2Behaviour, .keep_all = TRUE) %>%
  arrange(Date, Time)

cat("\n=== AGONISTIC COMBINED ===\n")
agonistic_combined %>%
  group_by(Group, source) %>%
  summarise(n = n(), .groups = "drop") %>%
  print()

cat("\n--- Interactions per individual ---\n")
bind_rows(
  agonistic_combined %>% dplyr::select(individuo = Ind1, Group),
  agonistic_combined %>% dplyr::select(individuo = Ind2, Group)
) %>%
  count(Group, individuo) %>%
  arrange(Group, desc(n)) %>%
  print(n = 30)


# --- 3C.5 Winner-Loser ---
# decide_win() returns 1L (Ind1 wins), 2L (Ind2 wins) or 0L (unresolved)
# from behaviour counts, not from the Ind1/Ind2 labels. Unresolved cases
# are ties under the hierarchical criterion of Section 1D: both
# individuals performed equivalent behaviours, or the record holds only
# non-scoring codes (walk-by, approach, vocalisation). They are left
# unresolved rather than assigned, so as not to inflate the counts.
winner_loser <- agonistic_combined %>%
  mutate(
    who_wins = mapply(decide_win, Ind1Behaviour, Ind2Behaviour),
    winner   = case_when(who_wins == 1 ~ Ind1,
                         who_wins == 2 ~ Ind2,
                         TRUE          ~ NA_character_),
    loser    = case_when(who_wins == 1 ~ Ind2,
                         who_wins == 2 ~ Ind1,
                         TRUE          ~ NA_character_)
  ) %>%
  filter(!is.na(winner), !is.na(loser), winner != loser) %>%
  arrange(Date, Time)

cat("\n=== WINNER LOSER ===\n")
cat("Interactions with clear winner:", nrow(winner_loser),
    sprintf("(%.0f%% of %d)\n",
            100 * nrow(winner_loser) / nrow(agonistic_combined),
            nrow(agonistic_combined)))
cat("Ties/unresolved:", nrow(agonistic_combined) - nrow(winner_loser), "\n")
winner_loser %>%
  group_by(Group) %>%
  summarise(n = n(), .groups = "drop") %>%
  print()


# --- 3C.6 Monthly Elo rating ---
# calculate_monthly_elo() (Section 1D) returns NULL for windows with
# fewer than 5 interactions, so those months do not appear.
# n_interactions and n_individuals are carried through for the
# reliability filtering in 04.
#
# The hierarchy is estimated among the study males only, so the number
# of individuals per group differs and is reported below. Where a group
# contributes two males the rating is a running tally of a single dyad
# rather than a hierarchical position; this bears on the interpretation
# of rank in 04 and 06 and is stated as a limitation.
elo_monthly <- bind_rows(
  lapply(groups, function(grp) {
    bind_rows(lapply(elo_months, function(mes) {
      calculate_monthly_elo(winner_loser, grp, mes)
    }))
  })
)

elo_monthly_filtered <- elo_monthly %>%
  filter(ID %in% manual_males) %>%
  mutate(year_month = as.Date(year_month)) %>%
  arrange(Group, year_month, desc(elo)) %>%
  as.data.frame()

cat("\n=== MONTHLY ELO ===\n")
cat("Rows:", nrow(elo_monthly_filtered),
    "| months available in elo_months:", length(elo_months), "\n")
elo_monthly_filtered %>%
  group_by(Group) %>%
  summarise(
    n_months = n_distinct(year_month),
    n_inds   = n_distinct(ID),
    .groups  = "drop"
  ) %>%
  print()

cat("Smallest Elo window (n_interactions):",
    min(elo_monthly$n_interactions), "- threshold is 5\n")


# ------------------------------------------------------------
# 3D — Scan data: proximity extraction
# ------------------------------------------------------------
# Builds scan_data and proximity, the two inputs of the spatial
# association analysis in 05.
#
# SCOPE. 05 is archived and outside the main pipeline: the monthly SRI
# was dropped from the manuscript because the experimental period is
# almost perfectly collinear with the birth season. It is still run to
# produce one result, the pre-experimental association between
# attendance and spatial proximity, which is reported in the Discussion.
# Nothing else downstream consumes these objects.
#
# The former per-male monthly-rate objects (scan_analysis,
# proximity_monthly) were removed: no script used them, and their
# male-focal-only denominator produced association rates above 1. The
# SRI in 05 replaces them with a proper dyadic denominator.
#
# No session-type filtering is applied here. proximity is raw material;
# 05 restricts to normal scans at the point where the denominator is
# defined, so the restriction stays visible in the analysis rather than
# being baked into the cleaning layer. The counts by type are reported
# below for the Methods.
# ------------------------------------------------------------

# --- 3D.1 Filter scans, assign session types ---
# Unknown and missing focal individuals are dropped up front: they are
# not real individuals and would create spurious rows in later joins.
#
# The labels below describe the SCAN protocol, not the study period.
# "scan_pre" marks the scans taken before a provisioning trial, not the
# pre-experimental months; the pre-experimental association reported in
# the Discussion is a time window and is computed from normal scans.
# The scan_ prefix also keeps these labels distinct from the focal
# window labels of the same meaning in 02.
#
# Scan controls run Cont1-Cont4 (four sessions) while focal controls run
# CONT1-CONT3 (three). The asymmetry follows from two different field
# protocols and is not a coding inconsistency.
scan_data <- scan_raw %>%
  filter(Group %in% groups, !is.na(indi1), !grepl("^Unk", indi1)) %>%
  filter(!exp_tag %in% c("Pexp1", "Pexp2",
                         "Exp1", "Exp2", "Exp3", "Exp4",
                         "Exp5", "Exp6", "Exp7", "Exp8",
                         "Cont1", "Cont2", "Cont3", "Cont4") |
           is.na(exp_tag)) %>%
  mutate(session_type = "normal")

# --- 3D.2 Extract neighbours at each distance band ---
# The raw distance columns are mutually exclusive bands:
#   indarmlength -> arm's length, up to 0.5 m
#   ind2m        -> 0.5 to 2 m
#   ind5m        -> 2 to 5 m
# Each lists neighbour IDs separated by "; ". str_split and unnest turn
# them into one row per scan and neighbour; the separator regex
# tolerates missing or extra spaces. The final summarise keeps the
# minimum distance per neighbour, resolving the rare case of an observer
# recording the same neighbour in two bands.
#
# Self-references (neighbour == focal) are data-entry errors: an
# individual cannot be its own neighbour, and such rows would create
# degenerate dyads in the SRI. They are dropped and counted below.
#
# Neighbour IDs are NOT filtered against group_members_network here.
# Unidentified IDs (Unk, UnkJ, UnkBB) and infants born during the study
# remain in this table and must be excluded in 05. Frequent neighbours
# such as Xop and Ree are males present throughout the study who
# emigrated afterwards; the temporal membership rule in 3A retains them.
extract_neighbours <- function(df) {
  band <- function(col, dist) {
    df %>%
      filter(!is.na(.data[[col]])) %>%
      mutate(neighbour = str_split(.data[[col]], ";\\s*")) %>%
      unnest(neighbour) %>%
      mutate(distance = dist) %>%
      dplyr::select(scan_id, date, time, Group, indi1,
                    session_type, neighbour, distance)
  }
  
  bind_rows(
    band("indarmlength", 0.5),
    band("ind2m",        2),
    band("ind5m",        5)
  ) %>%
    filter(neighbour != "") %>%
    group_by(scan_id, date, time, Group, indi1, session_type, neighbour) %>%
    summarise(min_distance = min(distance), .groups = "drop")
}

proximity_all <- extract_neighbours(scan_data)
proximity     <- proximity_all %>% filter(neighbour != indi1)

cat("\n=== PROXIMITY DATA ===\n")
cat("Scan records by session type:\n")
print(table(scan_data$session_type))
cat("\nSelf-references dropped:",
    nrow(proximity_all) - nrow(proximity), "rows,",
    n_distinct(proximity_all$indi1[proximity_all$neighbour == proximity_all$indi1]),
    "individuals\n")
cat("Proximity rows (all session types):", nrow(proximity), "\n")
cat("Proximity rows used by the SRI (normal scans):",
    sum(proximity$session_type == "normal"), "\n")

rm(proximity_all)


scan_data %>%
  mutate(periodo = ifelse(date < as.Date("2025-05-01"), "pre", "post")) %>%
  group_by(periodo) %>%
  summarise(n = n(), n_days = n_distinct(date),
            rows_day = round(n / n_days, 1))


scan_data %>%
  mutate(mth = floor_date(date, "month")) %>%
  group_by(mth) %>%
  summarise(n = n(), n_days = n_distinct(date), n_obs = n_distinct(observer1),
            rows_day = round(n / n_days, 1), .groups = "drop") %>%
  print(n = Inf)
# ------------------------------------------------------------
# 3E — Food form data: cleaning, eater/audience parsing
# ------------------------------------------------------------
# audience_only = individuals present at the box that did not eat (the
# setdiff of audience and eaters). This is the variable that separates
# the two competing hypotheses: food reciprocity predicts affiliation
# with eaters, an audience effect predicts affiliation with anyone
# present.
#
# exp_num orders same-day experiments chronologically (1 = first trial,
# PRE0 and POS1-3; 2 = second trial, POS4-6). Second trials have no
# pre-trial session of their own by design. Counts by group are printed
# below.
# ------------------------------------------------------------

# Trials logged in the food form but excluded from analysis. The
# excluded rows do not reach the output, so the reason is recorded here.
#   BD 2025-09-25 : provisioning was logged (09:53, 5 eaters, 3 boxes)
#                   but no experimental focal sessions were collected;
#                   all seven BD sessions that day are normal focals.
#                   The trial has no behavioural data and its audience
#                   equals its eaters, consistent with an aborted trial.
#                   Excluded before exp_num is computed, so that trial
#                   numbering is not shifted.
excluded_trials <- data.frame(
  Date  = as.Date("2025-09-25"),
  Group = "Baie Dankie",
  stringsAsFactors = FALSE
)

# Field entries occasionally record the full name instead of the code.
# Normalised so that eater and audience IDs match life_history codes in
# every downstream join.
id_fixes <- c("Moesa" = "Moes", "Otter" = "Ott")

# Parse a semicolon-delimited ID string into a clean vector: trim, apply
# the code fixes, drop empties, de-duplicate.
#
# De-duplication matters because some experiments record the same
# individual twice in the audience list. Role assignment is unaffected,
# since %in% ignores duplicates, but n_audience would be inflated, and
# that count is quoted in the Methods and used as a covariate in 5I.
# The number of repeated entries is reported below.
parse_ids <- function(x) {
  ids <- str_trim(str_split(x, ";\\s*")[[1]])
  ids <- ids[ids != "" & !is.na(ids)]
  ids <- unname(ifelse(ids %in% names(id_fixes), id_fixes[ids], ids))
  unique(ids)
}

parse_ids_raw <- function(x) {
  ids <- str_trim(str_split(x, ";\\s*")[[1]])
  ids <- ids[ids != "" & !is.na(ids)]
  unname(ifelse(ids %in% names(id_fixes), id_fixes[ids], ids))
}

# Specialist per group. Single source of truth for the group-specialist
# mapping used here and in Section 1C.
specialist_map <- c("Baie Dankie" = "Bra", "Kubu" = "Pru", "Noha" = "Pom")

food_form_clean <- food_form %>%
  filter(
    Group %in% groups,
    !is.na(Audience), Audience != "",
    !is.na(Boxes),    Boxes    != ""
  ) %>%
  anti_join(excluded_trials, by = c("Date", "Group")) %>%
  mutate(
    eaters          = map(IDIndividuals, parse_ids),
    audience        = map(Audience,      parse_ids),
    audience_raw    = map(Audience,      parse_ids_raw),
    audience_only   = map2(audience, eaters, ~setdiff(.x, .y)),
    n_eaters        = lengths(eaters),
    n_audience      = lengths(audience),
    n_audience_only = lengths(audience_only),
    boxes           = as.numeric(Boxes),
    specialist      = unname(specialist_map[Group]),
    specialist_ate  = map2_lgl(eaters, specialist, ~.y %in% .x)
  ) %>%
  group_by(Date, specialist) %>%
  arrange(Time, .by_group = TRUE) %>%
  mutate(exp_num = row_number()) %>%
  ungroup()

# Guards: every group maps to a specialist; the specialist ate in every
# retained trial, since otherwise the manipulation failed for that trial
# (the reason IFAMILY was dropped in Section 1C); and every eater is
# also in the audience, feeding requiring presence.
stopifnot(
  !any(is.na(food_form_clean$specialist)),
  all(food_form_clean$specialist_ate),
  all(map2_lgl(food_form_clean$eaters, food_form_clean$audience,
               ~all(.x %in% .y)))
)

cat("\n=== FOOD FORM CLEAN ===\n")
cat("Provisioning events:", nrow(food_form_clean),
    "| trial days:", sum(food_form_clean$exp_num == 1),
    "| second trials:", sum(food_form_clean$exp_num == 2), "\n")
cat("Repeated audience entries removed:",
    sum(lengths(food_form_clean$audience_raw) -
          lengths(food_form_clean$audience)),
    "in", sum(lengths(food_form_clean$audience_raw) !=
                lengths(food_form_clean$audience)), "experiments\n")
cat("Full names normalised to codes:",
    sum(map_lgl(food_form_clean$Audience,
                ~any(str_trim(str_split(.x, ";\\s*")[[1]]) %in% names(id_fixes)))),
    "experiments\n")

food_form_clean %>%
  group_by(Group) %>%
  summarise(
    n_experiments   = n(),
    n_trial_days    = sum(exp_num == 1),
    mean_eaters     = round(mean(n_eaters),        2),
    mean_audience   = round(mean(n_audience),      2),
    mean_aud_only   = round(mean(n_audience_only), 2),
    mean_boxes      = round(mean(boxes),           2),
    spec_always_ate = all(specialist_ate),
    .groups = "drop"
  ) %>%
  print()

# Experiments in which the audience equals the eaters exactly. In a
# group of 18 to 25 individuals it is implausible that nobody watched
# without feeding, so these are candidates for incomplete recording of
# the audience field rather than genuine zeroes.
cat("\n-- Experiments with no audience recorded beyond the eaters --\n")
food_form_clean %>%
  filter(n_audience_only == 0) %>%
  dplyr::select(Date, Group, exp_num, n_eaters, n_audience) %>%
  arrange(Date) %>%
  print()

# Unrecognised IDs in eaters or audience, after normalisation. Anything
# appearing here is a data problem (typo, unidentified individual) and
# must be resolved before the audience models in 02.
unknown_ids <- c(unlist(food_form_clean$eaters),
                 unlist(food_form_clean$audience)) %>%
  unique() %>%
  setdiff(unlist(group_members_network, use.names = FALSE)) %>%
  sort()

if (length(unknown_ids) > 0) {
  cat("\n[!] IDs not in group_members_network:",
      paste(unknown_ids, collapse = ", "), "\n")
} else {
  cat("\nAll eater/audience IDs matched to group membership.\n")
}


# ------------------------------------------------------------
# 3F — Network members: scan data availability check
# ------------------------------------------------------------
# Members with no scans cannot enter the network analyses. Only normal
# scans are checked, since those are the ones the SRI in 05 uses.
cat("\n=== SCAN DATA AVAILABILITY ===\n")
for (grp in groups) {
  members <- group_members_network[[grp]]
  in_scans <- scan_data %>%
    filter(session_type == "normal", Group == grp) %>%
    dplyr::distinct(indi1) %>%
    filter(indi1 %in% members) %>%
    pull(indi1)
  not_in_scans <- setdiff(members, in_scans)
  cat(grp, "—", length(in_scans), "with scan data |",
      length(not_in_scans), "without:",
      paste(not_in_scans, collapse = ", "), "\n")
}


# ------------------------------------------------------------
# 3G — Female age & reproductive-maturity verification
# ------------------------------------------------------------
# Empirical support for the female inclusion criterion of Section 1C.
# The IVP treats females as mature at four years, but parturitions and
# pregnancies are recorded in this population at three, so inclusion is
# based on reaching three years within the study period rather than on
# the IVP threshold. Eighteen of the study females are below four years
# at EXP_START and eleven are below three, all of them within four
# months of it. The tables below give the ages, the distance from each
# cutoff, and the effect of alternative cutoffs on group composition.
#
#
# Objects kept in the environment:
#   female_ages           : per-female age table with age_class
#   female_ages_threshold : the same, plus days_to_3y and near_threshold
# ------------------------------------------------------------

all_study_females <- unlist(females_per_group, use.names = FALSE)
cat("\n=== 3G — Female age & reproductive-maturity verification ===\n")
cat("Total study females:", length(all_study_females), "\n")

# DOB and DateAdult are already Date objects, parsed in 2E.
female_ages <- life_history %>%
  filter(Code %in% all_study_females) %>%
  mutate(
    age_at_exp_yr    = as.numeric(EXP_START - DOB) / 365.25,
    age_at_exp_round = round(age_at_exp_yr, 1),
    years_as_adult   = as.numeric(EXP_START - DateAdult) / 365.25,
    age_class = case_when(
      is.na(age_at_exp_yr) ~ "unknown",
      age_at_exp_yr <  3   ~ "subadult (<3y)",
      age_at_exp_yr <  4   ~ "young (3-4y)",
      age_at_exp_yr <  8   ~ "young adult (4-8y)",
      age_at_exp_yr < 15   ~ "prime adult (8-15y)",
      TRUE                 ~ "old adult (>=15y)"
    )
  ) %>%
  dplyr::select(Code, PresentGp, Sex, DOB, `DOB Accuracy`,
                age_at_exp_yr, age_at_exp_round, age_class,
                DateAdult, years_as_adult) %>%
  arrange(PresentGp, age_at_exp_yr)

cat("\n--- Female ages at experiment start (", format(EXP_START), ") ---\n")
print(female_ages, n = 50)

cat("\n--- Summary by group ---\n")
female_ages %>%
  group_by(PresentGp) %>%
  summarise(
    n          = n(),
    n_with_DOB = sum(!is.na(age_at_exp_yr)),
    mean_age   = round(mean(age_at_exp_yr,   na.rm = TRUE), 1),
    median_age = round(median(age_at_exp_yr, na.rm = TRUE), 1),
    min_age    = round(min(age_at_exp_yr,    na.rm = TRUE), 1),
    max_age    = round(max(age_at_exp_yr,    na.rm = TRUE), 1),
    .groups    = "drop"
  ) %>%
  print()

cat("\n--- Overall summary ---\n")
female_ages %>%
  summarise(
    n          = n(),
    n_with_DOB = sum(!is.na(age_at_exp_yr)),
    mean_age   = round(mean(age_at_exp_yr,   na.rm = TRUE), 1),
    median_age = round(median(age_at_exp_yr, na.rm = TRUE), 1),
    sd_age     = round(sd(age_at_exp_yr,     na.rm = TRUE), 1),
    min_age    = round(min(age_at_exp_yr,    na.rm = TRUE), 1),
    max_age    = round(max(age_at_exp_yr,    na.rm = TRUE), 1)
  ) %>%
  print()

cat("\n--- Distribution by age class and group ---\n")
female_ages %>%
  count(PresentGp, age_class) %>%
  tidyr::pivot_wider(names_from = age_class, values_from = n, values_fill = 0) %>%
  print()

cat("\n--- DOB accuracy distribution ---\n")
female_ages %>% count(`DOB Accuracy`) %>% print()

# --- Gap detection ---
missing_in_lh <- all_study_females[!all_study_females %in% female_ages$Code]
if (length(missing_in_lh) > 0) {
  cat("\nFemales in study list but NOT in life_history:\n"); print(missing_in_lh)
} else {
  cat("\nAll study females are present in life_history.\n")
}

females_no_dob <- female_ages %>% filter(is.na(age_at_exp_yr)) %>% pull(Code)
if (length(females_no_dob) > 0) {
  cat("\nFemales in life_history but without DOB:\n"); print(females_no_dob)
}

# --- Group consistency check ---
# life_history uses two-letter codes and females_per_group full names;
# grp_codes maps between them.
cat("\n--- Group consistency check ---\n")
expected_groups <- data.frame(
  Code = unlist(females_per_group),
  expected_Group_full = rep(names(females_per_group),
                            sapply(females_per_group, length))
) %>%
  mutate(expected_Group = unname(grp_codes[expected_Group_full]))

group_check <- female_ages %>%
  dplyr::select(Code, PresentGp) %>%
  left_join(expected_groups, by = "Code") %>%
  mutate(match = PresentGp == expected_Group)

mismatches <- group_check %>% filter(!match | is.na(match))
if (nrow(mismatches) > 0) {
  cat("Mismatches between life_history PresentGp and study list:\n")
  print(mismatches)
} else {
  cat("All groups match.\n")
}

# --- Threshold sensitivity ---
# How far below three years the youngest females sit, and how group
# composition changes under alternative cutoffs.
female_ages_threshold <- female_ages %>%
  mutate(
    age_at_exp_days = as.numeric(EXP_START - DOB),
    days_to_3y      = round(3 * 365.25 - age_at_exp_days),
    months_to_3y    = round(days_to_3y / 30.4, 1),
    near_threshold = case_when(
      age_at_exp_yr >= 3 ~ "above 3y (keep)",
      days_to_3y <= 30   ~ "within 1 month of 3y",
      days_to_3y <= 90   ~ "within 3 months of 3y",
      days_to_3y <= 180  ~ "within 6 months of 3y",
      TRUE               ~ "more than 6 months below"
    )
  )

cat("\n--- Females < 3y at experiment start (sorted by closeness to 3y) ---\n")
female_ages_threshold %>%
  filter(age_at_exp_yr < 3) %>%
  arrange(desc(age_at_exp_yr)) %>%
  dplyr::select(Code, PresentGp, DOB, `DOB Accuracy`,
                age_at_exp_round, days_to_3y, months_to_3y, near_threshold) %>%
  print()

cat("\n--- Impact of different age thresholds ---\n")
thresholds <- c(3.0, 2.9, 2.8, 2.7, 2.5)
impact <- data.frame(
  threshold_yr = thresholds,
  n_included = sapply(thresholds, function(t) sum(female_ages$age_at_exp_yr >= t, na.rm = TRUE)),
  n_excluded = sapply(thresholds, function(t) sum(female_ages$age_at_exp_yr <  t, na.rm = TRUE))
)
impact$total <- impact$n_included + impact$n_excluded
impact$pct_excluded <- round(100 * impact$n_excluded / impact$total, 1)
print(impact)

cat("\n--- Group composition under different thresholds ---\n")
for (t in c(3.0, 2.7, 2.5)) {
  cat(sprintf("\nThreshold >= %.1f years:\n", t))
  female_ages %>%
    mutate(included = age_at_exp_yr >= t) %>%
    filter(included) %>%
    count(PresentGp) %>%
    print()
}

# The IVP criterion is applied to the sub-3y females for reference. It
# depends on DateAdult, which is sparse, so a negative result here means
# the date is unrecorded rather than that the individual is immature.
cat("\n--- IVP-defined adulthood for <3y females (DateAdult criterion) ---\n")
female_ages %>%
  filter(age_at_exp_yr < 3) %>%
  dplyr::select(Code, PresentGp, DOB, DateAdult, age_at_exp_round) %>%
  mutate(
    is_adult_per_IVP  = !is.na(DateAdult) & DateAdult <= EXP_START,
    years_since_adult = ifelse(is_adult_per_IVP,
                               round(as.numeric(EXP_START - DateAdult) / 365.25, 2),
                               NA_real_)
  ) %>%
  arrange(PresentGp, age_at_exp_round) %>%
  print()

cat("\n=== SECTION 3 COMPLETE ===\n")





