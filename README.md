# The Generous Male: food provisioning and female affiliation in wild vervet monkeys

R code from my MSc thesis in Evolutionary Biology (Lund University, 2026), based on eight months of experimental fieldwork at the Inkawu Vervet Project, South Africa. Author: Antonio Martínez Motos.

**Question.** Do non-dominant male vervet monkeys (*Chlorocebus pygerythrus*) that provide food to their group through remotely controlled feeder boxes receive more affiliation from females, and is that response driven by reciprocity, a biological market or an audience effect?

## Scripts

These are the first three scripts of a seven-script pipeline (00–06). They run in order in one R session.

| Script | What it does |
| --- | --- |
| `00_setup_load_clean.R` | Declares all packages and constants; loads five field datasets (focal follows, ad libitum agonistic records, scans, provisioning records, life history); removes duplicates logged across devices; rebuilds and validates focal sessions (start/stop markers, 15–25 min duration, time out of sight); drops inter-observer reliability duplicates; assigns winners and losers in agonistic interactions and computes monthly Elo ratings; parses eaters and audience at each provisioning trial. Every design assumption is checked with `stopifnot()`. |
| `01_variability.R` | Screens sources of variation in baseline affiliation (time of day, month, group, observer) with marginal tests and an ordered beta GLMM (`glmmTMB`), then validates the model with drop-one random-effect comparisons and `DHARMa` residual diagnostics. |
| `02_short_term.R` | Main analyses of the acute response. Suggested entry points: **Section 5C.5** (specialist vs comparison males: ordered beta GLMM with trial as random effect, reported on latent, simulated-marginal and observed scales), **Section 5C.6** (model validation), and **Section 5D.1** (audience mechanism: females that ate, watched or were absent). |

## Main methods

- Ordered beta regression (`glmmTMB::ordbeta`) for affiliative rates bounded between 0 and 1 with many exact zeros.
- Random effects for trial, individual, month and observer; drop-one comparisons to justify each.
- Simulation from fitted models (`simulate()`) to report marginal means that include the zeros.
- Residual diagnostics with `DHARMa`; contrasts with `emmeans`.
- Bias-reduced logistic regression (`arm::bayesglm`) for the audience models, which are prone to separation.

## Data

The field data belong to the Inkawu Vervet Project and are not public, so the scripts cannot be run as they are. Input files are listed at the top of `00_setup_load_clean.R`.

## Requirements

R (≥ 4.3) and the packages listed in `TFM_PACKAGES` at the top of `00_setup_load_clean.R`.
