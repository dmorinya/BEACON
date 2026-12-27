# BEACON: Bayesian Epidemic Alignment for Causal evaluatiON

Code, data and results for the paper

> **Bayesian epidemic alignment for causal evaluation of seasonal infectious-disease interventions.**
> David Moriña. Manuscript under review, 2026.

BEACON is a hierarchical Bayesian model for estimating the effect of an intervention on a seasonal infectious disease when each epidemic season starts at a different time and runs at a different speed. Instead of comparing seasons week by week on the calendar, it puts every season on a shared **epidemic clock** and estimates the intervention effect in epidemic time. Effects are then summarised with posterior g-computation (prevented cases and prevented fractions).

The repository contains:

1. a **simulation study** comparing BEACON with interrupted time series (ITS), a generalised additive model (GAM), an aligned negative binomial model and a calendar-time ablation of BEACON (BEACON-calendar);
2. an **application** to infant bronchiolitis and the nirsevimab RSV immunisation programme in Catalonia (seasons 2011–12 to 2025–26), using public open data from the Generalitat de Catalunya.

---

## The model in brief

Weekly counts $Y_{rst}$ in basic health area (ABS) $r$, season $s$ and week $t$ follow a negative binomial (NB2) model:

$$
\log \mu_{rst} = \log N_{rst} + f\{\tau_s(t)\} + u_r + v_s + w_{rs} + \gamma^\top X_{rs} + A_{rs}\, m\{\tau_s(t)\},
$$

where

- $\tau_s(t) = (t - t_0 - \delta_s)\, e^{\kappa_s}$ is a season-specific affine epidemic clock, with shift $\delta_s$ and log speed $\kappa_s$ constrained to sum to zero across seasons;
- $f(\cdot)$ is a shrunk Fourier baseline epidemic curve;
- $u_r$, $v_s$ and $w_{rs}$ are area, season and area–season random effects;
- $A_{rs}$ is scaled immunisation activity;
- $m(\tau) = \beta_0 + \beta_1 \cos(\omega\tau) + \beta_2 \sin(\omega\tau)$ lets the effect vary over the epidemic cycle.

The Stan implementation is in [`Stan/beacon_affine_v2.stan`](Stan/beacon_affine_v2.stan). Setting `use_clock = 0` gives the BEACON-calendar ablation.

---

## Repository structure

```
BEACON/
├── R/
│   ├── helpers.R                       # shared functions (data building, fitting, estimands)
│   ├── 01_simulation_study.R           # simulation study (both tiers)
│   ├── 02_download_prepare_catalonia.R # downloads and prepares the Catalan open data
│   ├── 03_fit_catalonia.R              # main fit, sensitivity analyses, posterior predictive checks
│   ├── 03b_placebo_catalonia.R         # in-time placebo analysis (2016–17 to 2018–19)
│   ├── 03c_effect_profile.R            # rate ratio by week of season
│   ├── 04_run_pipeline.R               # runs 01, 02, 03, 03b, 03c and 05 in order
│   └── 05_tables_figures.R             # tables and figures in the paper
├── Stan/
│   └── beacon_affine_v2.stan           # BEACON model
├── Data/
│   ├── raw/                            # open-data extracts as downloaded (2 November 2026)
│   └── derived/                        # analysis-ready weekly data built by 02
└── Results/                            # every result file behind the paper
```

---

## Data

Both datasets are public and come from the open-data portal of the Generalitat de Catalunya (`analisi.transparenciacatalunya.cat`, Socrata API). They are produced by SIVIC, the Catalan Information System for Surveillance of Infections:

| File in `Data/raw/` | Content | Dataset ID |
|---|---|---|
| `sivic_primary_care_bronchiolitis_infants.csv` | Weekly primary-care bronchiolitis diagnoses by ABS and age group | `fa7i-d8gc` |
| `sivic_rsv_immunisation_campaigns.csv` | RSV immunisation (nirsevimab) by ABS and campaign | `hxw8-ertk` |

The copies here were downloaded on 2 November 2026. `02_download_prepare_catalonia.R` uses them if they are present. Set `BEACON_FORCE_DOWNLOAD=true` to download fresh copies; recent extracts may contain revised counts.

`02` writes three files to `Data/derived/`:

- `catalonia_bronchiolitis_weekly.csv`: weekly infant counts by ABS, zero-filled;
- `catalonia_rsv_immunisation_intensity.csv`: immunisation activity by ABS and programme season;
- `catalonia_beacon_analysis.csv`: the analysis file (377 ABS, 15 seasons, 290,290 ABS-weeks).

The model uses the 60 largest ABS and 13 seasons. Season 2011–12 is dropped because it is incomplete (data start in October 2011), and the pandemic-shifted 2020–21 season is excluded by default.

The data are reused under the Generalitat de Catalunya open-data licence; see the dataset pages for its terms.

---

## Requirements

- R ≥ 4.2
- CmdStan ≥ 2.33, installed through **cmdstanr**
- R packages: `data.table`, `cmdstanr`, `posterior`, `loo`, `mgcv`, `MASS`, `future.apply`, `lubridate`, `jsonlite`, `curl`, `ggplot2`, and optionally `RhpcBLASctl`, which stops BLAS from oversubscribing cores during parallel runs

```r
install.packages(c("data.table", "posterior", "loo", "mgcv", "MASS",
                   "future.apply", "lubridate", "jsonlite", "curl",
                   "ggplot2", "RhpcBLASctl"))
install.packages("cmdstanr",
                 repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

---

## Running the analyses

Run every script from the **repository root**. Paths such as `Data/derived/...`, `Results/...` and `Stan/...` are relative to it.

Full pipeline:

```bash
Rscript R/04_run_pipeline.R
```

Step by step:

```bash
Rscript R/01_simulation_study.R            # simulation study
Rscript R/02_download_prepare_catalonia.R  # data preparation
Rscript R/03_fit_catalonia.R               # main Catalan analysis and sensitivity analyses
Rscript R/03b_placebo_catalonia.R          # in-time placebo
Rscript R/03c_effect_profile.R             # effect profile by week of season
Rscript R/05_tables_figures.R              # figures (written to figures/)
```

Figures go to `figures/`; change this with `BEACON_FIG_DIR`. The Stan model compiles on first use. Set `BEACON_FORCE_RECOMPILE=true` to force a rebuild.

`03c_effect_profile.R` reads the fitted model `Results/catalonia_beacon_fit.rds`. That file is too large for the repository, so run `03_fit_catalonia.R` first.

### Two ways to reproduce the paper

`Results/` already holds every intermediate result, including the raw output of each simulation replicate. The scripts overwrite these files when they run.

**1. From the stored results (minutes).** Run the scripts with default settings. By default, `01_simulation_study.R` reuses the stored replicates:

- the fast-tier files `Results/simulation_fast_raw_v3_<scenario>.csv`;
- the Bayesian fits in `Results/simulation_beacon_*_v3.csv`.

It then recomputes the summaries behind Tables 2 and 3 and Supplementary Table S1. `02_download_prepare_catalonia.R` rebuilds `Data/derived/` from the raw extracts, and `05_tables_figures.R` redraws the figures.

**2. From scratch (≈150 core-hours for the simulation).** To refit every simulation replicate instead of reusing the stored ones, set `BEACON_STAN_RESUME=false`:

```bash
BEACON_STAN_RESUME=false Rscript R/01_simulation_study.R
```

`03_fit_catalonia.R` and `03b_placebo_catalonia.R` always refit their models.

### Computing time

| Step | Approximate cost |
|---|---|
| Simulation, fast tier (500 reps × 6 scenarios; ITS, GAM, Aligned NB) | minutes to an hour, multicore |
| Simulation, Bayesian tier (200 reps × 6 scenarios × BEACON and BEACON-calendar, plus 20 long-chain reps) | ≈150 core-hours |
| Catalan main fit (4 chains, `adapt_delta = 0.97`) | a few hours |
| Sensitivity, placebo and LOSO fits | a few hours each |

To check that the simulation code runs, use `BEACON_QUICK=true BEACON_STAN_RESUME=false`. This cuts the simulation to 20 fast and 2 Bayesian replicates per scenario. Quick mode writes to the same files in `Results/`, so run it in a **separate copy** of the repository. Its results are **not** the ones in the paper.

To check the Catalan scripts quickly, run them with a small model, for example `BEACON_MAX_AREAS=10 BEACON_CHAINS=2 BEACON_WARMUP=150 BEACON_SAMPLING=100 BEACON_SENSITIVITY=false`. Run this in a copy too.

### Running the Bayesian simulation on a cluster

Each Bayesian fit is saved to `Results/beacon_fits/` as soon as it finishes. Interrupted runs therefore resume where they stopped, and the work can be split across jobs:

```bash
# e.g. one SLURM array task per scenario; skip the fast tier in the worker jobs
BEACON_SKIP_FAST=true BEACON_STAN_SCENARIOS=phase_shift \
BEACON_STAN_WORKERS=8 Rscript R/01_simulation_study.R

# once all jobs have finished, gather the saved fits and write the summaries
BEACON_STAN_COLLECT_ONLY=true Rscript R/01_simulation_study.R
```

`BEACON_STAN_REPS` (e.g. `1-50`) and `BEACON_STAN_METHODS` (`beacon`, `beacon_calendar`) split the work further.

### Main environment variables

| Variable | Default | Meaning |
|---|---|---|
| `BEACON_QUICK` | `false` | Small smoke-test run of the simulation |
| `BEACON_STAN_RESUME` | `true` | Reuse stored or already-saved simulation replicates; `false` refits them all |
| `BEACON_FAST_NREP` / `BEACON_STAN_NREP` / `BEACON_STAN_LONG_NREP` | 500 / 200 / 20 | Simulation replicates per scenario |
| `BEACON_SKIP_FAST` / `BEACON_SKIP_STAN` | `false` | Skip a simulation tier |
| `BEACON_STAN_SCENARIOS`, `BEACON_STAN_REPS`, `BEACON_STAN_METHODS` | all | Subset of the Bayesian simulation to run |
| `BEACON_STAN_WORKERS` | 1 | Bayesian fits run in parallel |
| `BEACON_STAN_COLLECT_ONLY` | `false` | Only gather saved fits and write summaries |
| `BEACON_FAST_CORES` / `BEACON_FAST_MAX_CORES` | auto / 8 | Cores for the fast tier |
| `BEACON_SIM_SEED` | 17072026 | Simulation seed |
| `BEACON_FORCE_DOWNLOAD` | `false` | Download the open data again |
| `BEACON_MAX_AREAS` | 60 | Number of ABS (largest first) in the Catalan fit |
| `BEACON_EXCLUDE_SEASONS` | `2020-2021` | Seasons left out of the Catalan fit |
| `BEACON_WINDOW_FRACTION` | 0.5 | Epidemic window: weeks at or above this fraction of the pre-programme peak |
| `BEACON_SENSITIVITY` | `true` | Run sensitivity analyses in `03` |
| `BEACON_PLACEBO` | `false` in `03`, `true` in `03b` | In-time placebo analysis |
| `BEACON_LOSO` | `false` | Leave-one-season-out cross-validation |
| `BEACON_CHAINS`, `BEACON_WARMUP`, `BEACON_SAMPLING`, `BEACON_ADAPT_DELTA`, `BEACON_MAX_TREEDEPTH` | see `03` | Sampler settings for the Catalan fits |
| `BEACON_FIG_DIR` | `figures` | Output folder for figures |

The scripts list further settings (priors, number of harmonics, Socrata options) at the top.

---

## Where the paper's results come from

| Paper | Produced by | Output file(s): `.csv` in `Results/`, `.pdf` in `figures/` |
|---|---|---|
| Table 2: operating characteristics for $\beta_0$ | `01` | `simulation_performance_v3.csv` |
| Table 3: parameter recovery and diagnostics | `01` | `simulation_beacon_parameter_recovery_v3.csv` |
| Table 4: bronchiolitis and immunisation activity by season | `02`, `03` | `catalonia_season_summary.csv` |
| Table 5: overlap in immunisation activity | `02`, `03` | `catalonia_overlap_diagnostic.csv` |
| Figure 1: simulation bias, log rate ratio | `05` | `fig-simulation-bias-1.pdf` |
| Figure 2: epidemic profile | `05` | `fig-epidemic-profile-1.pdf` |
| Figure 3: immunisation activity by ABS | `05` | `fig-activity-1.pdf` |
| Figure 4: estimated season clocks | `03`, `05` | `catalonia_season_clocks.csv`, `fig-season-clocks-1.pdf` |
| Catalan estimates (rate ratio, modulation, peak attenuation, prevented fraction) | `03` | `catalonia_posterior_summary.csv`, `catalonia_effect_window_summary.csv`, `catalonia_within_support_pf_*.csv` |
| Calendar-time comparison (BEACON-calendar) | `03` | `catalonia_clock_vs_calendar_season_estimands.csv`, `catalonia_ppc_peak_timing_comparison.csv` |
| In-time placebo | `03b` | `catalonia_placebo_summary.csv`, `catalonia_placebo_season_estimands.csv` |
| Table S1: long-chain check | `01` | `simulation_beacon_long_fits_v3.csv`, `simulation_beacon_long_raw_v3.csv` |
| Table S2: sensitivity analyses | `03` | `catalonia_sensitivity_summary.csv` |
| Figure S1: timing SDs, prior vs posterior | `03`, `05` | `catalonia_timing_sd_draws.csv`, `fig-timing-prior-posterior-1.pdf` |
| Figure S2: posterior predictive checks | `03`, `05` | `catalonia_ppc_season.csv`, `catalonia_ppc_weekly*.csv`, `fig-ppc-1.pdf` |
| Figure S3: simulation bias, prevented fraction | `01`, `05` | `simulation_pf_modulation_summary_v3.csv`, `fig-simulation-pf-bias-1.pdf` |
| Figure S4: effect profile by week | `03c` | `catalonia_effect_profile.csv`, `fig-effect-profile-1.pdf` |

Sampler diagnostics for every Catalan fit are in `catalonia_sampler_diagnostics_all_analyses.csv`. Diagnostics for the placebo fits are in `catalonia_placebo_sampler_diagnostics.csv`.

The ABS map in Appendix A (Figure 5) was not produced by these scripts.

---

## Citation

If you use this code, please cite the paper (full reference to follow on publication):

```bibtex
@unpublished{morina_beacon,
  author = {Mori{\~n}a, David},
  title  = {Bayesian epidemic alignment for causal evaluation of seasonal
            infectious-disease interventions},
  note   = {Manuscript under review},
  year   = {2026}
}
```

## Licence

The code in this repository (`R/` and `Stan/`) is free software, released under the **GNU General Public License, version 3** (GPL-3.0). You can redistribute and modify it under the terms of that licence. It comes with **no warranty**.

Copyright (C) 2026 David Moriña.

The data in `Data/` are not covered by the GPL. They come from the open-data portal of the Generalitat de Catalunya and remain under its open-data licence (see [Data](#data)).
