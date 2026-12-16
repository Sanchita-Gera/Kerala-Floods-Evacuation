# Kerala evacuation paper: revision analysis code

Written for the Scientific Reports major revision. It starts from `kerala_ps_ow.Rmd` (same variable names, same exclusion,
same outcome) and changes the estimator and the analysis set as described below.

## Run
```
Rscript run_all.R --data path/to/kerala_df.csv --out output            # full run: B = 2,000 primary, 500 elsewhere
Rscript run_all.R --data path/to/kerala_df.csv --out test --quick      # smoke test, B = 20 (about 3 minutes)
Rscript run_all.R ... --only primary,not_flooded                       # selected analyses only
```
Options: `--B`, `--Bsens`, `--cores` (parallel bootstrap; forked, so on Windows set `--cores 1`), `--seed` (default 20261204).
The full run takes about 50 minutes on 6 cores. R packages: lme4, ggplot2, EValue, mclogit (cross-check only), parallel.

## What it does
- **Exposure (three arms):** no notice; broadcast only (radio, TV, megaphone); official in-person (government official, NGO or
  Kudumbashree, elected representative; with or without family). Notified households whose only in-person contact was family or friends,
  or with no source recorded, are left out of the three-arm set (207 households).
- **Propensity model:** a nested logit with a ward random intercept in each part: P(any notice), then P(in-person | notified).
  The product gives the three arm probabilities. The covariates are those in your Rmd, plus ground-floor flooding (item 4.12) and house damage.
- **Weights and estimand:** generalized overlap weights (Li & Li 2019). Hajek weighted evacuation risk in each arm in the
  overlap population, with risk differences and risk ratios.
- **Inference:** a ward cluster bootstrap that resamples wards within district x tertile strata and refits the propensity model in every replicate.
  Resampling n_h wards per stratum (rather than n_h - 1, Rao & Wu 1988) understates the variance slightly: by about 2% for
  strata of 30 wards, more for the Idukki medium stratum (4 wards).
- **Stratified by flooding:** the same analysis within households whose ground floor flooded, and within those whose ground floor did not,
  plus their difference from a joint bootstrap (s5). Flooding (item 4.12) and house damage are reported after the flood. Using them
  assumes the notice did not change whether the ground floor flooded or how it was reported.
- **Sensitivity analyses** (`R/analyses.R`, one line each): your covariate set without flooding (s0); flooding without house damage (s1b); excluding households that wrote that the flood
  did not affect them (s2); without prior awareness (s3); evacuees who answered "I evacuated myself" (read as leaving on their own initiative) counted as no notice, all of them (s4) or
  only the official in-person ones (s4b, the unfavourable case for in-person notice);
  "asked to evacuate" as the treatment (s6); the family/friends definitions (s7a, s7b); a covariate-only and a ward fixed-effect PS (s8a, s8b);
  by district (s11); an extended PS (s12); any member evacuated (s13); and the augmented, doubly robust estimator (s14).
- **Diagnostics:** balance before and after weighting, effective sample size, a description of the overlap population, and the
  decomposition of the submitted 1.36 vs 4.11 (`decomposition_grid_aim1.csv`). Every mixed model in that table is fitted at nAGQ = 30,
  as the submitted Methods state. With overlap weights, a Laplace fit (nAGQ = 1) on lme4 before 2.0 can reach a second solution with
  a ward variance of 0 (OR about 2.8 without covariates). lme4 2.1-0 reaches that solution at any nAGQ, and glmmTMB gives 4.03, so the
  weighted mixed-model rows depend on the software; the overlap-weighted risks do not. The table in the bundle was re-run alone at
  nAGQ = 30 after the main run (see `run_log.txt`).

- **Who received a notice** (`desc_targeting.R`, run separately: `Rscript desc_targeting.R path/to/kerala_df.csv output/desc_notice_by_characteristic.csv`, about 8 minutes): the share of households notified, and notified in person by an official, by ward flood tertile, ground-floor flooding, income, health condition, and prior awareness, with ward-bootstrap CIs (B = 2,000, district x tertile strata).

## Files
`R/prepare.R` (variables), `R/estimators.R` (PS, weights, bootstrap), `R/analyses.R` (specifications), `R/diagnostics.R`
(tables, figures), `run_all.R` (driver). Outputs: `results_all.csv` (every estimate with its 95% CI; in the bundled `output/`,
the rows for s1b, s4b, s5 and s14 came from separate `--only` runs with the same seed, which give the same draws as a full run), `evalues_main.csv`, `desc_*.csv`,
`primary_*.csv`, `fig2_forest_RD.png`, `fig_overlap_primary.png`, `run_log.txt`, `run_status.csv`, and `sessionInfo.txt`.
