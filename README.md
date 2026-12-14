# HARBOR — Honest Adaptive Risk-Bounded Borrowing

Reference R implementation for **"HARBOR: Honest Adaptive Risk-Bounded Borrowing
from Multiple Historical Controls in Clinical Trials"** (accepted for publication
in *Statistics in Medicine*).

HARBOR borrows strength from historical controls in a randomized trial **only to
the extent justified by an explicit bias budget**, and reports an interval that
covers the worst-case bias allowed by that budget. The code is self-contained,
deterministic (all seeds fixed), and reproduces every table in the paper.

---

## What is HARBOR?

A trialist often has one or more historical control arms in addition to a (small)
concurrent control arm. Naive pooling borrows too much when a source is
discordant; ignoring the sources wastes information when they are compatible.
HARBOR steers between these extremes:

- **Data-driven conflict bound.** Each historical source `k` receives a bound
  `C_k = |b̂_k| + z_b · se(b̂_k)` on its residual bias, where `b̂_k` is the
  transported control-mean difference and `z_b` is a bound multiplier.
- **Bias-aware interval.** Given a conflict set `[-C_k, C_k]`, the estimator
  minimizes the worst-case mean squared error over the set, and the interval is
  inflated by the worst-case bias allowance `Σ_k w_k C_k` (an exact
  noncentrality correction, not an approximation).
- **Three procedures**, distinguished by how the bound is set and where the
  guarantee lives:

  | Procedure | Bound | Guarantee |
  |---|---|---|
  | `HARBOR` | `z_b = 1` operating-characteristic bound | evaluated by operating characteristics |
  | `HARBOR_Budget` | full-sample error budget `α = α_b + α_c` | simultaneous-in-α budget |
  | `HARBOR_Split` | control-only pilot bounds + weights, inference on an independent sample | assumption-free adaptive guarantee |

- **Doubly robust transport layer.** The historical control means are
  transported to the concurrent population through a logistic sampling-score
  model and a working outcome model; the joint estimating-equation sandwich
  covariance is valid whenever *either* model is correctly specified
  (cross-fitting is available for machine-learning nuisances via `ranger`).
- **Objectives.** Control-MSE (default), treatment-effect-MSE, and interval
  length are solved as convex programs (quadratic program / barrier +
  Frank–Wolfe).
- **Comparators.** Robust meta-analytic-predictive mixture, DerSimonian–Laird
  random-effects pool, entropy-balanced pooling, a commensurate spike-and-slab
  model, an elastic test-then-pool rule, and classical test-then-pool.
- **Trialist metrics.** Total historical weight `W_H`, source weights `w_k`,
  variance- and risk-equivalent effective sample sizes, and working/empirical
  variance reduction are reported alongside coverage and power.

The method's main results (data-driven conflict set, bias-aware critical value,
exact borrowing profile, split-sample adaptive guarantee, covariance-sensitivity
bounds) are developed in the manuscript; this repository implements them.

---

## Repository contents

| File | Purpose |
|---|---|
| `harbor.R` | The full implementation — simulation data generator, doubly robust base layer, HARBOR procedures, comparators, all studies, LaTeX/CSV writers, deterministic self-test. |
| `README.md` | This file. |
| `CITATION.cff` | Machine-readable citation metadata. |
| `LICENSE` | MIT license. |

No data files are bundled. The only real-data illustration (ACTG 175) loads the
publicly available `ACTG175` dataset from the `speff2trial` R package. All
simulation data are generated from fixed seeds inside `harbor.R`.

---

## Requirements

- R ≥ 4.0
- Required packages: [`quadprog`](https://cran.r-project.org/package=quadprog),
  [`MASS`](https://cran.r-project.org/package=MASS)
- Optional: [`speff2trial`](https://cran.r-project.org/package=speff2trial)
  (ACTG 175 illustration only), [`ranger`](https://cran.r-project.org/package=ranger)
  (cross-fitted random-forest nuisances only)

```r
install.packages(c("quadprog", "MASS"))        # required
install.packages(c("speff2trial", "ranger"))   # optional
```

---

## Quick start

```r
source("harbor.R")     # defines all functions, runs nothing heavy

self_test()            # deterministic self-test of the building blocks

# one small reproducible run (20 replications, conflict b2 in {0, 1})
smoke <- run_conflict_sweep(nsim = 20, bgrid = c(0, 1), seed = 2026)
print(smoke$summary[, c("b2", "Method", "Coverage", "CI_Length", "LengthRatio")])
```

Or from the command line:

```bash
Rscript harbor.R       # runs self_test() + a short smoke test, prints instructions
```

---

## Reproducing the paper

`make_all_outputs()` regenerates every table (as `.csv` and `.tex`) into a
`tables/` directory. The paper's table numbering is noted below.

```r
source("harbor.R")
make_all_outputs(
  run_sims  = TRUE,   # core conflict sweep + stored-fit studies -> Tables 2-5, S2, S3, S6, S7
  run_extra = TRUE,   # small-control/perturbation, overlap, DR grid, curve -> Tables 6-8, S1, S5, S8
  run_ml    = TRUE,   # cross-fitted random forests -> Table S4
  run_real  = TRUE,   # ACTG 175 -> Tables 9-10, S9-S10
  sim_n     = 1000     # Monte Carlo replications per cell
)
```

Approximate runtime at the defaults above: **1–1.5 hours** (core ~40 min,
small-control ~15 min, checks ~10 min, forests ~20 min, ACTG ~5 min).

### Reproduction map

| Call | Produces |
|---|---|
| `run_conflict_sweep(nsim = 1000, seed = 2026)` | Tables 2–5 (main); stored fits |
| `run_z_sensitivity(core)` / `run_objectives(core)` | Tables S2, S3 (reuse stored fits) |
| `run_directional(core)` / `run_misspecified_bound(core)` | Tables S6, S7 (reuse stored fits) |
| `run_small_control_sim(nsim = 500)` | Table 6 (main); Tables S5, S8 |
| `run_overlap_sim(nsim = 300)` | Table 7 (main) |
| `make_curve_table(seed = 2026)` | Table 8 (main) |
| `run_dr_grid(nsim = 300)` / `run_ml_check(nsim = 100)` | Tables S1, S4 |
| `run_real_data(...)` / `run_actg_compatible()` / `run_actg_margin()` | Tables 9–10 (main); S9–S10 |

All seeds are fixed; replications are paired across conflict levels. Failures are
logged per replication and never abort a run (no silent fallbacks). Coverage and
rejection probabilities are reported with their Monte Carlo standard errors.

---

## Key functions

| Function | Role |
|---|---|
| `gen_data()` | Gaussian simulation design (nonlinear control surface, covariate shift, residual conflict) |
| `fit_base()` | Doubly robust base layer; joint parametric sandwich covariance |
| `fit_base_cf()` | Synchronized cross-fitting (glm or ranger) |
| `harbor()` | Full-sample HARBOR / HARBOR-Budget with symmetric or one-sided sets |
| `harbor_split()` | Control-only pilot split procedure with the adaptive guarantee |
| `harbor_weights()` / `harbor_weights_length()` | Control-MSE/effect-MSE QP and length program |
| `harbor_interval()` | Bias-aware interval + trialist metrics (W_H, ESS, VR) |
| `cv_ak()` | Bias-aware fixed-length critical value |
| `robust_map_normal()`, `mac_normal()`, `commensurate_normal()`, `elastic_ttp()`, `test_then_pool()` | Comparators |
| `run_*()` | Study drivers (sweeps, perturbation, overlap, DR grid, ML, ACTG) |
| `write_tabular()` / `write_df_csv()` | LaTeX/CSV output writers |
| `self_test()` | Deterministic correctness checks (closed forms, translation equivariance, …) |

---

## Output files

Generated under `tables/` (git-ignored): `simulation_results.{csv,tex}`,
`extended_results.{csv,tex}`, `metrics.{csv,tex}`, `testing.{csv,tex}`,
`objectives.{csv,tex}`, `z_sensitivity.{csv,tex}`, `directional.{csv,tex}`,
`misspecified_bound.{csv,tex}`, `small_control.{csv,tex}`,
`covariance_perturbation.{csv,tex}`, `testing_by_n0.{csv,tex}`,
`overlap_results.{csv,tex}`, `dr_grid.{csv,tex}`, `ml_check.{csv,tex}`,
`sensitivity_curve.{csv,tex}`, `core_records.csv`, `core_fits.rds`,
`actg175_results.{tex,rds}`, `actg175_week96.{tex,rds}`,
`actg_compatible.{csv,tex}`, `actg_margin.{csv,tex}`, `sessionInfo.txt`.

The `.tex` files contain tabular bodies only; the manuscript supplies captions
and the surrounding table environments.

---

## Citation

If you use this code, please cite the manuscript:

> Jiang, J. (2026). *HARBOR: Honest Adaptive Risk-Bounded Borrowing from
> Multiple Historical Controls in Clinical Trials.* Statistics in Medicine
> (accepted / in press).

See `CITATION.cff` for machine-readable metadata. A DOI will be added here upon
publication.

---

## License

[MIT](LICENSE). Copyright © 2026 Jialiang Jiang.
