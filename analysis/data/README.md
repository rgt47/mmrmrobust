# Data Directory

This project is a Monte Carlo simulation study. It uses no
participant-level or external data. Every file in
`derived_data/` is simulated output written by a driver script
in `analysis/scripts/`, and `analysis/report/report.Rmd` reads
these files directly instead of refitting the models at render
time.

## Directory structure

```
data/
├── raw_data/
│   └── references/   Source PDFs (guidelines, papers) checked
│                     while writing the manuscript; not data
├── derived_data/     Saved simulation output (.rds)
└── README.md
```

## Derived data (`derived_data/`)

| File | Generating script | Design | Seed |
|------|-------------------|--------|------|
| `sim_08.rds` | `run_sim_08.R` | delta = -0.45, kappa in {0.3, 0.5, 0.7, 1, 1.5, 2, 3}, 1000 replicates per kappa | 20260310 |
| `sim_08_null.rds` | `run_sim_08_null.R` | delta = 0, kappa = 1, 1000 replicates | 20260320 |
| `sim_08_null_ar1.rds` | `run_sim_08_null_ar1.R` | delta = 0, kappa = 1, 1000 replicates, adds the opt-in AR(1)-residual common-intercept fit | 20260330 |

All three scripts call `RNGkind("L'Ecuyer-CMRG")` and
`set.seed()` once, then run `run_simulation_parallel()` from
`analysis/scripts/sim_mmrm_linearity.R`, which gives each job
its own RNG substream. The data-generating model and the fitted
models are documented in that file and in the report's Methods.

Each `.rds` file is a list with:

- `res`: one row per replicate, with `kappa`, `rep`, and for
  each model prefix (`slope`, `slope_c`, `cat`, and `slope_c_ar1`
  in the AR(1) file) the columns `_est`, `_se`, `_pval`, and
  `_conv`. Estimates and SEs are on the 18-month scale.
- `summary`: in `sim_08.rds` and `sim_08_null.rds`, one row
  per kappa from `summarize_results()` (bias, empirical and
  model-based SE, power, coverage, convergence, and Monte Carlo
  SEs; under the null, `*_power` is the type I error rate). In
  `sim_08_null_ar1.rds`, one row per model with `model`,
  `n_conv`, `type1`, `emp_se`, `mean_se`, and `mcse_type1`.
- `run_info` (files written after 2026-11-19 only): cores, job
  partition, seed, R version, and `sessionInfo()`.

## Regenerating

From the `mmrmrobust` package root, inside the project's locked
environment (Docker image plus `renv.lock`):

```
Rscript analysis/scripts/run_sim_08.R
Rscript analysis/scripts/run_sim_08_null.R
Rscript analysis/scripts/run_sim_08_null_ar1.R
```

The main design took about 0.3 s per replicate on one core in
a timed trial on 2026-11-23, so roughly 35 minutes serial for
7,000 replicates (the header of `run_sim_08.R` gives an older,
higher estimate). Results regenerated outside the locked
environment may differ slightly from the saved files; see the
report's Reproducibility statement. Overwriting any of these
files changes the numbers in the report.
