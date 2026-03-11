# pgfe: Grouped Fixed Effects Estimator for Panel Data

An R package implementing the **Grouped Fixed Effects (GFE)** estimator for
panel data models with unobserved group heterogeneity, as proposed by Bonhomme
and Manresa (2015, *Econometrica*).

> Bonhomme, S. and Manresa, E. (2015). Grouped Patterns of Heterogeneity in
> Panel Data. *Econometrica*, 83(3), 1147–1184.
> <https://doi.org/10.3982/ECTA11319>

---

## What is the GFE estimator?

In many panel data applications, units (countries, firms, individuals) fall
into a small number of latent groups that share common time patterns. Standard
fixed effects models impose a separate intercept for every unit, which is
often too flexible and ignores this structure.

The GFE estimator jointly:
1. **Assigns** each cross-sectional unit to one of *G* latent groups.
2. **Estimates** group-time fixed effects `delta_{g,t}` that capture each
   group's common time path.
3. **Estimates** slope coefficients `beta` (shared across groups, or
   group-specific).

The algorithm alternates between an **update step** (OLS given group
assignments) and an **assignment step** (assign each unit to the group that
minimises its residual sum of squares) until convergence. This is repeated
`Nsim` times from independent random starts; the solution with the lowest
objective function value is selected.

---

## Installation

### From GitHub (development version)

```r
# install.packages("remotes")
remotes::install_github("yourname/pgfe")
```

### From source (local)

```r
# From the parent folder of pgfe/:
install.packages("pgfe", repos = NULL, type = "source")
```

### Dependencies

The following packages are installed automatically:

| Package | Role |
|---------|------|
| `MASS` | Pseudo-inverse via `ginv()` |
| `furrr` | Parallel simulation (one future per worker) |
| `future` | Parallel backend control |
| `dplyr` | Data manipulation |
| `purrr` | Functional iteration |
| `readr` | CSV I/O for chunk output |
| `stats` | `lm.fit()` for the EM update step |

---

## Quick Start

```r
library(pgfe)

# Load the built-in synthetic dataset
# N=50 units, T=5 periods, K=2 covariates, G=2 true groups
data(gfe_sim)

# Prepare inputs
Y <- gfe_sim$y
X <- as.matrix(gfe_sim[, c("x1", "x2")])

# (Optional) Enable parallel simulation — strongly recommended for large Nsim
future::plan(future::multisession, workers = 4)

# Run the GFE estimator
result <- estimate_gfe(
  Y    = Y,
  X    = X,
  N    = 50,   # number of cross-sectional units
  T    = 5,    # number of time periods
  K    = 2,    # number of covariates
  G    = 2,    # number of groups
  Nsim = 100,  # number of random starts
  seed = 42
)

# Reset to sequential when done
future::plan(future::sequential)

# Print results
print(result)
```

**Example output:**

```
Grouped Fixed Effects Estimator
  Groups: 2  |  N: 50  |  T: 5  |  Nsim: 100
  Spec: homogeneous beta
  Objective (best): 9.312847  [sim 17]

Group 1  (25 units)
  Variable        Estimate         SE          t
  x1                0.4987       0.0312      15.98
  x2               -0.3012       0.0287     -10.49

```

---

## Data Format

The estimator expects data **stacked by unit, then by time period**:

```
Unit 1, period 1
Unit 1, period 2
...
Unit 1, period T
Unit 2, period 1
...
Unit N, period T
```

| Argument | Type | Description |
|----------|------|-------------|
| `Y` | `NT x 1` numeric vector | Outcome variable |
| `X` | `NT x K` numeric matrix | Covariates (no intercept column) |
| `N` | integer | Number of cross-sectional units |
| `T` | integer | Number of time periods |
| `K` | integer | Number of slope covariates |
| `G` | integer | Number of groups to estimate |
| `Nsim` | integer | Number of random-start simulations |

**Tip:** Make sure your data is sorted by unit, then by time before creating
`Y` and `X`. A typical preparation from a long-format tibble:

```r
library(dplyr)

df_sorted <- df |>
  arrange(id, time)

Y <- df_sorted$outcome
X <- as.matrix(df_sorted[, c("x1", "x2", "x3")])
```

---

## Model Specifications

`estimate_gfe()` supports four combinations of two flags:

| `heterogeneous` | `within` | Model |
|-----------------|----------|-------|
| `FALSE` (default) | `FALSE` (default) | Shared beta, no individual FE |
| `TRUE` | `FALSE` | Group-specific beta, no individual FE |
| `FALSE` | `TRUE` | Shared beta + individual FE (within) |
| `TRUE` | `TRUE` | Group-specific beta + individual FE |

### Homogeneous slopes (default)

All groups share the same K slope coefficients. `result$beta` is a K-vector.

```r
result <- estimate_gfe(Y, X, N=50, T=5, K=2, G=2, Nsim=100, seed=42)

coef(result)          # K-vector: shared beta
result$delta          # T x G matrix: group-time FEs
result$gi             # N x G binary: group memberships
apply(result$gi, 1, which.max)   # N-vector: group label per unit (1 or 2)
```

### Heterogeneous slopes

Each group gets its own K slope coefficients. `result$beta` is a K x G matrix.

```r
result_h <- estimate_gfe(
  Y, X, N=50, T=5, K=2, G=2, Nsim=100, seed=42,
  heterogeneous = TRUE
)

coef(result_h)        # K x G matrix: beta[k, g] = covariate k, group g
result_h$se           # K x G matrix: clustered standard errors
result_h$t_stat       # K x G matrix: t-statistics
```

### Within transformation (individual fixed effects)

Setting `within = TRUE` subtracts each unit's time-mean from Y and X before
running GFE. This removes individual fixed effects, so the group-time effects
`delta_{g,t}` capture only group-level time variation above the unit mean.
Equivalent to the Frisch-Waugh-Lovell within transformation.

```r
result_w <- estimate_gfe(
  Y, X, N=50, T=5, K=2, G=2, Nsim=100, seed=42,
  within = TRUE
)
```

---

## Parallelism

The function uses `furrr::future_map()` internally, dispatching exactly
**one future per worker**. Each worker runs `Nsim / n_workers` simulations
sequentially. This keeps scheduling overhead at O(n_workers) regardless of
how large Nsim is.

### Local machine

```r
future::plan(future::multisession, workers = parallel::detectCores() - 1)

result <- estimate_gfe(Y, X, N=70, T=17, K=5, G=2, Nsim=1000, seed=42)

future::plan(future::sequential)   # always reset when done
```

### HPC / compute cluster (SGE/SLURM)

Set `future::plan()` in your job script before loading the package:

```bash
#!/bin/bash
#$ -pe smp 8
#$ -l h_vmem=4G

Rscript run_gfe.R
```

```r
# run_gfe.R
future::plan(future::multisession, workers = 8)
library(pgfe)

result <- estimate_gfe(Y, X, N=70, T=17, K=5, G=2, Nsim=10000, seed=42)
saveRDS(result, "result_G2_Nsim10000.rds")

future::plan(future::sequential)
```

---

## Progress Reporting

For long runs, use `progressr` to get real-time progress per worker:

```r
# Enable progress in non-interactive sessions (Rscript / HPC)
options(progressr.enable = TRUE)
progressr::handlers(progressr::handler_progress(clear = FALSE))

progressr::with_progress({
  p <- progressr::progressor(steps = 200)
  result <- estimate_gfe(
    Y, X, N=70, T=17, K=5, G=2, Nsim=200, seed=42,
    .progressor = p
  )
})
```

Each worker reports progress lines like:
```
W01 001/025  obj=0.8412
W02 001/025  obj=0.9031
W01 002/025  obj=0.7994
...
```

---

## Disk-Based Chunk Output (Very Large Nsim)

For very large `Nsim` (e.g. 1 000 000), set `chunk_dir` to write each
worker's results to CSV rather than keeping all betas in RAM. The master
process reads the CSVs after all workers finish to reconstruct `obj_all`
and `beta_all`.

```r
result <- estimate_gfe(
  Y, X, N=70, T=17, K=5, G=2,
  Nsim     = 1000000,
  seed     = 42,
  chunk_dir = "output/chunks"
)
# Files created: output/chunks/chunk_0001.csv, chunk_0002.csv, ...
```

When `chunk_dir = NULL` (default), all results are returned in memory —
suitable for Nsim up to ~50 000.

---

## Extracting and Using Results

```r
# Best-simulation results
result$beta      # slope coefficients (K-vector or K x G matrix)
result$delta     # group-time fixed effects (T x G)
result$gi        # group membership matrix (N x G, binary)
result$se        # clustered standard errors (same shape as beta)
result$t_stat    # t-statistics (same shape as beta)

# Simulation diagnostics
result$obj_all   # objective value for each of the Nsim simulations (NA = failed)
result$obj_best  # minimum objective (= best simulation)
result$best_idx  # which simulation index had the lowest objective
result$beta_all  # all betas: Nsim x K (homo) or Nsim x GK (hetero)

# Group assignments as a vector
g_hat <- apply(result$gi, 1, which.max)   # N-vector: group label 1..G

# Convenience methods
coef(result)      # same as result$beta
summary(result)   # prints brief summary then full print()
```

---

## Standard Errors

Clustered standard errors are computed using the large-N, large-T sandwich
estimator from Bonhomme and Manresa (2015). The cluster is at the unit level
(each unit's T residuals form one cluster). The degrees-of-freedom correction
is:

- **Homogeneous:** `N*T / (N*T - T - K)`
- **Heterogeneous:** `N*T / (N*T - T - G*K)`

---

## Replication of Bonhomme and Manresa (2015)

The original application studies the Gini-GDP relationship using a panel of
N=70 countries over T=17 time periods with K=5 covariates and G=2 groups.
The dataset (`final1_6.dta`) is from the *Econometrica* replication archive.

```r
library(haven)
library(dplyr)
library(pgfe)

# Load Stata dataset
df <- haven::read_dta("data/final1_6.dta") |>
  arrange(country_id, year)

Y <- df$gdp
X <- as.matrix(df[, c("lag_gdp", "lag_gini_disp", "lag_gini_disp_sq",
                        "lag_pl_i", "lag_inv_to_gdp")])

future::plan(future::multisession, workers = 8)

result <- estimate_gfe(
  Y    = Y,
  X    = X,
  N    = 70,
  T    = 17,
  K    = 5,
  G    = 2,
  Nsim = 100,
  seed = 42
)

future::plan(future::sequential)

print(result)
```

Expected output (matches paper Table II):

```
Grouped Fixed Effects Estimator
  Groups: 2  |  N: 70  |  T: 17  |  Nsim: 100
  Spec: homogeneous beta
  Objective (best): 0.866xxx  [sim xx]

Group 1  (53 units)
  Variable        Estimate         SE          t
  lag_gdp           0.3980       0.0xxx       x.xx
  lag_gini_disp     0.2770       0.0xxx       x.xx
  ...
```

---

## Choosing G

The number of groups G must be specified by the user. Common approaches:

1. **BIC-based selection:** Run `estimate_gfe()` for G = 1, 2, 3, ... and
   select the G that minimises a BIC-like criterion.
2. **Theory-guided:** Use domain knowledge to motivate a small G (e.g. G=2
   for convergence clubs in growth empirics).
3. **Stability check:** Confirm that group assignments and beta estimates
   are stable across different seeds.

---

## Package Structure

```
pgfe/
├── DESCRIPTION
├── NAMESPACE
├── LICENSE / LICENSE.md
├── R/
│   ├── estimate_gfe.R   # main estimator (estimate_gfe, run_single_sim)
│   ├── utils.R          # internal helpers (build_gitot, assign_groups, ...)
│   ├── methods.R        # S3 methods: print, summary, coef
│   ├── data.R           # documentation for gfe_sim dataset
│   └── zzz.R            # globalVariables() declaration
├── data/
│   └── gfe_sim.rda      # synthetic panel (N=50, T=5, K=2, G=2)
├── data-raw/
│   └── make_gfe_sim.R   # script that generated gfe_sim
├── man/                 # auto-generated documentation
├── tests/testthat/
│   ├── helper.R
│   └── test-estimate_gfe.R
└── vignettes/
    └── gfe-quickstart.Rmd
```

---

## Citation

If you use this package, please cite the original paper:

```
@article{bonhomme2015,
  author  = {Bonhomme, St\'{e}phane and Manresa, Elena},
  title   = {Grouped Patterns of Heterogeneity in Panel Data},
  journal = {Econometrica},
  year    = {2015},
  volume  = {83},
  number  = {3},
  pages   = {1147--1184},
  doi     = {10.3982/ECTA11319}
}
```

---

## License

MIT © 2026 Binzhi Chen
