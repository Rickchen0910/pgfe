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
objective (RSS) is selected.

---

## Installation

### From GitHub (development version)

```r
# install.packages("remotes")
remotes::install_github("yourname/pgfe")   # replace with your GitHub username
```

### From source (local)

```r
# From the parent folder of pgfe/:
install.packages("pgfe", repos = NULL, type = "source")
```

### Dependencies

**Imported automatically:**

| Package | Role |
|---------|------|
| `MASS` | Pseudo-inverse via `ginv()` |
| `furrr` | Parallel simulation (one future per worker) |
| `future` | Parallel backend control |
| `dplyr` | Data manipulation |
| `readr` | CSV I/O for chunk output |
| `stats` | `lm.fit()` for the EM update step |

**Suggested (optional):**

| Package | Role |
|---------|------|
| `ggplot2` | `plot.gfe_result()` and `plot.gfe_bic()` |
| `progressr` | Real-time progress bars |
| `knitr` / `rmarkdown` | Vignettes |
| `testthat` | Test suite |
| `plm` | Panel data utilities used in vignette examples |

---

## Quick Start

```r
library(pgfe)

# Built-in synthetic dataset: N=50, T=5, K=2, G=2 true groups
data(gfe_sim)

Y <- gfe_sim$y
X <- as.matrix(gfe_sim[, c("x1", "x2")])

# (Optional) Enable parallel simulation — recommended for large Nsim
future::plan(future::multisession, workers = 4)

result <- estimate_gfe(
  Y    = Y,
  X    = X,
  N    = 50,   # cross-sectional units
  T    = 5,    # time periods
  K    = 2,    # covariates
  G    = 2,    # number of groups
  Nsim = 100,  # random starts
  seed = 42
)

future::plan(future::sequential)   # always reset when done

print(result)
```

**Example output:**

```
Grouped Fixed Effects Estimator
  Groups: 2  |  N: 50  |  T: 5  |  Nsim: 100
  Spec: homogeneous beta
  Objective (best): 9.495598  [sim 1]

Group 1  (25 units)
                   Estimate         SE          t
  x1                 0.5042     0.0120    42.1249
  x2                -0.2965     0.0118   -25.1692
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
| `Y` | `NT × 1` numeric vector | Outcome variable |
| `X` | `NT × K` numeric matrix | Covariates (no intercept column) |
| `N` | integer | Number of cross-sectional units |
| `T` | integer | Number of time periods |
| `K` | integer | Number of slope covariates |
| `G` | integer | Number of groups to estimate |
| `Nsim` | integer | Number of random-start simulations |

**Tip:** Sort your data by unit, then by time before constructing `Y` and `X`:

```r
library(dplyr)

df_sorted <- df |> arrange(id, time)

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
| `FALSE` | `TRUE` | Shared beta + within (unit FE removed) |
| `TRUE` | `TRUE` | Group-specific beta + within |

### Homogeneous slopes (default)

All groups share the same K slope coefficients. `result$beta` is a K-vector.

```r
result <- estimate_gfe(Y, X, N=50, T=5, K=2, G=2, Nsim=100, seed=42)

coef(result)                       # K-vector: shared beta
result$delta                       # T × G: group-time fixed effects
result$gi                          # N × G binary: group memberships
apply(result$gi, 1, which.max)     # N-vector: group label per unit (1…G)
```

### Heterogeneous slopes

Each group gets its own K slope coefficients. `result$beta` is a K × G matrix.

```r
result_h <- estimate_gfe(
  Y, X, N=50, T=5, K=2, G=2, Nsim=100, seed=42,
  heterogeneous = TRUE
)

coef(result_h)      # K × G matrix: beta[k, g]
result_h$se         # K × G: clustered standard errors
result_h$t_stat     # K × G: t-statistics
```

### Within transformation (individual fixed effects)

`within = TRUE` subtracts each unit's time-mean from Y and X before running
GFE. This removes individual fixed effects, leaving only group-level time
variation in `delta_{g,t}`.

```r
result_w <- estimate_gfe(
  Y, X, N=50, T=5, K=2, G=2, Nsim=100, seed=42,
  within = TRUE
)
```

---

## Parallelism

`estimate_gfe()` uses `furrr::future_map()` internally, dispatching exactly
**one future per worker**. Each worker runs `Nsim / n_workers` simulations
sequentially. Scheduling overhead is O(workers), not O(Nsim).

### Local machine

```r
future::plan(future::multisession, workers = parallel::detectCores() - 1)

result <- estimate_gfe(Y, X, N=70, T=17, K=5, G=2, Nsim=1000, seed=42)

future::plan(future::sequential)   # always reset when done
```

### HPC / compute cluster (SGE/SLURM)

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
saveRDS(result, "result_G2.rds")

future::plan(future::sequential)
```

---

## Progress Reporting

For long runs, use `progressr` for real-time per-worker feedback.

```r
options(progressr.enable = TRUE)
progressr::handlers(progressr::handler_progress(clear = FALSE))

progressr::with_progress({
  p <- progressr::progressor(steps = 1000)
  result <- estimate_gfe(
    Y, X, N=70, T=17, K=5, G=2, Nsim=1000, seed=42,
    .progressor = p
  )
})
```

Progress lines show the worker index, simulation count, and current best
objective:

```
W01  000050/500  obj=0.8412
W02  000050/500  obj=0.9031
W01  000100/500  obj=0.7994
```

### Controlling report frequency

By default, progress is reported approximately 50 times per worker regardless
of `Nsim` (auto-scaling). Override with `progress_every`:

```r
estimate_gfe(..., progress_every = NULL)    # default: ~50 msgs/worker
estimate_gfe(..., progress_every = 1L)     # every simulation
estimate_gfe(..., progress_every = 500L)   # every 500 simulations
```

---

## Extracting and Using Results

```r
# Coefficient estimates
result$beta       # K-vector (homo) or K × G matrix (hetero)
result$delta      # T × G: group-time fixed effects
result$gi         # N × G binary: group memberships
result$se         # clustered SE (same shape as beta)
result$t_stat     # t-statistics (same shape as beta)

# Simulation diagnostics
result$obj_all    # length-Nsim vector of RSS values (NA = failed sim)
result$obj_best   # minimum RSS across all simulations
result$best_idx   # simulation index of the global best
result$beta_all   # Nsim × K (homo) or Nsim × GK (hetero) matrix of all betas

# Group label for each unit
g_hat <- apply(result$gi, 1, which.max)   # N-vector: 1…G

# Convenience methods
coef(result)      # same as result$beta
```

### Compact table — `print()`

```r
print(result)     # Estimate | SE | t, per group
```

### Detailed table with p-values — `summary()`

```r
summary(result)   # Estimate | SE | t | p | significance stars
```

p-values use df = N×T − T − K (homogeneous) or N×T − T − G×K (heterogeneous),
consistent with the clustered SE correction.

### Objective distribution — `plot()`

```r
# Requires ggplot2
p <- plot(result)                           # sorted RSS on log-x axis
ggplot2::ggsave("objectives.png", p, dpi = 300, width = 7, height = 4)
```

A flat left tail means the global minimum was found reliably. A steep curve
suggests increasing `Nsim`.

---

## Disk-Based Chunk Output (Very Large Nsim)

For very large `Nsim` (> 50 000), set `chunk_dir` to write each worker's
results to CSV rather than holding all betas in RAM:

```r
result <- estimate_gfe(
  Y, X, N=70, T=17, K=5, G=2,
  Nsim      = 1000000,
  seed      = 42,
  chunk_dir = "output/chunks"
)
# Files written: output/chunks/chunk_0001.csv, chunk_0002.csv, ...
```

---

## BIC / AIC Model Selection

`G` must be chosen by the user. The package provides `select_gfe_G()` for
data-driven selection via BIC and AIC.

**Key idea:** each G is a separate `estimate_gfe()` call — potentially run on
different machines or at different times. Once all runs are saved, model
selection takes less than a second.

### Workflow

```r
# Step 1 — run once per candidate G (can be spread across jobs / sessions)
for (g in 2:5) {
  res <- estimate_gfe(Y, X, N=50, T=5, K=2, G=g, Nsim=500, seed=42)
  saveRDS(res, sprintf("results/G%d.rds", g))
}

# Step 2 — model selection (fast)
res_list <- lapply(2:5, function(g)
              readRDS(sprintf("results/G%d.rds", g)))

bic <- select_gfe_G(res_list)   # list may be in any order
print(bic)
```

**Example output:**

```
GFE Model Selection (BIC / AIC)
  Reference variance: sig = 0.035038  [from G = 3]
  N = 50, T = 5, NT = 250

    G  n_sims           OBJ  n_params         BIC         AIC
  ----------------------------------------------------------
    2     500       9.49560        12    0.047268    0.039664
    3     500       8.16381        17    0.045811    0.035038 *BIC *AIC

  Optimal G:  BIC -> 3,  AIC -> 3
```

```r
# Plot BIC and AIC curves — requires ggplot2
p <- plot(bic)
ggplot2::ggsave("bic_selection.png", p, dpi = 300, width = 6, height = 4)

# Inspect the winner directly
summary(bic$results[[bic$G_bic]])
```

### BIC formula

The formula follows Bonhomme & Manresa (2015):

```
sigma^2 = RSS_{Gmax} / (NT - p_{Gmax})

BIC(G) = RSS_G / (NT) + sigma^2 * log(NT) * p_G / (NT)
AIC(G) = RSS_G / (NT) + sigma^2           * p_G / (NT)
```

where `p_G = G*T + N*(within) + K*(hetero → G*K, homo → K)`.

`sigma^2` is estimated from the largest G so it serves as a common reference
across all candidate models.

### Other approaches to choosing G

- **Theory-guided:** domain knowledge (e.g. G=2 for convergence clubs in
  growth empirics).
- **Stability check:** compare group assignments and beta estimates across
  different seeds. Stable solutions at different G provide supporting evidence.

---

## Standard Errors

Clustered standard errors use the large-N, large-T sandwich estimator from
Bonhomme and Manresa (2015). The cluster unit is each cross-sectional unit
(its T residuals form one cluster). The finite-sample correction is:

- **Homogeneous:** `N*T / (N*T - T - K)`
- **Heterogeneous:** `N*T / (N*T - T - G*K)`

---

## Replication of Bonhomme and Manresa (2015)

The empirical application in the paper studies the democracy–income
relationship using a balanced panel of N=90 countries over T=7 five-year
periods (1970–2000), with K=2 covariates (lagged democracy, lagged log
income). The data come from Acemoglu, Johnson, Robinson & Yared (2008, AER)
and are bundled in the package as `bm2015`.

### Data

```r
library(pgfe)
library(future)
library(progressr)

data(bm2015)
N  <- length(unique(bm2015$id))     # 90 countries
Tv <- length(unique(bm2015$year))   # 7 periods (1970–2000)
cat(sprintf("Panel: N=%d, T=%d, NT=%d\n", N, Tv, nrow(bm2015)))

Y <- bm2015$dem
X <- as.matrix(bm2015[, c("lag_dem", "lag_linc")])
```

### Appendix Table S.XI — G = 4, Nsim = 100 000

To reproduce the coefficient estimates in **Appendix Table S.XI** of Bonhomme
and Manresa (2015), use G = 4 with at least 100 000 random starts. The
`progressr` handler gives real-time per-worker feedback during the long run:

```r
Nsim <- 100000

options(progressr.enable = TRUE)
progressr::handlers(progressr::handler_progress(
  format = "[:bar] :percent  W:message",
  clear  = FALSE,
  width  = 60
))

future::plan(future::multisession, workers = 5)

progressr::with_progress({
  p <- progressr::progressor(steps = Nsim)   # must match Nsim exactly

  result_g4 <- estimate_gfe(
    Y    = Y,
    X    = X,
    N    = N,
    T    = Tv,
    K    = 2,
    G    = 4,
    Nsim = Nsim,
    seed = 42,
    .progressor = p
  )
})

future::plan(future::sequential)

summary(result_g4)
plot(result_g4)    # objective distribution — flat left tail = good convergence
saveRDS(result_g4, "results/G4.rds")
```

### Model selection — BIC over G = 2 … 6

Run `estimate_gfe()` once per candidate G (each can be a separate job or
session), save the result, then call `select_gfe_G()`:

```r
for (g in 2:6) {
  future::plan(future::multisession, workers = 5)
  progressr::with_progress({
    p   <- progressr::progressor(steps = Nsim)
    res <- estimate_gfe(Y=Y, X=X, N=N, T=Tv, K=2, G=g, Nsim=Nsim,
                        seed=42, .progressor=p)
  })
  future::plan(future::sequential)
  saveRDS(res, sprintf("results/G%d.rds", g))
}

# Model selection (instantaneous once all RDS files exist)
res_list <- lapply(2:6, function(g) readRDS(sprintf("results/G%d.rds", g)))
bic      <- select_gfe_G(res_list)
print(bic)
plot(bic)

# Inspect the BIC-optimal result
summary(bic$results[[bic$G_bic]])
```

---

## Package Structure

```
pgfe/
├── DESCRIPTION
├── NAMESPACE
├── LICENSE / LICENSE.md
├── R/
│   ├── estimate_gfe.R   # core estimator: estimate_gfe(), run_single_sim()
│   ├── utils.R          # internal helpers: build_gitot, assign_groups,
│   │                    #   compute_clustered_se, within_demean
│   ├── methods.R        # S3 methods: print, summary, coef, plot (gfe_result)
│   ├── select_gfe.R     # BIC/AIC model selection: select_gfe_G(),
│   │                    #   print.gfe_bic(), plot.gfe_bic()
│   ├── data.R           # documentation for gfe_sim and bm2015 datasets
│   └── zzz.R            # globalVariables() declarations
├── data/
│   ├── gfe_sim.rda      # synthetic panel: N=50, T=5, K=2, G=2
│   └── bm2015.rda       # BM2015 replication data: N=90, T=7, K=2
├── data-raw/
│   ├── make_gfe_sim.R   # script that generated gfe_sim
│   └── make_bm2015.R    # script that generated bm2015
├── man/                 # auto-generated documentation (roxygen2)
├── tests/testthat/
│   ├── helper.R         # enforces future::sequential for all tests
│   ├── test-estimate_gfe.R
│   └── test-select_gfe.R
└── vignettes/
    └── gfe-quickstart.Rmd
```

---

## Citation

If you use this package, please cite the original paper:

```bibtex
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
