# pgfe — Claude Code Project Configuration

## Project
R package implementing the Grouped Fixed Effects (GFE) estimator for panel data
(Bonhomme & Manresa, 2015, *Econometrica*).
Author: Binzhi Chen, PhD student, University of Essex (bc25911@essex.ac.uk)
Status: Active development (v0.1.0) — PhD Chapter 1.

## Collaboration Rules
- **Plan-first**: enter plan mode for all non-trivial tasks; wait for explicit approval.
- **Contractor mode** after approval: work autonomously; return only at ambiguity or a genuine decision point.
- **Early sessions**: check in more frequently until the workflow is familiar.
- **Rigor**: structured, precise, correct — never cut corners for speed.
- **Memory**: actively save decisions, corrections, and patterns to `~/.claude/projects/…/memory/`.

## R Package Standards
- Follow standard R package conventions (DESCRIPTION, NAMESPACE, roxygen2).
- All exported functions: complete roxygen2 documentation. Internal functions: `@noRd`.
- NAMESPACE is managed by `devtools::document()` — do not edit manually.
- Run `devtools::check()` before marking any feature complete.
- Tests in `tests/testthat/` using testthat edition 3.
- Prefer base R or established tidyverse; avoid adding new dependencies without good reason.
- When adding a package used at run-time, add it to `Imports` in DESCRIPTION and add an
  `importFrom` line in the roxygen tag of the function that uses it.

## Parallel Computing Rules
- The backend is user-controlled via `future::plan()` before calling `estimate_gfe()`.
- Never hardcode worker count; always use `future::nbrOfWorkers()`.
- Tests must run sequentially (enforced via `tests/testthat/helper.R`).
- Any new parallel code must be validated under both `future::sequential` and
  `future::multisession` plans before being considered correct.

## Visuals (Publication Standard)
- All plots must be publication-ready: clean axes, informative labels, journal-quality fonts.
- Use `ggplot2` with `theme_minimal()` or a custom clean theme; no base-R graphics for output.
- Figures for papers: 300 dpi, appropriate aspect ratio, no unnecessary gridlines or chartjunk.

## Build & Test Commands
```r
devtools::load_all()    # load package for interactive dev
devtools::document()    # regenerate NAMESPACE + man/
devtools::test()        # run all tests
devtools::check()       # full R CMD check (target: 0 errors, 0 warnings)
```

## Key Files
```
R/estimate_gfe.R   Core EM algorithm + furrr/future parallel simulation wrapper
R/utils.R          Internal helpers: within_demean, build_gitot, build_xgi,
                   assign_groups, compute_clustered_se
R/methods.R        S3 methods: print, summary, coef for gfe_result objects
R/data.R           Documentation for gfe_sim synthetic dataset
tests/testthat/    Unit tests (always run under sequential plan via helper.R)
vignettes/         User guides (gfe-quickstart.Rmd)
```

## Key Design Decisions (record additions here)
- Batch-level parallelism: one future per worker, sequential EM loop inside each worker.
  Rationale: minimal scheduling overhead for many short-lived EM simulations.
- Sandwich SE uses unit-by-unit meat accumulation (no dense N*T × N*T Omega matrix).
  Rationale: O(N²T²) memory of dense Omega is impractical for Monte Carlo / large panels.
- Chunk-mode disk output (`chunk_dir`) for Nsim > ~50,000 to keep master RAM bounded.
