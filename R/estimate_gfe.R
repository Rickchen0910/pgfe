# =============================================================================
# estimate_gfe.R
# GFE Estimator — Core EM Algorithm and Parallel Simulation Wrapper
# =============================================================================

#' Run one GFE simulation from a random group initialisation
#'
#' Implements the EM-style alternating optimisation loop (while deltapar > 0).
#' Each call corresponds to one iteration of Matlab's \code{parfor jsim = 1:Nsim}.
#'
#' Supports both homogeneous (shared beta, scalar K) and heterogeneous (per-group
#' beta, matrix K x G) model specifications.
#'
#' @param Y  NT x 1 numeric vector (outcome, stacked by unit).
#' @param X  NT x K numeric matrix (covariates, stacked by unit).
#' @param N  Integer. Number of cross-sectional units.
#' @param T  Integer. Number of time periods.
#' @param K  Integer. Number of slope covariates.
#' @param G  Integer. Number of groups.
#' @param .build_gitot   Function object passed from estimate_gfe (worker-safe).
#' @param .assign_groups Function object passed from estimate_gfe (worker-safe).
#' @param heterogeneous  Logical. When TRUE, use group-specific beta (K x G).
#' @param .build_xgi     Function object passed when heterogeneous=TRUE.
#' @return List(beta_vec, delta_vec, obj), or NULL on SVD failure.
#' @noRd
run_single_sim <- function(Y, X, N, T, K, G,
                           .build_gitot, .assign_groups,
                           heterogeneous = FALSE, .build_xgi = NULL) {

  n_beta_params <- if (heterogeneous) G * K else K

  # Random initialisation: guarantee every group gets at least one unit
  gi <- matrix(0L, nrow = N, ncol = G)
  seed_units <- sample.int(N, G)          # one distinct unit per group
  for (g in seq_len(G)) gi[seed_units[g], g] <- 1L
  remaining <- setdiff(seq_len(N), seed_units)
  for (i in remaining) gi[i, sample.int(G, 1)] <- 1L

  par_init <- numeric(G * T + n_beta_params)
  deltapar <- 1
  iter     <- 0L
  max_iter <- 500L
  tol      <- 1e-8

  par_new   <- par_init
  delta_vec <- numeric(G * T)
  beta_new  <- if (heterogeneous) matrix(0, nrow = K, ncol = G) else numeric(K)
  gitot     <- matrix(0, nrow = N * T, ncol = G * T)
  Xtot      <- matrix(0, nrow = N * T, ncol = G * T + n_beta_params)

  while (deltapar > tol) {

    iter <- iter + 1L
    if (iter > max_iter) {
      message(sprintf(
        "  [WARNING] EM did not converge after %d iterations (deltapar=%.2e)",
        max_iter, deltapar))
      break
    }

    gitot <- .build_gitot(gi, N, T, G)

    if (heterogeneous) {
      Xgi  <- .build_xgi(X, gi, N, T, K, G)
      Xtot <- cbind(gitot, Xgi)
    } else {
      Xtot <- cbind(gitot, X)
    }

    par_new <- tryCatch({
      coefs <- lm.fit(Xtot, as.vector(Y))$coefficients
      coefs[is.na(coefs)] <- 0
      coefs
    }, error = function(e) NULL)
    if (is.null(par_new)) return(NULL)

    delta_vec <- par_new[seq_len(G * T)]
    delta_mat <- matrix(delta_vec, nrow = G, ncol = T) |> t()   # T x G

    if (heterogeneous) {
      beta_new <- matrix(par_new[(G * T + 1):(G * T + G * K)],
                         nrow = G, ncol = K) |> t()   # K x G
    } else {
      beta_new <- par_new[(G * T + 1):(G * T + K)]
    }

    gi <- .assign_groups(Y, X, beta_new, delta_mat, N, T, G,
                         heterogeneous = heterogeneous)$gi

    deltapar <- sqrt(sum((par_new - par_init)^2))
    par_init <- par_new
  }

  obj <- sum((Y - Xtot %*% par_new)^2)

  list(
    beta_vec  = as.vector(beta_new),
    delta_vec = delta_vec,
    obj       = obj
  )
}

# -----------------------------------------------------------------------------

#' Estimate Grouped Fixed Effects (GFE)
#'
#' Runs \code{Nsim} independent EM simulations with batch-level parallelism:
#' exactly one future is dispatched per worker, and each worker runs
#' \code{Nsim / n_workers} simulations sequentially inside its future.
#'
#' Set a parallel backend with \code{future::plan()} before calling this
#' function to enable parallelism. The default sequential plan works correctly
#' but uses only one core.
#'
#' @param Y         NT x 1 numeric vector (outcome, stacked by unit then time).
#' @param X         NT x K numeric matrix (covariates, stacked identically).
#' @param N         Integer. Number of cross-sectional units.
#' @param T         Integer. Number of time periods.
#' @param K         Integer. Number of slope covariates.
#' @param G         Integer. Number of groups.
#' @param Nsim      Integer. Number of random-start simulations.
#' @param seed      Integer. Global RNG seed for reproducibility (default 42).
#' @param chunk_dir Character or NULL. When provided, each worker writes its
#'   results to a CSV in this directory and returns only its local-best result —
#'   keeping master RAM small for very large Nsim. When NULL, workers return all
#'   results in memory (fine for Nsim <= ~50 000).
#' @param heterogeneous Logical. When TRUE, each group gets its own K slope
#'   coefficients (K x G matrix). Default FALSE (shared K-vector).
#' @param within    Logical. When TRUE, demean Y and X by unit means before
#'   running GFE (removes individual fixed effects). Default FALSE.
#' @param progress_every Integer or \code{NULL} (default). Number of simulations
#'   between consecutive progress reports inside each worker. \code{NULL}
#'   auto-scales to target approximately 50 messages per worker:
#'   \code{max(1L, ceiling(batch_size / 50L))}, where
#'   \code{batch_size = ceiling(Nsim / n_workers)}.  This means small runs
#'   (batch_size <= 50) report every simulation, while large runs report much
#'   less often, reducing IPC overhead. Override with e.g. \code{1L} for
#'   per-simulation reporting or \code{Inf} to suppress worker messages.
#' @param .progressor A \code{\link[progressr]{progressor}} object for real-time
#'   progress reporting, or NULL (default). Create one with
#'   \code{progressr::progressor(steps = Nsim)} inside a
#'   \code{progressr::with_progress()} call.
#' @return An object of class \code{"gfe_result"}, a list with elements:
#'   \item{beta}{K-vector (homo) or K x G matrix (hetero) of slope estimates.}
#'   \item{delta}{T x G matrix of group-time fixed effects.}
#'   \item{gi}{N x G binary group-membership matrix.}
#'   \item{se}{K-vector (homo) or K x G matrix (hetero) of clustered SEs.}
#'   \item{t_stat}{K-vector (homo) or K x G matrix (hetero) of t-statistics.}
#'   \item{obj_all}{Nsim-length vector of objective values (NA = failed sim).}
#'   \item{obj_best}{Scalar: minimum objective across all simulations.}
#'   \item{best_idx}{Integer: simulation index of the global best.}
#'   \item{beta_all}{Nsim x K (homo) or Nsim x GK (hetero) matrix of all betas.}
#'   \item{heterogeneous}{Logical flag.}
#'   \item{within}{Logical flag.}
#'   \item{N, T, K, G, Nsim}{Dimensions for use in print/summary methods.}
#' @importFrom furrr future_map furrr_options
#' @importFrom future nbrOfWorkers
#' @importFrom dplyr select starts_with
#' @importFrom readr write_csv read_csv
#' @importFrom stats lm.fit
#' @examples
#' \donttest{
#'   data(gfe_sim)
#'   future::plan(future::multisession, workers = 2)
#'   result <- estimate_gfe(
#'     Y = gfe_sim$y, X = as.matrix(gfe_sim[, c("x1", "x2")]),
#'     N = 50, T = 5, K = 2, G = 2, Nsim = 20, seed = 42
#'   )
#'   print(result)
#'   future::plan(future::sequential)
#' }
#' @export
estimate_gfe <- function(Y, X, N, T, K, G, Nsim, seed = 42, chunk_dir = NULL,
                         heterogeneous = FALSE, within = FALSE,
                         progress_every = NULL, .progressor = NULL) {

  set.seed(seed)

  if (within) {
    dm    <- within_demean(Y, X, N, T, K)
    Y_use <- dm$Y
    X_use <- dm$X
  } else {
    Y_use <- Y
    X_use <- X
  }

  n_beta_params <- if (heterogeneous) G * K else K

  # Capture helpers as locals so furrr serialises them to each worker process.
  .bg <- build_gitot
  .ag <- assign_groups
  .rs <- run_single_sim
  .bx <- build_xgi
  .p  <- .progressor

  if (!is.null(chunk_dir))
    dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)

  n_workers   <- future::nbrOfWorkers()
  batch_size  <- ceiling(Nsim / n_workers)
  batch_seeds <- sample.int(.Machine$integer.max, n_workers)
  pe <- if (is.null(progress_every)) {
    max(1L, as.integer(ceiling(batch_size / 50L)))
  } else {
    max(1L, as.integer(progress_every))
  }

  batch_results <- furrr::future_map(
    seq_len(n_workers),
    function(w) {
      set.seed(batch_seeds[w])
      sim_start <- (w - 1L) * batch_size + 1L
      sim_end   <- min(w * batch_size, Nsim)
      n_batch   <- sim_end - sim_start + 1L
      if (n_batch <= 0L) return(NULL)

      objs       <- numeric(n_batch)
      betas      <- matrix(NA_real_, nrow = n_batch, ncol = n_beta_params)
      best_local <- NULL
      best_obj   <- Inf

      for (j in seq_len(n_batch)) {
        res <- .rs(Y_use, X_use, N, T, K, G,
                   .build_gitot   = .bg,
                   .assign_groups = .ag,
                   heterogeneous  = heterogeneous,
                   .build_xgi     = .bx)
        if (!is.null(res)) {
          objs[j]    <- res$obj
          betas[j, ] <- res$beta_vec
          if (res$obj < best_obj) {
            best_obj   <- res$obj
            best_local <- res
          }
        } else {
          objs[j]    <- NA_real_
          betas[j, ] <- NA_real_
        }

        if (!is.null(.p) && (j %% pe == 0L || j == n_batch)) {
          obj_str <- if (!is.null(res)) sprintf("%.4f", res$obj) else "FAIL"
          .p(amount  = if (j %% pe != 0L) j %% pe else pe,
             message = sprintf("W%02d %6d/%d  obj=%s", w, j, n_batch, obj_str))
        }
      }

      n_ok <- sum(!is.na(objs))
      message(sprintf(
        "  [Worker %2d/%2d] %d sims done, %d failed, best_obj = %.6f (PID %d)",
        w, n_workers, n_ok, n_batch - n_ok, best_obj, Sys.getpid()))

      if (!is.null(chunk_dir)) {
        beta_cols           <- matrix(betas, nrow = n_batch)
        colnames(beta_cols) <- paste0("beta_", seq_len(n_beta_params))
        chunk_df <- data.frame(global_sim = seq(sim_start, sim_end),
                               obj        = objs,
                               beta_cols,
                               check.names = FALSE)
        readr::write_csv(chunk_df,
                         file.path(chunk_dir, sprintf("chunk_%04d.csv", w)))
        list(best = best_local)
      } else {
        list(best  = best_local,
             objs  = objs,
             betas = betas)
      }
    },
    .options = furrr::furrr_options(seed = NULL, stdout = NA)
  )

  batch_results <- Filter(Negate(is.null), batch_results)
  if (length(batch_results) == 0L) stop("All simulations failed.")

  batch_objs  <- vapply(batch_results,
                        function(x) if (is.null(x$best)) Inf else x$best$obj,
                        numeric(1L))
  best_batch  <- batch_results[[which.min(batch_objs)]]$best
  beta_vec_final  <- best_batch$beta_vec
  delta_final     <- best_batch$delta_vec

  if (!is.null(chunk_dir)) {
    chunk_files <- sort(list.files(chunk_dir,
                                   pattern    = "^chunk_.*\\.csv$",
                                   full.names = TRUE))
    all_chunks  <- do.call(rbind, lapply(chunk_files,
                                        readr::read_csv, show_col_types = FALSE))
    all_chunks  <- all_chunks[order(all_chunks$global_sim), ]
    obj_all     <- all_chunks$obj
    beta_all    <- as.matrix(
                     dplyr::select(all_chunks, dplyr::starts_with("beta_")))
    best_idx    <- all_chunks$global_sim[which.min(obj_all)]
  } else {
    obj_all     <- unlist(lapply(batch_results, `[[`, "objs"),  use.names = FALSE)
    beta_all    <- do.call(rbind, lapply(batch_results, `[[`, "betas"))
    best_idx    <- which.min(obj_all)
  }

  delta_mat_approx <- matrix(delta_final, nrow = G, ncol = T) |> t()   # T x G

  if (heterogeneous) {
    beta_approx <- matrix(beta_vec_final, nrow = G, ncol = K) |> t()  # K x G
  } else {
    beta_approx <- beta_vec_final   # K-vector
  }

  gi_final    <- assign_groups(Y_use, X_use, beta_approx, delta_mat_approx, N, T, G,
                               heterogeneous = heterogeneous)$gi
  gitot_final <- build_gitot(gi_final, N, T, G)

  if (heterogeneous) {
    Xgi_final  <- build_xgi(X_use, gi_final, N, T, K, G)
    Xtot_final <- cbind(gitot_final, Xgi_final)
  } else {
    Xtot_final <- cbind(gitot_final, X_use)
  }

  # Final lm.fit: ensures beta is algebraically consistent with gi_final
  par_final_raw <- lm.fit(Xtot_final, as.vector(Y_use))$coefficients
  par_final_raw[is.na(par_final_raw)] <- 0

  delta_final_consistent <- par_final_raw[seq_len(G * T)]
  delta_mat_final        <- matrix(delta_final_consistent, nrow = G, ncol = T) |> t()

  if (heterogeneous) {
    beta_final <- matrix(par_final_raw[(G * T + 1):(G * T + G * K)],
                         nrow = G, ncol = K) |> t()   # K x G
  } else {
    beta_final <- par_final_raw[(G * T + 1):(G * T + K)]   # K-vector
  }

  se_out <- compute_clustered_se(Y_use, Xtot_final, par_final_raw, N, T, K, G,
                                 heterogeneous = heterogeneous)

  result <- list(
    beta          = beta_final,
    delta         = delta_mat_final,
    gi            = gi_final,
    se            = se_out$se_beta,
    t_stat        = se_out$t_stat,
    obj_all       = obj_all,
    obj_best      = min(obj_all, na.rm = TRUE),
    best_idx      = best_idx,
    beta_all      = beta_all,
    heterogeneous = heterogeneous,
    within        = within,
    N             = N,
    T             = T,
    K             = K,
    G             = G,
    Nsim          = Nsim
  )
  class(result) <- "gfe_result"
  result
}
