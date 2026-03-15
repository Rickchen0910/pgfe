# =============================================================================
# utils.R
# GFE Estimator — Internal Helper Functions
# =============================================================================

#' Within-demean Y and X by unit means (individual fixed effects pre-processing)
#'
#' Subtracts each unit's time-mean from Y and from each column of X.
#'
#' When used with GFE this removes individual fixed effects:
#' the group fixed effects delta_{g,t} then capture only group-time variation
#' above the unit mean, not the overall unit level.
#'
#' @param Y  NT x 1 numeric vector (outcome, stacked unit-by-unit).
#' @param X  NT x K numeric matrix (covariates, same stacking order).
#' @param N  Integer. Number of cross-sectional units.
#' @param T  Integer. Number of time periods.
#' @param K  Integer. Number of slope covariates.
#' @return List with elements Y (NT x 1) and X (NT x K), both demeaned.
#' @noRd
within_demean <- function(Y, X, N, T, K) {
  Y_mat <- matrix(Y, nrow = T, ncol = N)                          # T x N
  Y_bar <- matrix(colMeans(Y_mat), nrow = T, ncol = N, byrow = TRUE)
  Y_dm  <- as.vector(Y_mat - Y_bar)                               # back to NT x 1

  X_dm <- do.call(rbind, lapply(seq_len(N), function(i) {
    X_i <- X[((i - 1) * T + 1):(i * T), , drop = FALSE]   # T x K
    X_i - matrix(colMeans(X_i), nrow = T, ncol = K, byrow = TRUE)
  }))

  list(Y = Y_dm, X = X_dm)
}

# -----------------------------------------------------------------------------

#' Build the NT x GT group-indicator (gitot) matrix
#'
#' For each unit i, the block kron(diag(T), gi[i,]) stacks T copies of the
#' G-vector group indicator, one per time period. This gives the NT x GT
#' block-diagonal design matrix for the group fixed effects.
#'
#' @param gi    N x G binary matrix of group memberships (row-sums = 1).
#' @param N     Integer. Number of cross-sectional units.
#' @param T     Integer. Number of time periods.
#' @param G     Integer. Number of groups.
#' @return NT x GT numeric matrix.
#' @noRd
build_gitot <- function(gi, N, T, G) {
  do.call(rbind, lapply(seq_len(N), function(i) {
    kronecker(diag(T), matrix(gi[i, ], nrow = 1))  # T x GT block for unit i
  }))
}

# -----------------------------------------------------------------------------

#' Build the NT x GK heterogeneous covariate block (Xgi)
#'
#' For each unit i and time t, the block kron(X_i, gi[i,]) interacts the
#' T x K covariate matrix with the unit's G-vector group indicator.
#' This allows each group to have its own K slope coefficients.
#'
#' @param X  NT x K numeric matrix (covariates).
#' @param gi N x G binary group-membership matrix.
#' @param N  Integer. Number of cross-sectional units.
#' @param T  Integer. Number of time periods.
#' @param K  Integer. Number of slope covariates.
#' @param G  Integer. Number of groups.
#' @return NT x GK numeric matrix (Kronecker product, column-major).
#' @noRd
build_xgi <- function(X, gi, N, T, K, G) {
  do.call(rbind, lapply(seq_len(N), function(i) {
    X_i    <- X[((i - 1) * T + 1):(i * T), , drop = FALSE]  # T x K
    gi_row <- matrix(gi[i, ], nrow = 1)                       # 1 x G
    kronecker(X_i, gi_row)                                     # T x KG
  }))
}

# -----------------------------------------------------------------------------

#' Assign each unit to its optimal group (EM assignment step)
#'
#' For each group g, computes the unit-level residual sum of squares (RSS)
#' when unit i is assigned to group g. Assigns each unit to the group that
#' minimises its RSS.
#'
#' Supports both homogeneous (shared beta) and heterogeneous (per-group beta) models.
#'
#' @param Y           NT x 1 numeric vector (outcome).
#' @param X           NT x K numeric matrix (covariates).
#' @param beta        Homogeneous: length-K numeric vector.
#'                    Heterogeneous: K x G numeric matrix (col g = beta_g).
#' @param delta_mat   T x G numeric matrix (group-time fixed effects).
#' @param N           Integer. Number of units.
#' @param T           Integer. Number of time periods.
#' @param G           Integer. Number of groups.
#' @param heterogeneous Logical. When TRUE, beta is K x G; use beta[, g] per group.
#' @return List with:
#'   \item{gi}{N x G binary group-membership matrix.}
#'   \item{gi_auxaux}{N x G matrix of RSS values per group.}
#' @noRd
assign_groups <- function(Y, X, beta, delta_mat, N, T, G, heterogeneous = FALSE) {
  gi_auxaux <- matrix(0, nrow = N, ncol = G)

  for (g in seq_len(G)) {
    beta_g <- if (heterogeneous) beta[, g] else beta   # K-vector in both cases

    U  <- (Y - X %*% beta_g - rep(delta_mat[, g], times = N))^2
    RU <- matrix(U, nrow = T, ncol = N) |> t()   # N x T
    gi_auxaux[, g] <- rowSums(RU)                 # N x 1 RSS per unit for group g
  }

  gi <- matrix(0L, nrow = N, ncol = G)
  best_g <- apply(gi_auxaux, 1, which.min)        # length N, values in 1..G
  for (i in seq_len(N)) gi[i, best_g[i]] <- 1L

  # Rescue empty groups: move worst-fitting unit from largest group into each empty group.
  group_sizes  <- colSums(gi)
  empty_groups <- which(group_sizes == 0L)
  for (g in empty_groups) {
    biggest    <- which.max(colSums(gi))
    candidates <- which(gi[, biggest] == 1L)
    victim     <- candidates[which.max(gi_auxaux[candidates, biggest])]
    gi[victim, biggest] <- 0L
    gi[victim, g]       <- 1L
  }

  list(gi = gi, gi_auxaux = gi_auxaux)
}

# -----------------------------------------------------------------------------

#' Compute clustered standard errors (large-N, large-T asymptotics)
#'
#' Builds the block-diagonal sandwich covariance matrix Omega (NT x NT), where
#' block i = e_i e_i' (T x T), and e_i is the T-vector of residuals for unit i.
#' Returns standard errors and t-statistics for the slope coefficients only.
#'
#' For homogeneous models: returns K-vectors (se_beta, t_stat).
#' For heterogeneous models: returns K x G matrices (se_beta, t_stat).
#'
#' @param Y           NT x 1 numeric vector (outcome).
#' @param Xtot        NT x (GT+K) or NT x (GT+GK) design matrix.
#' @param par_final   Coefficient vector: delta_vec then beta_vec.
#' @param N           Integer. Number of units.
#' @param T           Integer. Number of time periods.
#' @param K           Integer. Number of slope covariates.
#' @param G           Integer. Number of groups.
#' @param heterogeneous Logical. When TRUE, extracts G*K beta SEs -> K x G matrix.
#' @return List with:
#'   \item{se_beta}{K-vector (homo) or K x G matrix (hetero).}
#'   \item{t_stat}{K-vector (homo) or K x G matrix (hetero).}
#' @noRd
compute_clustered_se <- function(Y, Xtot, par_final, N, T, K, G,
                                 heterogeneous = FALSE) {
  ei    <- Y - Xtot %*% par_final
  Rei   <- matrix(ei, nrow = T, ncol = N) |> t()   # N x T residual matrix

  # Sandwich meat: Σᵢ (Xᵢ'eᵢ)(Xᵢ'eᵢ)' — avoids allocating the N*T × N*T Omega matrix.
  # Memory cost is O(p²) where p = GT + K, versus O(N²T²) for the dense approach.
  p    <- ncol(Xtot)
  meat <- matrix(0, nrow = p, ncol = p)
  for (i in seq_len(N)) {
    idx   <- ((i - 1L) * T + 1L):(i * T)
    xi_ei <- t(Xtot[idx, , drop = FALSE]) %*% Rei[i, ]   # p × 1
    meat  <- meat + tcrossprod(xi_ei)
  }

  # Robustness: LAPACK dgesdd (divide-and-conquer SVD used inside ginv) can
  # fail with error code 1 when the matrix is extremely ill-conditioned —
  # e.g. when G >= 3 and one group contains very few units, making G*T
  # group-time columns nearly linearly dependent.  In that case we fall back
  # to a ridge-regularised inverse: solve(X'X + eps*I) via QR decomposition.
  # eps = sqrt(machine_eps) * max(|diag(X'X)|) is tiny relative to the large
  # diagonal entries, so the bias in the SE is negligible in practice.
  XtX     <- t(Xtot) %*% Xtot
  XtX_inv <- tryCatch(
    MASS::ginv(XtX),
    error = function(e) {
      message(
        "  [NOTE] MASS::ginv SVD failed (LAPACK dgesdd error code 1).\n",
        "         Falling back to ridge-regularised inverse for SE computation.\n",
        "         This is expected when G >= 3 and one group is very small."
      )
      eps <- sqrt(.Machine$double.eps) * max(abs(diag(XtX)))
      solve(XtX + eps * diag(nrow(XtX)))
    }
  )
  V <- XtX_inv %*% meat %*% XtX_inv

  n_beta <- if (heterogeneous) G * K else K
  V <- V * (N * T) / (N * T - T - n_beta)

  std_cluster <- sqrt(diag(V))

  if (heterogeneous) {
    se_vec  <- std_cluster[(G * T + 1):(G * T + G * K)]   # length G*K
    se_mat  <- matrix(se_vec, nrow = G, ncol = K) |> t()  # K x G

    beta_vec <- par_final[(G * T + 1):(G * T + G * K)]
    beta_mat <- matrix(beta_vec, nrow = G, ncol = K) |> t()  # K x G
    t_mat    <- beta_mat / se_mat

    list(se_beta = se_mat, t_stat = t_mat)
  } else {
    se_beta <- std_cluster[(G * T + 1):(G * T + K)]
    t_stat  <- par_final[(G * T + 1):(G * T + K)] / se_beta

    list(se_beta = se_beta, t_stat = t_stat)
  }
}
