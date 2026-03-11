# =============================================================================
# methods.R
# S3 methods for objects of class "gfe_result"
# =============================================================================

#' Print method for GFE results
#'
#' Displays a formatted table of slope coefficients, standard errors, and
#' t-statistics for each group, along with summary information.
#'
#' @param x   A \code{gfe_result} object from \code{\link{estimate_gfe}}.
#' @param ... Ignored.
#' @return Invisibly returns \code{x}.
#' @export
print.gfe_result <- function(x, ...) {
  G <- x$G
  K <- x$K
  cat("Grouped Fixed Effects Estimator\n")
  cat(sprintf("  Groups: %d  |  N: %d  |  T: %d  |  Nsim: %d\n",
              G, x$N, x$T, x$Nsim))
  cat(sprintf("  Spec: %s%s\n",
              if (x$heterogeneous) "heterogeneous beta" else "homogeneous beta",
              if (x$within) " + within" else ""))
  cat(sprintf("  Objective (best): %.6f  [sim %d]\n\n", x$obj_best, x$best_idx))

  g_hat <- apply(x$gi, 1, which.max)
  for (g in seq_len(G)) {
    n_g <- sum(g_hat == g)
    cat(sprintf("Group %d  (%d units)\n", g, n_g))
    if (n_g <= 1L) {
      cat("  [degenerate group -- skipped]\n\n")
      next
    }
    beta_g <- if (x$heterogeneous) x$beta[, g] else x$beta
    se_g   <- if (x$heterogeneous) x$se[, g]   else x$se
    t_g    <- if (x$heterogeneous) x$t_stat[, g] else x$t_stat
    cat(sprintf("  %-14s %10s %10s %10s\n", "Variable", "Estimate", "SE", "t"))
    for (k in seq_len(K)) {
      vname <- rownames(x$beta)[k] %||% paste0("x", k)
      cat(sprintf("  %-14s %10.4f %10.4f %10.4f\n",
                  vname, beta_g[k], se_g[k], t_g[k]))
    }
    cat("\n")
    if (!x$heterogeneous) break   # homogeneous: one shared beta, print once
  }
  invisible(x)
}

#' Summary method for GFE results
#'
#' Prints a brief summary of the GFE estimation results.
#'
#' @param object A \code{gfe_result} object from \code{\link{estimate_gfe}}.
#' @param ...    Ignored.
#' @return Invisibly returns \code{object}.
#' @export
summary.gfe_result <- function(object, ...) {
  cat(sprintf("GFE summary: G=%d, Nsim=%d, obj_best=%.6f\n",
              object$G, object$Nsim, object$obj_best))
  cat(sprintf("Simulations succeeded: %d / %d\n",
              sum(!is.na(object$obj_all)), object$Nsim))
  print(object)
  invisible(object)
}

#' Extract coefficients from GFE results
#'
#' @param object A \code{gfe_result} object from \code{\link{estimate_gfe}}.
#' @param ...    Ignored.
#' @return K-vector (homogeneous) or K x G matrix (heterogeneous).
#' @export
coef.gfe_result <- function(object, ...) object$beta

# Null-coalescing operator (internal)
`%||%` <- function(a, b) if (!is.null(a)) a else b
