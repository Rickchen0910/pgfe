# =============================================================================
# methods.R
# S3 methods for objects of class "gfe_result"
# =============================================================================

# Null-coalescing operator (internal)
`%||%` <- function(a, b) if (!is.null(a)) a else b

# Internal: p-values from t-statistics.
# df = N*T - T - n_beta, consistent with the finite-sample correction applied
# in compute_clustered_se (which multiplies V by N*T / (N*T - T - n_beta)).
.gfe_pval <- function(t_stat, df) 2 * stats::pt(-abs(t_stat), df = df)

.gfe_stars <- function(p) {
  ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.1, "*", "")))
}

# Internal: print one block of K coefficients; p_g = NULL for compact mode.
.print_coef_block <- function(beta_g, se_g, t_g, p_g = NULL) {
  K      <- length(beta_g)
  vnames <- names(beta_g) %||% paste0("x", seq_len(K))
  if (is.null(p_g)) {
    cat(sprintf("  %-14s %10s %10s %10s\n", "", "Estimate", "SE", "t"))
    for (k in seq_len(K))
      cat(sprintf("  %-14s %10.4f %10.4f %10.4f\n",
                  vnames[k], beta_g[k], se_g[k], t_g[k]))
  } else {
    stars_g <- .gfe_stars(p_g)
    cat(sprintf("  %-14s %10s %10s %10s %10s\n",
                "", "Estimate", "SE", "t", "p"))
    for (k in seq_len(K)) {
      p_fmt <- if (is.na(p_g[k]))   "        NA" else
               if (p_g[k] < 0.001) "    <0.001" else
               sprintf("%10.4f", p_g[k])
      cat(sprintf("  %-14s %10.4f %10.4f %10.4f %s  %s\n",
                  vnames[k], beta_g[k], se_g[k], t_g[k], p_fmt, stars_g[k]))
    }
    cat("  Signif. codes:  0.01 '***'  0.05 '**'  0.1 '*'\n")
  }
}

# =============================================================================

#' Print method for GFE results
#'
#' Displays a compact table of slope coefficients, standard errors, and
#' t-statistics. For p-values and significance stars use
#' \code{\link{summary.gfe_result}}.
#'
#' @param x   A \code{gfe_result} object from \code{\link{estimate_gfe}}.
#' @param ... Ignored.
#' @return Invisibly returns \code{x}.
#' @export
print.gfe_result <- function(x, ...) {
  cat("Grouped Fixed Effects Estimator\n")
  cat(sprintf("  Groups: %d  |  N: %d  |  T: %d  |  Nsim: %d\n",
              x$G, x$N, x$T, x$Nsim))
  cat(sprintf("  Spec: %s%s\n",
              if (x$heterogeneous) "heterogeneous beta" else "homogeneous beta",
              if (x$within) " + within" else ""))
  cat(sprintf("  Objective (best): %.6f  [sim %d]\n\n", x$obj_best, x$best_idx))

  g_hat <- apply(x$gi, 1, which.max)
  for (g in seq_len(x$G)) {
    n_g <- sum(g_hat == g)
    cat(sprintf("Group %d  (%d units)\n", g, n_g))
    if (n_g <= 1L) { cat("  [degenerate -- skipped]\n\n"); next }
    beta_g <- if (x$heterogeneous) x$beta[, g] else x$beta
    se_g   <- if (x$heterogeneous) x$se[, g]   else x$se
    t_g    <- if (x$heterogeneous) x$t_stat[, g] else x$t_stat
    .print_coef_block(beta_g, se_g, t_g)
    cat("\n")
    if (!x$heterogeneous) break
  }
  invisible(x)
}

#' Summary method for GFE results
#'
#' Prints a detailed coefficient table with clustered standard errors,
#' t-statistics, two-sided p-values, and significance stars, plus simulation
#' diagnostics. p-values use df = N*T - T - K (homogeneous) or
#' N*T - T - G*K (heterogeneous), consistent with the finite-sample SE
#' correction applied in \code{estimate_gfe}.
#'
#' @param object A \code{gfe_result} object from \code{\link{estimate_gfe}}.
#' @param ...    Ignored.
#' @return Invisibly returns \code{object}.
#' @export
summary.gfe_result <- function(object, ...) {
  x  <- object
  df <- x$N * x$T - x$T - (if (x$heterogeneous) x$G * x$K else x$K)

  cat("Grouped Fixed Effects Estimator\n")
  cat(strrep("=", 66), "\n")
  cat(sprintf("  %-30s %s\n", "Coefficient type:",
              if (x$heterogeneous) "Heterogeneous (per-group)" else "Homogeneous (shared)"))
  cat(sprintf("  %-30s %s\n", "Individual FE (within):",
              if (x$within) "Yes" else "No"))
  cat(sprintf("  %-30s %d\n", "Groups (G):",  x$G))
  cat(sprintf("  %-30s %d\n", "Units (N):",   x$N))
  cat(sprintf("  %-30s %d\n", "Periods (T):", x$T))
  cat(sprintf("  %-30s %d\n", "Obs (NT):",    x$N * x$T))
  cat(sprintf("  %-30s %d / %d\n", "Simulations (succeeded):",
              sum(!is.na(x$obj_all)), x$Nsim))
  cat(sprintf("  %-30s %.6f  [sim %d]\n", "Objective (best RSS):",
              x$obj_best, x$best_idx))
  cat(strrep("-", 66), "\n")
  cat("  Clustered SEs, large-N large-T asymptotics\n\n")

  g_hat <- apply(x$gi, 1, which.max)
  for (g in seq_len(x$G)) {
    n_g <- sum(g_hat == g)
    cat(sprintf("Group %d  (%d units)\n", g, n_g))
    if (n_g <= 1L) { cat("  [degenerate -- slopes unidentified]\n\n"); next }
    beta_g <- if (x$heterogeneous) x$beta[, g] else x$beta
    se_g   <- if (x$heterogeneous) x$se[, g]   else x$se
    t_g    <- if (x$heterogeneous) x$t_stat[, g] else x$t_stat
    p_g    <- .gfe_pval(t_g, df)
    .print_coef_block(beta_g, se_g, t_g, p_g)
    cat("\n")
    if (!x$heterogeneous) break
  }
  cat(strrep("=", 66), "\n")
  invisible(x)
}

#' Extract coefficients from GFE results
#'
#' @param object A \code{gfe_result} object from \code{\link{estimate_gfe}}.
#' @param ...    Ignored.
#' @return K-vector (homogeneous) or K x G matrix (heterogeneous).
#' @export
coef.gfe_result <- function(object, ...) object$beta

#' Plot the distribution of GFE objective values
#'
#' Plots sorted objective (RSS) values across all simulations on a log x-axis.
#' A flat left tail indicates the global minimum has been reliably found;
#' a steep curve suggests increasing \code{Nsim}.
#'
#' Requires the \pkg{ggplot2} package (listed in \code{Suggests}).
#'
#' @param x   A \code{gfe_result} object from \code{\link{estimate_gfe}}.
#' @param ... Ignored.
#' @return A \code{ggplot} object, invisibly. Assign to save without printing.
#' @export
plot.gfe_result <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plot.gfe_result(). ",
         "Install it with: install.packages('ggplot2')", call. = FALSE)

  obj_valid <- x$obj_all[!is.na(x$obj_all)]
  n_ok      <- length(obj_valid)

  plot_df <- data.frame(rank = seq_len(n_ok), obj = sort(obj_valid))

  model_tag <- paste0(
    "G", x$G,
    if (x$heterogeneous) ", heterogeneous" else "",
    if (x$within)        ", within"        else ""
  )
  y_lo <- min(obj_valid) - 0.0005
  y_hi <- stats::quantile(obj_valid, 0.99)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$rank, y = .data$obj)) +
    ggplot2::geom_line(colour = "steelblue", linewidth = 0.8) +
    ggplot2::scale_x_log10(
      labels = function(v) format(v, big.mark = ",", scientific = FALSE)
    ) +
    ggplot2::scale_y_continuous(limits = c(y_lo, y_hi)) +
    ggplot2::labs(
      x        = "Simulation rank (log scale, sorted by objective)",
      y        = "Objective (RSS)",
      title    = sprintf("GFE Objective Distribution: %s, Nsim = %d",
                         model_tag, x$Nsim),
      subtitle = sprintf("%d simulations succeeded  |  best RSS = %.6f  [sim %d]",
                         n_ok, x$obj_best, x$best_idx)
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = "grey40")
    )

  print(p)
  invisible(p)
}
