# =============================================================================
# select_gfe.R
# BIC/AIC model selection across candidate G values.
# =============================================================================

# Internal: effective parameter count for one gfe_result (returns double).
# n_params = G*T  +  N (if within)  +  G*K (if heterogeneous) or K (homo)
.n_params <- function(r) {
  r$G * r$T +
    (if (r$within)        r$N         else 0) +
    (if (r$heterogeneous) r$G * r$K   else r$K)
}

#' Select the number of groups G via BIC/AIC
#'
#' Given a list of pre-computed \code{\link{estimate_gfe}} results (one per
#' candidate G), computes BIC and AIC information criteria and returns the
#' optimal G for each.
#'
#' \strong{Workflow}: run \code{estimate_gfe()} separately for each G (saving
#' with \code{saveRDS()}), then pass all results to this function:
#'
#' \preformatted{
#' # Step 1 — can be spread across sessions
#' for (g in 2:6) {
#'   res <- estimate_gfe(Y, X, N=50, T=5, K=2, G=g, Nsim=500)
#'   saveRDS(res, sprintf("results/G\%d.rds", g))
#' }
#'
#' # Step 2 — fast (seconds)
#' res_list <- lapply(2:6, function(g)
#'               readRDS(sprintf("results/G\%d.rds", g)))
#' bic <- select_gfe_G(res_list)
#' print(bic)
#' plot(bic)
#' }
#'
#' \strong{BIC formula} (Bonhomme & Manresa 2015 style):
#' \deqn{
#'   \hat\sigma^2 = \text{RSS}_{G_{\max}} / (NT - p_{G_{\max}}), \quad
#'   \text{BIC}(G) = \frac{\text{RSS}_G}{NT} +
#'     \hat\sigma^2 \frac{\ln(NT) \cdot p_G}{NT}
#' }
#' where \eqn{p_G = GT + N \cdot \mathbf{1}[\text{within}] +
#' K \cdot (G \cdot \mathbf{1}[\text{hetero}] + \mathbf{1}[\text{homo}])}.
#' The reference variance \eqn{\hat\sigma^2} is estimated from the largest G
#' so that it is a consistent (if over-fit) estimate used uniformly across G.
#'
#' @param results  A list of \code{gfe_result} objects, one per candidate G.
#'   The list may be in any order and may be named or unnamed; G is read from
#'   \code{result$G}.  All results must share the same \code{N}, \code{T},
#'   and \code{K}.  At least two distinct G values are required.
#' @param ...      Ignored.
#'
#' @return An object of class \code{"gfe_bic"} (a list) with components:
#' \describe{
#'   \item{bic_table}{A \code{data.frame} with columns \code{G}, \code{n_sims},
#'     \code{OBJ}, \code{n_params}, \code{BIC}, \code{AIC}, sorted by G.}
#'   \item{G_bic}{Integer. G selected by BIC.}
#'   \item{G_aic}{Integer. G selected by AIC.}
#'   \item{sig}{Numeric. Reference variance estimate (from largest G).}
#'   \item{G_ref}{Integer. G used to estimate \code{sig}.}
#'   \item{results}{List of \code{gfe_result} objects, sorted by G.}
#' }
#'
#' @seealso \code{\link{estimate_gfe}}, \code{\link{print.gfe_bic}},
#'   \code{\link{plot.gfe_bic}}
#' @export
select_gfe_G <- function(results, ...) {
  # --- validation -----------------------------------------------------------
  if (!is.list(results) || length(results) < 2L)
    stop("`results` must be a list of at least 2 gfe_result objects.", call. = FALSE)
  if (!all(vapply(results, inherits, logical(1L), "gfe_result")))
    stop("All elements of `results` must be gfe_result objects from estimate_gfe().",
         call. = FALSE)

  N_vals <- vapply(results, `[[`, numeric(1L), "N")
  T_vals <- vapply(results, `[[`, numeric(1L), "T")
  K_vals <- vapply(results, `[[`, numeric(1L), "K")
  if (length(unique(N_vals)) > 1L || length(unique(T_vals)) > 1L ||
      length(unique(K_vals)) > 1L)
    stop("All results must share the same N, T, and K. ",
         sprintf("Found: N=%s, T=%s, K=%s.",
                 paste(unique(N_vals), collapse="/"),
                 paste(unique(T_vals), collapse="/"),
                 paste(unique(K_vals), collapse="/")),
         call. = FALSE)

  G_vals <- vapply(results, `[[`, numeric(1L), "G")
  if (length(unique(G_vals)) < length(G_vals))
    stop("Duplicate G values found: ", paste(sort(G_vals), collapse=", "),
         ". Each G must appear exactly once.", call. = FALSE)

  # --- sort by G ------------------------------------------------------------
  ord     <- order(G_vals)
  results <- results[ord]
  G_vals  <- G_vals[ord]

  # --- compute information criteria -----------------------------------------
  NT       <- results[[1L]]$N * results[[1L]]$T
  np_vals  <- vapply(results, .n_params, numeric(1L))
  obj_vals <- vapply(results, `[[`, numeric(1L), "obj_best")

  ref    <- results[[length(results)]]           # largest G
  df_ref <- NT - .n_params(ref)
  if (df_ref <= 0L)
    stop("Reference model (G=", ref$G, ") has non-positive degrees of freedom ",
         "(df = ", df_ref, "). Reduce Gmax or increase NT.", call. = FALSE)
  sig    <- ref$obj_best / df_ref

  bic_vals <- obj_vals / NT + sig * log(NT) * np_vals / NT
  aic_vals <- obj_vals / NT + sig            * np_vals / NT

  bic_table <- data.frame(
    G        = G_vals,
    n_sims   = vapply(results, `[[`, numeric(1L), "Nsim"),
    OBJ      = obj_vals,
    n_params = np_vals,
    BIC      = bic_vals,
    AIC      = aic_vals,
    stringsAsFactors = FALSE
  )

  # --- return ---------------------------------------------------------------
  structure(
    list(
      bic_table = bic_table,
      G_bic     = G_vals[which.min(bic_vals)],
      G_aic     = G_vals[which.min(aic_vals)],
      sig       = sig,
      G_ref     = ref$G,
      results   = results
    ),
    class = "gfe_bic"
  )
}

#' Print method for GFE model selection results
#'
#' Displays BIC/AIC table with optimal G highlighted.
#'
#' @param x   A \code{gfe_bic} object from \code{\link{select_gfe_G}}.
#' @param ... Ignored.
#' @return Invisibly returns \code{x}.
#' @export
print.gfe_bic <- function(x, ...) {
  tbl <- x$bic_table
  NT  <- tbl$OBJ[1L] / (tbl$BIC[1L] - x$sig * log(tbl$n_params[1L] / (tbl$G[1L])))
  # NT is easier to recover directly
  r1  <- x$results[[1L]]
  NT  <- r1$N * r1$T

  cat("GFE Model Selection (BIC / AIC)\n")
  cat(sprintf("  Reference variance: sig = %.6f  [from G = %d]\n",
              x$sig, x$G_ref))
  cat(sprintf("  N = %d, T = %d, NT = %d\n\n", r1$N, r1$T, NT))

  # header
  cat(sprintf("  %3s  %6s  %12s  %8s  %10s  %10s\n",
              "G", "n_sims", "OBJ", "n_params", "BIC", "AIC"))
  cat("  ", strrep("-", 58), "\n", sep = "")
  for (i in seq_len(nrow(tbl))) {
    tag <- paste0(
      if (tbl$G[i] == x$G_bic) " *BIC" else "     ",
      if (tbl$G[i] == x$G_aic) " *AIC" else ""
    )
    cat(sprintf("  %3d  %6d  %12.6f  %8d  %10.6f  %10.6f%s\n",
                tbl$G[i], tbl$n_sims[i], tbl$OBJ[i],
                tbl$n_params[i], tbl$BIC[i], tbl$AIC[i], tag))
  }
  cat("\n")
  cat(sprintf("  Optimal G:  BIC -> %d,  AIC -> %d\n", x$G_bic, x$G_aic))
  invisible(x)
}

#' Plot BIC and AIC curves from GFE model selection
#'
#' Plots BIC and AIC against G. A vertical dashed line marks the BIC-optimal G.
#' The returned \code{ggplot} object can be further customised or saved with
#' \code{ggplot2::ggsave()}.
#'
#' Requires the \pkg{ggplot2} package (listed in \code{Suggests}).
#'
#' @param x   A \code{gfe_bic} object from \code{\link{select_gfe_G}}.
#' @param ... Ignored.
#' @return A \code{ggplot} object, invisibly.
#' @export
plot.gfe_bic <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plot.gfe_bic(). ",
         "Install it with: install.packages('ggplot2')", call. = FALSE)

  tbl <- x$bic_table

  # long format for two-line plot
  plot_df <- rbind(
    data.frame(G = tbl$G, value = tbl$BIC, criterion = "BIC",
               stringsAsFactors = FALSE),
    data.frame(G = tbl$G, value = tbl$AIC, criterion = "AIC",
               stringsAsFactors = FALSE)
  )

  r1 <- x$results[[1L]]

  p <- ggplot2::ggplot(plot_df,
         ggplot2::aes(x = .data$G, y = .data$value,
                      colour = .data$criterion,
                      shape  = .data$criterion)) +
    ggplot2::geom_vline(xintercept = x$G_bic,
                        linetype = "dashed", colour = "grey60", linewidth = 0.6) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 3) +
    ggplot2::scale_colour_manual(
      values = c(BIC = "steelblue", AIC = "#E07B54"),
      name   = "Criterion"
    ) +
    ggplot2::scale_shape_manual(
      values = c(BIC = 16L, AIC = 17L),
      name   = "Criterion"
    ) +
    ggplot2::scale_x_continuous(breaks = tbl$G) +
    ggplot2::labs(
      x        = "Number of groups (G)",
      y        = "Information criterion",
      title    = "GFE Model Selection: BIC and AIC",
      subtitle = sprintf(
        "N = %d, T = %d  |  BIC selects G = %d,  AIC selects G = %d",
        r1$N, r1$T, x$G_bic, x$G_aic
      )
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = "grey40"),
      legend.position = "top"
    )

  print(p)
  invisible(p)
}
