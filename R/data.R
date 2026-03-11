#' Simulated GFE panel dataset
#'
#' A balanced panel with N=50 units, T=5 periods, K=2 covariates, and 2 true
#' groups. Generated to test and demonstrate \code{\link{estimate_gfe}}.
#' True slope coefficients are beta_1 = 0.5 and beta_2 = -0.3.
#'
#' @format A tibble with 250 rows and 6 variables:
#' \describe{
#'   \item{id}{Unit identifier (integer, 1--50)}
#'   \item{time}{Time period (integer, 1--5)}
#'   \item{y}{Outcome variable (numeric)}
#'   \item{x1}{First covariate (numeric)}
#'   \item{x2}{Second covariate (numeric)}
#'   \item{true_group}{True group assignment (integer, 1 or 2)}
#' }
#' @source Generated synthetically; see \code{data-raw/make_gfe_sim.R}.
"gfe_sim"
