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

#' Bonhomme & Manresa (2015) replication dataset
#'
#' Balanced panel of democracy and income for 90 countries over 7 five-year
#' periods (1970--2000), as used in the empirical application of Bonhomme and
#' Manresa (2015, \emph{Econometrica}). The outcome is the Freedom House
#' Political Rights Index and the covariates are its own 5-year lag and
#' lagged log real GDP per capita.
#'
#' Data are pre-sorted by \code{id} then \code{year} and ready to pass
#' directly to \code{\link{estimate_gfe}}.
#'
#' @format A data frame with 630 rows (90 countries × 7 periods) and
#'   6 variables:
#' \describe{
#'   \item{id}{Country identifier (integer)}
#'   \item{year}{Five-year period (integer: 1970, 1975, 1980, 1985, 1990, 1995, 2000)}
#'   \item{country}{ISO-style country code (character)}
#'   \item{dem}{Freedom House Political Rights Index, rescaled to \eqn{[0,1]}
#'     where 1 = most democratic (numeric)}
#'   \item{lag_dem}{Democracy index lagged one five-year period (numeric)}
#'   \item{lag_linc}{Log real GDP per capita (PPP) lagged one five-year period
#'     (numeric)}
#' }
#' @source Acemoglu, D., Johnson, S., Robinson, J.A. and Yared, P. (2008).
#'   Income and Democracy. \emph{American Economic Review}, 98(3), 808--842.
#'   Distributed as supplementary data for Bonhomme and Manresa (2015).
#'   Preprocessed from \code{5yearpanel.dta}; see
#'   \code{data-raw/make_bm2015.R}.
#'   \doi{10.3982/ECTA11319}
"bm2015"
