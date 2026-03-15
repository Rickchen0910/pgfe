# Preprocess the Bonhomme & Manresa (2015) replication dataset.
#
# Source: Acemoglu, Johnson, Robinson & Yared (2008, AER) five-year democracy
# panel, distributed via the Econometrica replication archive for Bonhomme &
# Manresa (2015).
#
# Preprocessing follows GFE_code.do and GFE_estimates.m from the original
# replication package:
#   - Keep the balanced subsample (samplebalancefe == 1)
#   - Create 5-year lags within each country
#   - Drop the initial period (1970) after lagging
#
# Run once from the package root:
#   source("data-raw/make_bm2015.R")
#
# Requires: haven, dplyr, usethis

path_dta <- "/Users/apple/Desktop/Literature/GFE/Bonhomme_Manresa_codes/Application/5yearpanel.dta"

raw <- haven::read_dta(path_dta) |> haven::zap_labels()

cat("Raw data: ", nrow(raw), "rows,", ncol(raw), "columns\n")
cat("Variables:", paste(names(raw), collapse = ", "), "\n")

bm2015 <- raw |>
  dplyr::filter(samplebalancefe == 1, year >= 1970) |>
  dplyr::arrange(code_numeric, year) |>
  dplyr::group_by(code_numeric) |>
  dplyr::mutate(
    lag_dem  = dplyr::lag(fhpolrigaug),
    lag_linc = dplyr::lag(lrgdpch)
  ) |>
  dplyr::ungroup() |>
  dplyr::filter(!is.na(lag_dem), !is.na(lag_linc)) |>
  dplyr::transmute(
    id       = as.integer(code_numeric),
    year     = as.integer(year),
    country  = as.character(code),
    dem      = fhpolrigaug,
    lag_dem  = lag_dem,
    lag_linc = lag_linc
  ) |>
  dplyr::arrange(id, year)

N  <- length(unique(bm2015$id))
Tv <- length(unique(bm2015$year))
cat(sprintf("bm2015: N = %d countries, T = %d periods, NT = %d rows\n", N, Tv, nrow(bm2015)))
cat("Years:", paste(sort(unique(bm2015$year)), collapse = ", "), "\n")

stopifnot(nrow(bm2015) == N * Tv)          # balanced panel
stopifnot(!anyNA(bm2015[, c("dem", "lag_dem", "lag_linc")]))

usethis::use_data(bm2015, overwrite = TRUE)
