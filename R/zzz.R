# Suppress R CMD check NOTE "no visible binding for global variable"
# These are column names used in NSE contexts inside estimate_gfe() (readr/dplyr).
utils::globalVariables(c(
  "global_sim", "obj", ".data", "rank"
))
