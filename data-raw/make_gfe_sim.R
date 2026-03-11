# Generate the gfe_sim synthetic panel dataset.
# Run this script once from the package root:
#   source("data-raw/make_gfe_sim.R")
# Requires: usethis, tibble

set.seed(123)
N        <- 50
T_periods <- 5
G_true   <- 2

group_true <- rep(c(1L, 2L), each = N / 2)   # first 25 in group 1, last 25 in group 2

delta      <- matrix(c(rnorm(T_periods), rnorm(T_periods)),
                     nrow = T_periods, ncol = G_true)
beta_true  <- c(0.5, -0.3)

rows <- do.call(rbind, lapply(seq_len(N), function(i) {
  g   <- group_true[i]
  x1  <- rnorm(T_periods)
  x2  <- rnorm(T_periods)
  eps <- rnorm(T_periods, sd = 0.2)
  y   <- delta[, g] + beta_true[1] * x1 + beta_true[2] * x2 + eps
  data.frame(id         = i,
             time       = seq_len(T_periods),
             y          = y,
             x1         = x1,
             x2         = x2,
             true_group = g)
}))

gfe_sim <- tibble::as_tibble(rows)
usethis::use_data(gfe_sim, overwrite = TRUE)
