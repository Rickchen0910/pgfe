test_that("select_gfe_G returns correct structure and BIC winner", {
  data(gfe_sim, package = "pgfe")
  r2 <- estimate_gfe(
    Y = gfe_sim$y, X = as.matrix(gfe_sim[, c("x1", "x2")]),
    N = 50, T = 5, K = 2, G = 2, Nsim = 20, seed = 42
  )
  r3 <- estimate_gfe(
    Y = gfe_sim$y, X = as.matrix(gfe_sim[, c("x1", "x2")]),
    N = 50, T = 5, K = 2, G = 3, Nsim = 20, seed = 42
  )

  bic <- select_gfe_G(list(r3, r2))   # intentionally unordered

  expect_s3_class(bic, "gfe_bic")
  expect_equal(nrow(bic$bic_table), 2L)
  # table is sorted by G
  expect_equal(bic$bic_table$G, c(2L, 3L))
  # BIC and AIC must be finite
  expect_true(all(is.finite(bic$bic_table$BIC)))
  expect_true(all(is.finite(bic$bic_table$AIC)))
  # optimal G fields must be one of the candidate G values
  expect_true(bic$G_bic %in% c(2L, 3L))
  expect_true(bic$G_aic %in% c(2L, 3L))
  # G_ref is the largest G
  expect_equal(bic$G_ref, 3L)
  # results list sorted and length matches
  expect_length(bic$results, 2L)
  expect_equal(bic$results[[1L]]$G, 2L)
  expect_equal(bic$results[[2L]]$G, 3L)
})

test_that("select_gfe_G errors on mismatched N/T/K", {
  data(gfe_sim, package = "pgfe")
  r2 <- estimate_gfe(
    Y = gfe_sim$y, X = as.matrix(gfe_sim[, c("x1", "x2")]),
    N = 50, T = 5, K = 2, G = 2, Nsim = 10, seed = 1
  )
  # Manually tamper with N to simulate a mismatch
  r2_bad      <- r2
  r2_bad$N    <- 99L
  class(r2_bad) <- "gfe_result"

  r3 <- estimate_gfe(
    Y = gfe_sim$y, X = as.matrix(gfe_sim[, c("x1", "x2")]),
    N = 50, T = 5, K = 2, G = 3, Nsim = 10, seed = 1
  )
  expect_error(select_gfe_G(list(r2_bad, r3)), "same N, T, and K")
})

test_that("select_gfe_G errors on fewer than 2 results or duplicate G", {
  data(gfe_sim, package = "pgfe")
  r2 <- estimate_gfe(
    Y = gfe_sim$y, X = as.matrix(gfe_sim[, c("x1", "x2")]),
    N = 50, T = 5, K = 2, G = 2, Nsim = 10, seed = 7
  )
  expect_error(select_gfe_G(list(r2)), "at least 2")
  expect_error(select_gfe_G(list(r2, r2)), "Duplicate G")
})
