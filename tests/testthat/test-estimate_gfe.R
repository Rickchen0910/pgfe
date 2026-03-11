test_that("homogeneous GFE returns correct structure", {
  data(gfe_sim, envir = environment())
  Y <- gfe_sim$y
  X <- as.matrix(gfe_sim[, c("x1", "x2")])
  result <- estimate_gfe(Y, X, N = 50, T = 5, K = 2, G = 2, Nsim = 10, seed = 42)

  expect_s3_class(result, "gfe_result")
  expect_length(result$beta, 2)              # K-vector for homogeneous
  expect_equal(dim(result$gi), c(50, 2))    # N x G
  expect_true(all(rowSums(result$gi) == 1)) # exactly one group per unit
  expect_length(result$obj_all, 10)
  expect_true(result$obj_best <= min(result$obj_all, na.rm = TRUE) + 1e-10)
})

test_that("heterogeneous GFE returns K x G beta", {
  data(gfe_sim, envir = environment())
  Y <- gfe_sim$y
  X <- as.matrix(gfe_sim[, c("x1", "x2")])
  result <- estimate_gfe(Y, X, N = 50, T = 5, K = 2, G = 2, Nsim = 10, seed = 42,
                         heterogeneous = TRUE)

  expect_s3_class(result, "gfe_result")
  expect_equal(dim(result$beta), c(2, 2))   # K x G
  expect_equal(dim(result$se),   c(2, 2))
  expect_equal(dim(result$t_stat), c(2, 2))
})

test_that("within=TRUE runs without error", {
  data(gfe_sim, envir = environment())
  Y <- gfe_sim$y
  X <- as.matrix(gfe_sim[, c("x1", "x2")])
  expect_no_error(
    estimate_gfe(Y, X, N = 50, T = 5, K = 2, G = 2, Nsim = 5, seed = 42,
                 within = TRUE)
  )
})

test_that("results are reproducible with same seed", {
  data(gfe_sim, envir = environment())
  Y <- gfe_sim$y
  X <- as.matrix(gfe_sim[, c("x1", "x2")])
  r1 <- estimate_gfe(Y, X, N = 50, T = 5, K = 2, G = 2, Nsim = 10, seed = 42)
  r2 <- estimate_gfe(Y, X, N = 50, T = 5, K = 2, G = 2, Nsim = 10, seed = 42)
  expect_equal(r1$beta, r2$beta)
  expect_equal(r1$obj_best, r2$obj_best)
})

test_that("coef() returns beta", {
  data(gfe_sim, envir = environment())
  Y <- gfe_sim$y
  X <- as.matrix(gfe_sim[, c("x1", "x2")])
  result <- estimate_gfe(Y, X, N = 50, T = 5, K = 2, G = 2, Nsim = 5, seed = 1)
  expect_equal(coef(result), result$beta)
})
