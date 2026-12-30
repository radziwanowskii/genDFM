# Unit tests for the C++ building blocks (accessed with genDFM:::).

test_that("row_quantiles matches stats::quantile (type 7)", {
  withr::local_seed(1)
  m <- matrix(rnorm(500), 10)
  probs <- c(0.025, 0.5, 0.975)
  ref <- t(apply(m, 1, stats::quantile, probs = probs, names = FALSE))
  expect_equal(genDFM:::row_quantiles(m, probs), ref)
})

test_that("pca_cpp_arma matches prcomp up to sign", {
  x <- simulate_static_fm(T = 100, N = 20, r = 3)$X
  ours <- genDFM:::pca_cpp_arma(x, 3, TRUE, FALSE)
  ref <- stats::prcomp(x)$x[, 1:3]
  expect_equal(abs(ours), abs(unname(ref)), tolerance = 1e-8)
})

test_that("pca_cpp_arma returns all components when n_components = 0", {
  x <- simulate_static_fm(T = 100, N = 20, r = 3)$X
  expect_equal(ncol(genDFM:::pca_cpp_arma(x, 0, TRUE, FALSE)), 20L)
})

test_that("multivariate regression with intercept matches lm", {
  withr::local_seed(1)
  y <- matrix(rnorm(300), 100)
  x1 <- matrix(rnorm(200), 100)
  x2 <- matrix(rnorm(100), 100)
  ours <- genDFM:::multivariate_multiple_regression_arma(y, x1, x2)
  expect_equal(unname(ours), unname(stats::coef(stats::lm(y ~ x1 + x2))), tolerance = 1e-10)
})

test_that("VAR IRF equals A^h e_j when the intercept is zero", {
  A <- matrix(c(0.5, 0.1, 0, 0.3), 2)
  V <- stack_var(c(0, 0), list(A))
  irf <- genDFM:::compute_irf_with_constant_vertical(V, 0, 10, 1)
  expect_equal(irf, var1_irf(A, 1, 10))
  irf2 <- genDFM:::compute_irf_with_constant_vertical(V, 1, 10, 2)
  expect_equal(irf2, var1_irf(A, 2, 10, shock_size = 2))
})

test_that("VAR IRF does not depend on the intercept", {
  skip("potential issue #7: the intercept is added to the response at every horizon")
  A <- matrix(c(0.5, 0.1, 0, 0.3), 2)
  V <- stack_var(c(1, 2), list(A))
  expect_equal(genDFM:::compute_irf_with_constant_vertical(V, 0, 10, 1), var1_irf(A, 1, 10))
})

test_that("VAR(2) IRF follows the companion-form recursion", {
  A1 <- matrix(c(0.4, 0.1, 0.0, 0.2), 2)
  A2 <- matrix(c(0.2, 0.0, 0.1, 0.1), 2)
  V <- stack_var(c(0, 0), list(A1, A2))
  ref <- matrix(0, 8, 2)
  ref[1, ] <- c(1, 0)
  ref[2, ] <- A1 %*% ref[1, ]
  for (h in 3:8) ref[h, ] <- A1 %*% ref[h - 1, ] + A2 %*% ref[h - 2, ]
  expect_equal(genDFM:::compute_irf_with_constant_vertical(V, 0, 8, 1), ref)
})

test_that("compute_all_irf maps factor IRFs through the loadings", {
  A <- matrix(c(0.5, 0.1, 0, 0.3), 2)
  V <- stack_var(c(0, 0), list(A))
  L <- matrix(c(1, 2, 3, 4, 5, 6), 2)
  expect_equal(genDFM:::compute_all_irf(V, L, 0, 5, 1), var1_irf(A, 1, 5) %*% L)
})

test_that("bootstrap IRF cube has dimensions horizon x k x n_boot", {
  A <- matrix(c(0.5, 0.1, 0, 0.3), 2)
  Y <- simulate_var(200, c(0, 0), list(A))
  D <- cbind(1, Y[-200, ])
  B <- qr.solve(D, Y[-1, ])
  L <- diag(2)
  withr::local_seed(1)
  cube <- genDFM:::bootstrap_irf_arma_optimal(Y, B, L, 0, 6, 15, 1, 1, TRUE)
  expect_equal(dim(cube), c(6L, 2L, 15L))
  # bootstrap distribution should be centred near the point estimate
  point <- genDFM:::compute_irf_with_constant_vertical(B, 0, 6, 1)
  expect_lt(max(abs(apply(cube, c(1, 2), stats::median) - point)), 0.2)
})

test_that("Onatski (2009) eigenvalues match a periodogram built with fft", {
  skip("potential issue #8: the DFT exponent applies 2*pi/T twice, so the spectrum collapses")
  x <- simulate_dynamic_fm(T = 200, N = 40, q = 2, s = 1)$X
  sq <- 4:20
  ours <- genDFM:::compute_sorted_eigenvalues(x, sq)
  Fx <- stats::mvfft(x)
  P <- Reduce(`+`, lapply(sq, function(s) Fx[s + 1, ] %o% Conj(Fx[s + 1, ])))
  ref <- sort(Re(eigen(P, symmetric = TRUE, only.values = TRUE)$values), decreasing = TRUE)
  # scaling conventions may differ; compare normalised spectra
  expect_equal(ours / ours[1], ref / ref[1], tolerance = 1e-6)
})
