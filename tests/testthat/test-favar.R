# Tests for FAVAR() and favar_IRF().

sim <- simulate_static_fm(T = 250, N = 30, r = 3, seed = 2)
X <- sim$X
fit_favar <- function(...) quietly(FAVAR(X, r = 3, n_lags = 2, slow_indices = 1:15,
                                         direct_indices = 29:30, ...))
fv <- fit_favar()

# ---- input validation -------------------------------------------------------

test_that("missing and non-numeric data are rejected", {
  x <- X
  x[1, 1] <- NA
  expect_error(FAVAR(x, slow_indices = 1:15, direct_indices = 29:30), "missing values")
  expect_error(FAVAR(data.frame(d = "a", X), slow_indices = 1:15, direct_indices = 29:30), "numeric")
})

test_that("slow and direct indices are required", {
  expect_error(FAVAR(X, direct_indices = 29:30), "Slow indices")
  expect_error(FAVAR(X, slow_indices = 1:15), "Direct indices")
})

test_that("vector-valued r / n_lags and a single series are rejected", {
  expect_error(quietly(FAVAR(X, r = c(1, 2), slow_indices = 1:15, direct_indices = 29:30)))
  expect_error(quietly(FAVAR(X, n_lags = c(1, 2), slow_indices = 1:15, direct_indices = 29:30)))
  expect_error(quietly(FAVAR(X[, 1], slow_indices = 1:15, direct_indices = 29:30)))
})

test_that("a single directly observed variable is allowed", {
  skip("potential issue #15: FAVAR requires at least two direct variables (one policy rate is the textbook case)")
  expect_no_error(quietly(FAVAR(X, r = 3, n_lags = 2, slow_indices = 1:15, direct_indices = 30)))
})

# ---- output structure -------------------------------------------------------

test_that("FAVAR returns correctly sized and named components", {
  expect_s3_class(fv, "FAVAR")
  k <- 3 + 2
  expect_equal(dim(fv$data_for_var), c(250L, k))
  expect_equal(dim(fv$var), c(1L + 2L * k, k))
  expect_equal(dim(fv$factors), c(250L, 3L))
  expect_equal(colnames(fv$data_for_var), c(paste0("factor ", 1:3), "x29", "x30"))
  expect_equal(colnames(fv$loadings), colnames(X))
})

test_that("direct variables can be given by name", {
  by_name <- quietly(FAVAR(X, r = 3, n_lags = 2, slow_indices = 1:15,
                           direct_indices = c("x29", "x30")))
  expect_equal(unclass(by_name), unclass(fv))
})

test_that("the VAR is the OLS fit on data_for_var", {
  D <- fv$data_for_var
  n <- nrow(D)
  ols <- stats::lm(D[3:n, ] ~ D[2:(n - 1), ] + D[1:(n - 2), ])
  expect_equal(unname(fv$var), unname(stats::coef(ols)), tolerance = 1e-8)
  expect_equal(unname(genDFM:::compute_residuals(D, fv$var, 2)),
               unname(stats::resid(ols)), tolerance = 1e-8)
})

test_that("factors span the true factor space", {
  expect_gt(trace_r2(sim$F, cbind(fv$factors, X[, 29:30])), 0.9)
})

test_that("loadings are estimated on factors and direct variables (BBE 2005)", {
  skip("potential issue #15: loadings regress X on the factors only, ignoring the direct variables")
  expect_equal(nrow(fv$loadings), 3 + 2)
})

# ---- impulse responses ------------------------------------------------------

test_that("favar_IRF rejects non-FAVAR input", {
  expect_error(favar_IRF(list(), shock_variable = 1, plot = FALSE), "FAVAR")
})

test_that("IRF of a direct variable has the right shape and impact", {
  ir <- favar_IRF(fv, shock_variable = "x30", response_variable = "x30",
                  n_ahead = 10, n_boot = 20, plot = FALSE)
  expect_s3_class(ir, "irf")
  expect_length(ir$irf, 10)
  expect_equal(dim(ir$boot), c(10L, 20L))
  expect_equal(ir$irf[1], 1)
})

test_that("IRF of an informational variable has the right shape", {
  ir <- favar_IRF(fv, shock_variable = "x30", response_variable = "x5",
                  n_ahead = 10, n_boot = 20, plot = FALSE)
  expect_length(ir$irf, 10)
  expect_equal(dim(ir$boot), c(10L, 20L))
  expect_true(all(is.finite(ir$irf)))
})

test_that("shock = 'sd' scales the impact by the residual s.d.", {
  ir <- favar_IRF(fv, shock_variable = "x30", response_variable = "x30",
                  n_ahead = 10, n_boot = 5, shock = "sd", plot = FALSE)
  res <- genDFM:::compute_residuals(fv$data_for_var, fv$var, 2)
  expect_equal(ir$irf[1], stats::sd(res[, 5]))
})

test_that("cumulative IRFs are the cumulative sum", {
  withr::local_seed(1)
  a <- favar_IRF(fv, shock_variable = "x30", response_variable = "x30",
                 n_ahead = 10, n_boot = 5, plot = FALSE)
  b <- favar_IRF(fv, shock_variable = "x30", response_variable = "x30",
                 n_ahead = 10, n_boot = 5, plot = FALSE, cumulative = TRUE)
  expect_equal(b$irf, cumsum(a$irf))
})

test_that("response_variable = NULL (the default) returns all responses", {
  skip("potential issue #14: match(NULL, ...) inside if() fails with 'argument is of length zero'")
  ir <- favar_IRF(fv, shock_variable = "x30", n_ahead = 10, n_boot = 5, plot = FALSE)
  expect_equal(ncol(ir$irf), ncol(X))
})

test_that("IRFs do not include the VAR intercept", {
  skip("potential issue #7: compute_irf_with_constant_vertical adds the intercept at every horizon")
  shifted <- fv
  shifted$var[1, ] <- shifted$var[1, ] + 5
  a <- favar_IRF(fv, shock_variable = "x30", response_variable = "x30",
                 n_ahead = 10, n_boot = 2, plot = FALSE)
  b <- favar_IRF(shifted, shock_variable = "x30", response_variable = "x30",
                 n_ahead = 10, n_boot = 2, plot = FALSE)
  expect_equal(a$irf, b$irf)
})

test_that("plot.irf runs", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  ir <- favar_IRF(fv, shock_variable = "x30", response_variable = "x30",
                  n_ahead = 10, n_boot = 20, plot = FALSE)
  expect_no_error(plot(ir))
  expect_no_error(favar_IRF(fv, shock_variable = "x30", response_variable = "x30",
                            n_ahead = 10, n_boot = 5, plot = TRUE))
})

# ---- real data smoke test ---------------------------------------------------

test_that("README workflow runs on MacroPL", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  m <- quietly(FAVAR(scale(MacroPL[, -1]), r = 3, n_lags = 13, slow_indices = 1:22,
                     direct_indices = c("Ref", "Lom")))
  expect_no_error(favar_IRF(m, shock_variable = "Ref", response_variable = "ERE",
                            n_ahead = 24, n_boot = 20, plot = FALSE))
})
