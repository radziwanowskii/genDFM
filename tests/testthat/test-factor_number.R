# Tests for the criteria that choose the number of static / dynamic factors.

static <- simulate_static_fm(T = 200, N = 40, r = 3)
dyn <- simulate_dynamic_fm(T = 200, N = 40, q = 2, s = 1) # q = 2, r = 4

# ---- input validation -------------------------------------------------------

test_that("invalid method is rejected", {
  expect_error(determine_number_of_static_factors(static$X, "xxx"), "Invalid method")
  expect_error(determine_number_of_dynamic_factors(static$X, "xxx"), "Invalid method")
})

test_that("missing and non-numeric data are rejected", {
  x <- static$X
  x[1, 1] <- NA
  expect_error(determine_number_of_static_factors(x, "on"), "missing values")
  expect_error(determine_number_of_dynamic_factors(x, "on"), "missing values")

  df <- data.frame(date = "a", static$X)
  expect_error(determine_number_of_static_factors(df, "on"), "numeric")
  expect_error(determine_number_of_dynamic_factors(df, "on"), "numeric")
})

test_that("every method runs on the bundled MacroPL data", {
  x <- scale(MacroPL[, -1])
  for (m in c("on", "al", "ah", "bn")) {
    expect_no_error(quietly(determine_number_of_static_factors(x, m, 8)))
  }
  for (m in c("on", "av", "hl")) {
    expect_no_error(quietly(determine_number_of_dynamic_factors(x, m, 8)))
  }
})

# ---- return type ------------------------------------------------------------

test_that("every method returns a single number", {
  skip("potential issue #16: return type depends on method (integer, numeric or data.frame with 1-6 rows)")
  for (m in c("on", "al", "ah", "bn")) {
    v <- quietly(determine_number_of_static_factors(static$X, m, 8))
    expect_true(is.numeric(v) && length(v) == 1, info = m)
  }
  for (m in c("on", "av", "hl")) {
    v <- quietly(determine_number_of_dynamic_factors(dyn$X, m, 8))
    expect_true(is.numeric(v) && length(v) == 1, info = m)
  }
})

test_that("the functions do not print to the console", {
  skip("potential issue #16: progress is printed with cat() / Rcout instead of message()")
  expect_silent(suppressMessages(determine_number_of_static_factors(static$X, "on", 8)))
  expect_silent(suppressMessages(determine_number_of_dynamic_factors(dyn$X, "av", 8)))
})

# ---- static factors: recovery of the true r ---------------------------------

test_that("Ahn-Horenstein recovers r", {
  v <- quietly(determine_number_of_static_factors(static$X, "ah", 8))
  expect_equal(unlist(v, use.names = FALSE), 3)
  v <- quietly(determine_number_of_static_factors(dyn$X, "ah", 8))
  expect_equal(unlist(v, use.names = FALSE), 4)
})

test_that("Bai-Ng (IC_p1) recovers r", {
  v <- quietly(determine_number_of_static_factors(static$X, "bn", 8))
  expect_equal(unlist(v)[[1]], 3)
  v <- quietly(determine_number_of_static_factors(dyn$X, "bn", 8))
  expect_equal(unlist(v)[[1]], 4)
})

test_that("Alessi-Barigozzi-Capasso includes r among its criteria", {
  v <- unlist(quietly(determine_number_of_static_factors(static$X, "al", 8)))
  expect_true(3 %in% v)
})

test_that("Onatski (2010) recovers r", {
  skip("potential issue #10: Onatski_2010_test returns j = r_hat + 1 instead of r_hat")
  expect_equal(quietly(determine_number_of_static_factors(static$X, "on", 8)), 3)
  expect_equal(quietly(determine_number_of_static_factors(dyn$X, "on", 8)), 4)
})

test_that("Onatski (2010) gives a clear error when N is too small for rmax", {
  skip("potential issue #10: no guard for N < rmax + 5 (out-of-bounds index in C++)")
  expect_error(determine_number_of_static_factors(static$X[, 1:10], "on", 8), "max_factors")
})

# ---- dynamic factors: recovery of the true q --------------------------------

test_that("Avarucci et al. recovers q", {
  v <- quietly(determine_number_of_dynamic_factors(dyn$X, "av", 8))
  expect_equal(unlist(v, use.names = FALSE), 2)
})

test_that("Hallin-Liska recovers q for most criteria", {
  v <- unlist(quietly(determine_number_of_dynamic_factors(dyn$X, "hl", 8)))
  expect_gte(mean(v == 2), 0.5)
})

test_that("Onatski (2009) respects max_factors / k1", {
  skip("potential issue #9: k0 and k1 are hard-coded to 1 and 7 when calling the C++ test")
  expect_lte(quietly(determine_number_of_dynamic_factors(dyn$X, "on", 4)), 4)
  expect_lte(quietly(onatski_2009_test_r(dyn$X, k0 = 1, k1 = 4)), 4)
})

test_that("Onatski (2009) recovers q", {
  skip("potential issues #8, #9: DFT frequencies look scaled by 2*pi/T twice; check the frequency sequence against Onatski (2009)")
  expect_equal(quietly(determine_number_of_dynamic_factors(dyn$X, "on", 6)), 2)
})
