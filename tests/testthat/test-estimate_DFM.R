# Tests for estimate_DFM() and the methods of the objects it returns.
# Tests guarded by skip("potential issue #n ...") encode the behaviour we expect
# from the method and currently fail. Each potential issue still has to be
# checked against the original paper before the code is changed; the number
# refers to the list of potential issues in the repair plan.

static <- simulate_static_fm(T = 200, N = 40, r = 3)
dyn <- simulate_dynamic_fm(T = 200, N = 40, q = 2, s = 1)
models <- c("fhlr_2000", "fhlr_2005", "sw_2002", "doz_2011", "doz_2012", "BM_2014")

# ---- input validation -------------------------------------------------------

test_that("invalid model name is rejected", {
  expect_error(estimate_DFM(static$X, r = 3, q = 2, model = "xxx"), "Invalid model")
})

test_that("missing values are rejected for every model", {
  x <- static$X
  x[1, 1] <- NA
  for (m in models) {
    expect_error(estimate_DFM(x, r = 3, q = 2, model = m), "missing values", info = m)
  }
})

test_that("non-numeric data are rejected for every model", {
  x <- data.frame(date = as.character(seq_len(nrow(static$X))), static$X)
  for (m in models) {
    expect_error(estimate_DFM(x, r = 3, q = 2, model = m), "numeric", info = m)
  }
})

test_that("a single series is rejected", {
  for (m in models) {
    expect_error(quietly(estimate_DFM(static$X[, 1], r = 1, q = 1, model = m)), info = m)
  }
})

test_that("vector-valued r / q are rejected", {
  expect_error(quietly(estimate_DFM(dyn$X, q = c(1, 2), model = "fhlr_2000")))
  for (m in setdiff(models, "fhlr_2000")) {
    expect_error(quietly(estimate_DFM(dyn$X, r = c(1, 2), q = 2, model = m)), info = m)
  }
})

test_that("data.frame and matrix input give identical results", {
  for (m in c("fhlr_2000", "fhlr_2005", "sw_2002")) {
    expect_equal(
      quietly(estimate_DFM(as.data.frame(dyn$X), r = 4, q = 2, model = m)),
      quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = m)),
      info = m
    )
  }
})

# ---- output structure -------------------------------------------------------

test_that("each model returns the documented class", {
  expect_s3_class(quietly(estimate_DFM(dyn$X, q = 2, model = "fhlr_2000")), "generalized_dfm")
  expect_s3_class(quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = "fhlr_2005")), "restricted_gdfm")
  expect_s3_class(quietly(estimate_DFM(static$X, r = 3, model = "sw_2002")), "sw_2002")
  for (m in c("doz_2011", "doz_2012", "BM_2014")) {
    expect_s3_class(quietly(estimate_DFM(static$X, r = 3, model = m)), "dfm")
  }
})

test_that("number of factors is chosen automatically when r / q are NULL", {
  expect_no_error(quietly(estimate_DFM(dyn$X, model = "fhlr_2000")))
  expect_no_error(quietly(estimate_DFM(dyn$X, model = "fhlr_2005")))
  expect_no_error(quietly(estimate_DFM(static$X, model = "sw_2002")))
})

test_that("sw_2002 returns T x r factors", {
  fit <- quietly(estimate_DFM(static$X, r = 3, model = "sw_2002"))
  expect_equal(dim(fit$factors), c(200L, 3L))
})

test_that("fhlr_2005 returns objects of the right dimensions", {
  fit <- quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = "fhlr_2005"))
  expect_equal(dim(fit$Common_component), c(200L, 40L))
  expect_equal(dim(fit$Factors), c(200L, 4L))
  expect_equal(dim(fit$Z), c(40L, 4L))
})

test_that("fhlr_2000 common component is T x N", {
  skip("potential issue #4: gdfm_forni_2000 returns a T x 1 'common component' instead of chi_t = sum_k K_k x_{t-k}")
  fit <- quietly(estimate_DFM(dyn$X, q = 2, model = "fhlr_2000"))
  expect_equal(dim(fit$common_component), c(200L, 40L))
})

# ---- estimation accuracy on simulated data ---------------------------------

test_that("sw_2002 factors span the true common component", {
  fit <- quietly(estimate_DFM(static$X, r = 3, model = "sw_2002"))
  expect_gt(trace_r2(static$chi, fit$factors), 0.95)
})

test_that("fhlr_2000 recovers the common component", {
  skip("potential issues #1-#5: check spectral density (DFT argument order, signed lags), eigenvector ordering and the filter against FHLR (2000)")
  fit <- quietly(estimate_DFM(dyn$X, q = 2, model = "fhlr_2000"))
  cc <- fit$common_component
  keep <- stats::complete.cases(cc)
  expect_gt(sum(keep), 150)
  # compare on the scale of the data that went in (standardised or raw)
  expect_gt(trace_r2(dyn$chi[keep, ], cc[keep, ]), 0.85)
})

test_that("fhlr_2005 recovers the common component", {
  skip("potential issues #1-#3, #5, #6: check against FHLR (2005) whether Z should be the generalized eigenvectors of (Gamma_chi, Gamma_xi) and whether the projection should use Gamma_x(0)")
  fit <- quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = "fhlr_2005"))
  # A static PCA with r = 4 achieves ~0.97 on this design; FHLR 2005 should be close.
  expect_gt(trace_r2(dyn$chi, fit$Common_component), 0.9)
  expect_gt(common_component_r2(scale(dyn$chi, scale = FALSE),
                                scale(fit$Common_component, scale = FALSE)), 0.85)
})

test_that("doz_2011 and doz_2012 are different estimators", {
  skip("potential issue #12: doz_2012 calls dfms::DFM(em.method = 'none'), identical to doz_2011")
  f1 <- quietly(estimate_DFM(static$X, r = 3, model = "doz_2011"))
  f2 <- quietly(estimate_DFM(static$X, r = 3, model = "doz_2012"))
  expect_false(isTRUE(all.equal(f1$F_qml, f2$F_qml)))
})

# ---- methods ------------------------------------------------------------------

test_that("plot methods run", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(quietly(estimate_DFM(dyn$X, q = 2, model = "fhlr_2000"))))
  rg <- quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = "fhlr_2005"))
  expect_no_error(plot(rg))
  expect_no_error(plot(rg, main = "Title"))
})

test_that("plot methods pass ... to the graphics device", {
  skip("potential issue #13: plot methods have no ... argument")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  rg <- quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = "fhlr_2005"))
  expect_no_error(plot(rg, lwd = 1))
})

test_that("predict.restricted_gdfm returns an N-vector forecast", {
  rg <- quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = "fhlr_2005"))
  fc <- predict(rg, h = 1)
  expect_length(fc, 40)
  expect_true(all(is.finite(fc)))
})

test_that("predict.restricted_gdfm errors for horizons beyond M", {
  skip("potential issue #6: predict prints a message and returns NULL instead of signalling an error")
  rg <- quietly(estimate_DFM(dyn$X, r = 4, q = 2, model = "fhlr_2005"))
  expect_error(predict(rg, h = 100))
})

# ---- real data smoke test ---------------------------------------------------

test_that("all models run on the bundled MacroPL data", {
  x <- MacroPL[, -1]
  for (m in models) {
    expect_no_error(quietly(estimate_DFM(x, r = 3, q = 2, model = m)))
  }
})
