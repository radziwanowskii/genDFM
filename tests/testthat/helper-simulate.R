# Simulation helpers shared by the test files.
# testthat sources every file starting with "helper" before running tests.

#' Static approximate factor model: X_t = Lambda F_t + e_t,
#' F_t a stationary VAR(1) with diagonal coefficient `phi`.
#' Returns the data, the true factors, loadings and common component.
simulate_static_fm <- function(T = 200, N = 40, r = 3, phi = 0.5,
                               noise_sd = 1, seed = 1) {
  withr::with_seed(seed, {
    F <- matrix(0, T + 50, r)
    u <- matrix(rnorm((T + 50) * r), T + 50, r)
    for (t in 2:(T + 50)) F[t, ] <- phi * F[t - 1, ] + u[t, ]
    F <- F[-(1:50), , drop = FALSE]
    Lambda <- matrix(rnorm(N * r), N, r)
    chi <- F %*% t(Lambda)
    e <- matrix(rnorm(T * N, sd = noise_sd), T, N)
  })
  X <- chi + e
  colnames(X) <- paste0("x", seq_len(N))
  list(X = X, chi = chi, F = F, Lambda = Lambda, r = r)
}

#' Dynamic factor model with q dynamic shocks loading through an MA(s) filter:
#' chi_it = sum_{j=1}^q sum_{l=0}^s b_ijl u_{j,t-l}.
#' The implied number of static factors is r = q * (s + 1).
simulate_dynamic_fm <- function(T = 200, N = 40, q = 2, s = 1,
                                noise_sd = 1, seed = 1) {
  withr::with_seed(seed, {
    u <- matrix(rnorm((T + s) * q), T + s, q)
    B <- array(rnorm(N * q * (s + 1)), dim = c(N, q, s + 1))
    chi <- matrix(0, T, N)
    for (l in 0:s) {
      chi <- chi + u[(s + 1 - l):(T + s - l), , drop = FALSE] %*% t(B[, , l + 1, drop = TRUE])
    }
    e <- matrix(rnorm(T * N, sd = noise_sd), T, N)
  })
  X <- chi + e
  colnames(X) <- paste0("x", seq_len(N))
  list(X = X, chi = chi, q = q, r = q * (s + 1))
}

#' Coefficient matrix in the package's stacked layout:
#' row 1 = intercepts, rows 1 + (l-1)k + 1:k = t(A_l), so that
#' Y_t = c + sum_l t(VAR[lag-block l, ]) %*% Y_{t-l}.
stack_var <- function(const, A_list) {
  rbind(const, do.call(rbind, lapply(A_list, t)))
}

#' Simulate a VAR(p) with intercept `const` and coefficient matrices `A_list`.
simulate_var <- function(T = 300, const, A_list, sigma = 1, seed = 1) {
  k <- length(const)
  p <- length(A_list)
  withr::with_seed(seed, {
    burn <- 100
    Y <- matrix(0, T + burn, k)
    for (t in (p + 1):(T + burn)) {
      y <- const + rnorm(k, sd = sigma)
      for (l in seq_len(p)) y <- y + A_list[[l]] %*% Y[t - l, ]
      Y[t, ] <- y
    }
  })
  Y[-(1:burn), , drop = FALSE]
}

#' Analytic reduced-form IRF of a VAR(1): response at horizon h (h = 0..H-1)
#' to a unit shock in variable j is A^h e_j. Returns an H x k matrix.
var1_irf <- function(A, j, H, shock_size = 1) {
  k <- nrow(A)
  out <- matrix(0, H, k)
  v <- numeric(k); v[j] <- shock_size
  for (h in seq_len(H)) {
    out[h, ] <- v
    v <- A %*% v
  }
  out
}

#' Share of the variance of `truth` explained by `estimate`
#' (trace R^2 of regressing the true common component on the estimate).
trace_r2 <- function(truth, estimate) {
  truth <- scale(truth, scale = FALSE)
  estimate <- scale(estimate, scale = FALSE)
  fitted <- qr.fitted(qr(estimate), truth)
  sum(fitted^2) / sum(truth^2)
}

#' Per-series R^2 between the true and estimated common component
#' (no re-fitting: the estimate itself must be close to the truth).
common_component_r2 <- function(truth, estimate) {
  1 - sum((truth - estimate)^2) / sum(scale(truth, scale = FALSE)^2)
}

#' Silence the package's console chatter (cat / Rcout) while testing.
quietly <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(expr))
  out
}
