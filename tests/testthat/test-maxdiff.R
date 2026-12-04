test_that("Scalar broadcasting matches explicit vector and matrix inputs", {
  p <- 5
  mu_val <- 50
  sd_val <- 10
  rho_val <- 0.35

  R_mat <- matrix(rho_val, nrow = p, ncol = p)
  diag(R_mat) <- 1

  expect_equal(
    pmaxdiff(20, p = p, mean = mu_val, sd = sd_val, cor = rho_val),
    pmaxdiff(20, p = p, mean = rep(mu_val, p), sd = rep(sd_val, p), cor = R_mat)
  )
  expect_equal(
    qmaxdiff(c(0.25, 0.5, 0.95), p = p, mean = mu_val, sd = sd_val, cor = rho_val),
    qmaxdiff(c(0.25, 0.5, 0.95), p = p, mean = rep(mu_val, p), sd = rep(sd_val, p), cor = R_mat)
  )
  expect_equal(
    emaxdiff(p = p, mean = mu_val, sd = sd_val, cor = rho_val),
    emaxdiff(p = p, mean = rep(mu_val, p), sd = rep(sd_val, p), cor = R_mat)
  )
  expect_equal(
    vmaxdiff(p = p, mean = mu_val, sd = sd_val, cor = rho_val),
    vmaxdiff(p = p, mean = rep(mu_val, p), sd = rep(sd_val, p), cor = R_mat)
  )
})

test_that("Exact analytical formulas match closed-form Hartley constants", {
  scale <- 10 * sqrt(1 - 0.35)

  expect_equal(emaxdiff(p = 2, mean = 50, sd = 10, cor = 0.35), scale * (2 / sqrt(pi)), tolerance = 1e-10)
  expect_equal(emaxdiff(p = 3, mean = 50, sd = 10, cor = 0.35), scale * (3 / sqrt(pi)), tolerance = 1e-10)
  expect_equal(emaxdiff(p = 9, mean = 50, sd = 10, cor = 0.35), 23.94512, tolerance = 1e-4)

  area <- integrate(function(x) dmaxdiff(x, p = 9, mean = 50, sd = 10, cor = 0.35),
                    lower = 0, upper = 100)$value
  expect_equal(area, 1.0, tolerance = 1e-5)

  probs <- c(0.10, 0.25, 0.50, 0.75, 0.95, 0.99)
  qs <- qmaxdiff(probs, p = 9, mean = 50, sd = 10, cor = 0.35)
  expect_equal(pmaxdiff(qs, p = 9, mean = 50, sd = 10, cor = 0.35), probs, tolerance = 1e-7)
})

test_that("Exact nested quadrature agrees with Sobol QMC for heterogeneous p = 3", {

  mu3 <- c(47, 50, 54)
  sd3 <- c(8, 10, 13)
  R3 <- matrix(c(1.0, 0.55, 0.15,
                 0.55, 1.0, 0.40,
                 0.15, 0.40, 1.0), nrow = 3)

  ex_exact <- emaxdiff(p = 3, mean = mu3, sd = sd3, cor = R3, method = "exact")
  ex_qmc   <- emaxdiff(p = 3, mean = mu3, sd = sd3, cor = R3, method = "qmc", n_sim = 2^17)
  expect_equal(ex_exact, ex_qmc, tolerance = 0.02)

  vx_exact <- vmaxdiff(p = 3, mean = mu3, sd = sd3, cor = R3, method = "exact")
  vx_qmc   <- vmaxdiff(p = 3, mean = mu3, sd = sd3, cor = R3, method = "qmc", n_sim = 2^17)
  expect_equal(vx_exact, vx_qmc, tolerance = 0.15)

  c_grid <- c(10, 20, 30)
  cdf_exact <- pmaxdiff(c_grid, p = 3, mean = mu3, sd = sd3, cor = R3, method = "exact")
  cdf_qmc   <- pmaxdiff(c_grid, p = 3, mean = mu3, sd = sd3, cor = R3, method = "qmc", n_sim = 2^17)
  expect_equal(cdf_exact, cdf_qmc, tolerance = 0.003)
})

test_that("Auto routing: clean rank-2 structure uses factor GH, near-singular rank-4 structure uses QMC", {
  # 1. Clean 2-factor correlation matrix (off-diagonal RMSE < 0.02) -> selects "factor"
  set.seed(101)
  L_true <- matrix(c(
    0.92, 0.10,
    0.90, 0.18,
    0.86, 0.30,
    0.78, 0.48,
    0.60, 0.72,
    0.40, 0.85,
    0.25, 0.90,
    0.15, 0.92
  ), nrow = 8, byrow = TRUE)
  R_clean <- tcrossprod(L_true)
  diag(R_clean) <- 1.0

  mu8 <- c(20.0, 20.0, 20.0, 20.0, 20.0, 70.1, 50.0, 40.0)
  sd8 <- c(5.5, 5.4, 5.4, 4.9, 5.5, 15.6, 11.9, 8.8)

  pars_clean <- mvnrange:::.parse_maxdiff_params(8, mu8, sd8, R_clean)
  eng_clean <- mvnrange:::.resolve_engine(pars_clean, method = "auto")
  expect_equal(eng_clean$engine, "factor")
  expect_equal(ncol(eng_clean$fit$Lambda), 2L)

  c_vals <- c(40, 50, 60, 70)
  expect_equal(
    pmaxdiff(c_vals, p = 8, mean = mu8, sd = sd8, cor = R_clean, method = "auto"),
    pmaxdiff(c_vals, p = 8, mean = mu8, sd = sd8, cor = R_clean, method = "qmc", n_sim = 2^17),
    tolerance = 0.003
  )

  # 2. 8D matrix with R[6,7] = 0.97 needs rank 4 (no rank <= 3 fit has
  #    residual RMSE <= 0.02), so auto routes to QMC; a forced rank-4 factor
  #    model still agrees with QMC to within its quadrature + misfit error.
  rows <- list(
    c(1.00),
    c(0.58, 1.00),
    c(0.62, 0.72, 1.00),
    c(0.50, 0.50, 0.53, 1.00),
    c(0.42, 0.52, 0.50, 0.42, 1.00),
    c(0.83, 0.81, 0.87, 0.67, 0.68, 1.00),
    c(0.87, 0.82, 0.90, 0.58, 0.54, 0.97, 1.00),
    c(0.55, 0.61, 0.61, 0.82, 0.86, 0.80, 0.67, 1.00)
  )
  R8 <- matrix(0, 8, 8)
  for (i in seq_along(rows)) {
    R8[i, seq_len(i)] <- rows[[i]]
    R8[seq_len(i), i] <- rows[[i]]
  }

  # R8 has rounded entries and is slightly indefinite: it is projected with a
  # warning so every engine sees the same PSD matrix
  expect_warning(pars8 <- mvnrange:::.parse_maxdiff_params(8, mu8, sd8, R8), "positive semi-definite")
  expect_equal(mvnrange:::.resolve_engine(pars8, method = "auto")$engine, "qmc")
  eng8f <- mvnrange:::.resolve_engine(pars8, method = "factor", factor_rank = 4)
  expect_equal(ncol(eng8f$fit$Lambda), 4L)

  # A forced rank-4 model here needs far more nodes than the grid budget
  # allows (unique variances near 0.005): the engine says so
  expect_warning(
    quiet_psd(pmaxdiff(c_vals, p = 8, mean = mu8, sd = sd8, cor = R8, method = "factor", factor_rank = 4)),
    "capped"
  )
  cdf_auto <- quiet_psd(pmaxdiff(c_vals, p = 8, mean = mu8, sd = sd8, cor = R8))
  cdf_qmc <- quiet_psd(pmaxdiff(c_vals, p = 8, mean = mu8, sd = sd8, cor = R8, method = "qmc", seed = 7))
  expect_equal(cdf_auto, cdf_qmc, tolerance = 0.003)
})

test_that("Empirical simulation matches custom functions across all key statistics", {
  rmvn <- function(n, mu, Sigma) {
    Z <- matrix(stats::rnorm(n * length(mu)), n) %*% chol(Sigma)
    sweep(Z, 2L, mu, "+")
  }
  set.seed(2026)
  n_emp <- 200000L

  # --- Scenario A: Homogeneous equicorrelated p = 9 ---
  p_a <- 9
  mu_a <- rep(50, p_a)
  sd_a <- rep(10, p_a)
  R_a <- matrix(0.35, nrow = p_a, ncol = p_a)
  diag(R_a) <- 1.0
  Sigma_a <- diag(sd_a) %*% R_a %*% diag(sd_a)

  draws_a <- rmvn(n_emp, mu_a, Sigma_a)
  emp_range_a <- do.call(pmax, as.data.frame(draws_a)) - do.call(pmin, as.data.frame(draws_a))

  expect_equal(emaxdiff(p = p_a, mean = 50, sd = 10, cor = 0.35), mean(emp_range_a), tolerance = 0.05)
  expect_equal(vmaxdiff(p = p_a, mean = 50, sd = 10, cor = 0.35), var(emp_range_a), tolerance = 0.40)

  probs <- c(0.25, 0.50, 0.75, 0.90, 0.95)
  calc_q_a <- qmaxdiff(probs, p = p_a, mean = 50, sd = 10, cor = 0.35)
  emp_q_a  <- as.numeric(quantile(emp_range_a, probs = probs))
  expect_equal(calc_q_a, emp_q_a, tolerance = 0.08)

  thresholds <- c(15, 20, 25, 30, 35)
  calc_cdf_a <- pmaxdiff(thresholds, p = p_a, mean = 50, sd = 10, cor = 0.35)
  emp_cdf_a  <- colMeans(outer(emp_range_a, thresholds, "<="))
  expect_equal(calc_cdf_a, emp_cdf_a, tolerance = 0.003)

  # --- Scenario B: Heterogeneous p = 9 (varying means, sds, and AR(1) correlation) ---
  p_b <- 9
  mu_b <- seq(46, 54, length.out = p_b)
  sd_b <- seq(8, 12, length.out = p_b)
  R_b <- 0.45 ^ abs(outer(1:p_b, 1:p_b, "-"))
  Sigma_b <- diag(sd_b) %*% R_b %*% diag(sd_b)

  draws_b <- rmvn(n_emp, mu_b, Sigma_b)
  emp_range_b <- do.call(pmax, as.data.frame(draws_b)) - do.call(pmin, as.data.frame(draws_b))

  expect_equal(emaxdiff(p = p_b, mean = mu_b, sd = sd_b, cor = R_b), mean(emp_range_b), tolerance = 0.05)
  expect_equal(vmaxdiff(p = p_b, mean = mu_b, sd = sd_b, cor = R_b), var(emp_range_b), tolerance = 0.45)

  calc_q_b <- qmaxdiff(probs, p = p_b, mean = mu_b, sd = sd_b, cor = R_b)
  emp_q_b  <- as.numeric(quantile(emp_range_b, probs = probs))
  expect_equal(calc_q_b, emp_q_b, tolerance = 0.08)

  calc_cdf_b <- pmaxdiff(thresholds, p = p_b, mean = mu_b, sd = sd_b, cor = R_b)
  emp_cdf_b  <- colMeans(outer(emp_range_b, thresholds, "<="))
  expect_equal(calc_cdf_b, emp_cdf_b, tolerance = 0.003)

  r_draws_b <- rmaxdiff(n_emp, p = p_b, mean = mu_b, sd = sd_b, cor = R_b)
  expect_equal(mean(r_draws_b), mean(emp_range_b), tolerance = 0.05)
  expect_equal(var(r_draws_b), var(emp_range_b), tolerance = 0.45)
})

test_that("Input validation catches invalid parameters", {
  expect_error(pmaxdiff(10, p = 1), "'p' must be a single integer >= 2")
  expect_error(pmaxdiff(10, p = 4, mean = c(1, 2)), "length p")
  expect_error(pmaxdiff(10, p = 4, sd = -1), "strictly positive")
  expect_error(pmaxdiff(10, p = 4, cor = -0.5), "Scalar 'cor' must lie in")
  expect_error(pmaxdiff(10, p = 3, cor = diag(2)), "correlation matrix")
})

test_that("p = 3 engine matches the Tukey CDF when equicorrelated", {
  for (rho in c(-0.4, 0, 0.4, 0.9)) {
    pars <- mvnrange:::.parse_maxdiff_params(3, 0, 1, rho)
    q <- c(0.1, 0.5, 1, 2, 3.5)
    expect_equal(
      mvnrange:::.pmaxdiff_p3_exact(q, pars),
      stats::ptukey(q / sqrt(1 - rho), nmeans = 3, df = Inf),
      tolerance = 1e-9
    )
  }
})

test_that("Bivariate normal CDF agrees with an adaptive-quadrature reference", {
  # Phi2(h, k; rho) = int_{-Inf}^{h} phi(x) Phi((k - rho x) / sqrt(1 - rho^2)) dx
  ref_bvn <- function(h, k, rho) {
    t <- sqrt(1 - rho^2)
    stats::integrate(function(x) stats::dnorm(x) * stats::pnorm((k - rho * x) / t),
                     -Inf, h, rel.tol = 1e-12, abs.tol = 0)$value
  }
  set.seed(7)
  h <- stats::rnorm(40, sd = 1.5)
  k <- stats::rnorm(40, sd = 1.5)
  for (rho in c(-0.99, -0.5, 0, 0.5, 0.95, 0.99)) {
    ref <- mapply(ref_bvn, h, k, MoreArgs = list(rho = rho))
    expect_equal(mvnrange:::.bvn_cdf(h, k, mvnrange:::.bvn_setup(rho)), ref, tolerance = 1e-8)
  }
})

test_that("p = 3 engine is exact for heterogeneous inputs and monotone", {
  mu3 <- c(0, 3, -2)
  sd3 <- c(0.5, 2, 1)
  R3 <- matrix(c(1, -0.4, 0.3, -0.4, 1, -0.2, 0.3, -0.2, 1), 3)
  q <- seq(0.1, 15, length.out = 60)
  cdf <- pmaxdiff(q, p = 3, mean = mu3, sd = sd3, cor = R3)
  expect_true(all(diff(cdf) >= -1e-12))
  expect_equal(pmaxdiff(Inf, p = 3, mean = mu3, sd = sd3, cor = R3), 1)
  expect_equal(pmaxdiff(0, p = 3, mean = mu3, sd = sd3, cor = R3), 0)
  pr <- c(0.1, 0.5, 0.9)
  expect_equal(pmaxdiff(qmaxdiff(pr, 3, mu3, sd3, R3), 3, mu3, sd3, R3), pr, tolerance = 1e-6)
  # p = 3 always uses the exact engine under "auto"
  expect_equal(mvnrange:::.resolve_engine(mvnrange:::.parse_maxdiff_params(3, mu3, sd3, R3), "auto")$engine, "p3")
})

test_that("Factor engine agrees with exact engines on structures it represents exactly", {
  # p = 3 with a rank-2 factor structure is represented exactly
  L3 <- matrix(c(0.8, 0.3, 0.7, 0.4, 0.5, 0.6), 3, byrow = TRUE)
  R3 <- tcrossprod(L3)
  diag(R3) <- 1
  mu3 <- c(0, 1, 2)
  sd3 <- c(1, 2, 1.5)
  q <- c(1, 2, 3, 5)
  expect_equal(
    pmaxdiff(q, 3, mu3, sd3, R3, method = "factor", factor_rank = 2),
    pmaxdiff(q, 3, mu3, sd3, R3, method = "exact"),
    tolerance = 1e-6
  )
  # rank 1 with strongly heterogeneous SDs (ratio 10): the inner rule must
  # resolve features of width s_j / s_k (a fixed 21-node rule erred by ~3e-2)
  l <- c(0.8, 0.7, 0.6)
  R1 <- tcrossprod(l)
  diag(R1) <- 1
  q1 <- c(1, 3, 6, 10, 20)
  expect_equal(
    pmaxdiff(q1, 3, c(0, 1, 2), c(1, 1, 10), R1, method = "factor", factor_rank = 1),
    pmaxdiff(q1, 3, c(0, 1, 2), c(1, 1, 10), R1, method = "exact"),
    tolerance = 1e-6
  )
  # rank-1 equicorrelated structure matches Tukey
  expect_equal(
    pmaxdiff(q, 6, 0, 1, 0.5, method = "factor", factor_rank = 1),
    pmaxdiff(q, 6, 0, 1, 0.5, method = "exact"),
    tolerance = 1e-7
  )
  # large p: the minimum of p margins sits far in the tail, which a fixed
  # 21-node inner rule missed (errors of a few 1e-3 at p = 20 to 50)
  for (pp in c(20, 50)) {
    l <- rep(0.3, pp)
    Rp <- tcrossprod(l)
    diag(Rp) <- 1
    expect_equal(
      pmaxdiff(c(3, 5, 7), pp, cor = Rp, method = "factor", factor_rank = 1),
      pmaxdiff(c(3, 5, 7), pp, cor = 0.09),
      tolerance = 1e-6
    )
  }
})

test_that("Factor engine is monotone, bounded and invariant to dropped negligible mass", {
  L <- matrix(c(0.9, 0.2, 0.8, 0.3, 0.7, 0.4, 0.5, 0.6, 0.3, 0.7), 5, byrow = TRUE)
  R <- tcrossprod(L)
  diag(R) <- 1
  mu <- c(0, 5, 10, 2, 7)
  pars <- mvnrange:::.parse_maxdiff_params(5, mu, 1, R)
  fit <- mvnrange:::.fit_factor_corr(R, 2L)
  q <- seq(0.5, 20, length.out = 40)
  cdf <- mvnrange:::.pmaxdiff_factor_gh(q, pars, fit)
  expect_true(all(diff(cdf) >= -1e-12))
  expect_true(all(cdf >= 0 & cdf <= 1))
  expect_equal(cdf, mvnrange:::.pmaxdiff_factor_gh(q, pars, fit, drop_tol = 0), tolerance = 1e-12)
})

test_that("Default factor quadrature is converged to ~1e-6 or better", {
  L2 <- matrix(c(.96, .2, .95, .25, .9, .4, .8, .55, .5, .85, .3, .93), 6, byrow = TRUE)
  R2 <- tcrossprod(L2)
  diag(R2) <- 1
  for (sdv in list(1, c(1, 2, 0.5, 1, 3, 1))) {
    pars <- mvnrange:::.parse_maxdiff_params(6, 0, sdv, R2)
    fit <- mvnrange:::.fit_factor_corr(R2, 2L)
    q <- c(0.5, 1, 2, 3) * mean(pars$sigma)
    expect_equal(
      mvnrange:::.pmaxdiff_factor_gh(q, pars, fit),
      mvnrange:::.pmaxdiff_factor_gh(q, pars, fit, n_gh = 121L, n_inner = 101L),
      tolerance = 1e-6
    )
  }
  # node count grows with the sharpness of P(M <= c | F) in F
  expect_gt(mvnrange:::.default_n_gh(2L, 3), mvnrange:::.default_n_gh(2L, 0.5))
  # unequal SDs sharpen the transition, so they need more nodes
  pars_h <- mvnrange:::.parse_maxdiff_params(6, 0, c(1, 1, 1, 10, 10, 10), R2)
  pars_1 <- mvnrange:::.parse_maxdiff_params(6, 0, 1, R2)
  fit <- mvnrange:::.fit_factor_corr(R2, 2L)
  expect_gt(mvnrange:::.factor_plan(pars_h, fit)$n_needed, mvnrange:::.factor_plan(pars_1, fit)$n_needed)
})

test_that("Auto rank selection tries ranks in increasing order", {
  # exact rank-1 structure whose top eigenvalue explains only ~55% of tr(R)
  l <- c(.8, .7, .6, .75, .65)
  R <- tcrossprod(l)
  diag(R) <- 1
  e <- maxdiff_engine(5, cor = R)
  expect_equal(e$engine, "factor")
  expect_equal(e$factor_rank, 1L)
  # exact rank-2 structure in p = 8 (top-two share ~0.67)
  L <- cbind(c(.8, .75, .7, .2, .15, .1, .6, .5), c(.1, .2, .15, .8, .75, .7, .4, .5))
  R8 <- tcrossprod(L)
  diag(R8) <- 1
  e8 <- maxdiff_engine(8, cor = R8)
  expect_equal(e8$engine, "factor")
  expect_equal(e8$factor_rank, 2L)
  # the optional explained-variance screen can still exclude it
  expect_equal(maxdiff_engine(8, cor = R8, cve_thresh = 0.85)$engine, "qmc")
  # loadings up to 0.98 (unique variance < 0.04) are now fitted exactly
  l2 <- c(.97, .95, .96, .9, .98)
  Rh <- tcrossprod(l2)
  diag(Rh) <- 1
  eh <- maxdiff_engine(5, cor = Rh)
  expect_equal(eh$factor_rank, 1L)
  expect_lt(eh$factor_misfit, 1e-6)
})

test_that("Compiled factor kernel matches the plain-R reference", {
  L <- matrix(c(.92, .10, .90, .18, .86, .30, .78, .48, .60, .72, .40, .85, .25, .90, .15, .92), 8, byrow = TRUE)
  R <- tcrossprod(L)
  diag(R) <- 1
  cases <- list(
    list(mu = c(20, 20, 20, 20, 20, 70.1, 50, 40), sd = c(5.5, 5.4, 5.4, 4.9, 5.5, 15.6, 11.9, 8.8), R = R, r = 2L),
    list(mu = 0, sd = 1, R = R, r = 2L),
    list(mu = 0, sd = 1, R = R, r = 3L),
    list(mu = c(0, 1, 2, 0, 1, 2), sd = 1, R = { l <- c(.9, .8, .7, .6, .85, .75); m <- tcrossprod(l); diag(m) <- 1; m }, r = 1L)
  )
  for (cs in cases) {
    pars <- mvnrange:::.parse_maxdiff_params(nrow(cs$R), cs$mu, cs$sd, cs$R)
    fit <- mvnrange:::.fit_factor_corr(cs$R, cs$r)
    q <- c(-1, 0, 0.3, 1, 3, 8, 30, 200) * max(1, mean(pars$sigma))
    expect_equal(
      mvnrange:::.pmaxdiff_factor_gh(q, pars, fit, n_gh = 15L),
      ref_factor_cdf(q, pars, fit, n_gh = 15L),
      tolerance = 1e-12
    )
  }
  # NA passes through the kernel
  pars <- mvnrange:::.parse_maxdiff_params(8, 0, 1, R)
  fit <- mvnrange:::.fit_factor_corr(R, 2L)
  expect_true(is.na(mvnrange:::.pmaxdiff_factor_gh(NA_real_, pars, fit, n_gh = 9L)))
})

test_that("Compiled row range matches plain R", {
  set.seed(3)
  X <- matrix(stats::rnorm(500 * 7), 500, 7)
  mu <- seq(-2, 4, length.out = 7)
  expect_equal(mvnrange:::.row_range(X, mu), ref_row_range(X, mu), tolerance = 1e-14)
  expect_equal(mvnrange:::.row_range(X[, 1, drop = FALSE], 0), rep(0, 500))
})

test_that("Cached sorted QMC ranges are reused and quantiles match stats::quantile", {
  pars <- mvnrange:::.parse_maxdiff_params(5, c(0, 1, 2, 0, 1), c(1, 2, 1, 1.5, 1), 0.3)
  a <- mvnrange:::.sim_qmc_ranges(2^12, pars, seed = 1)
  b <- mvnrange:::.sim_qmc_ranges(2^12, pars, seed = 1)
  expect_identical(a, b)
  expect_false(is.unsorted(a))
  pr <- c(0, 0.01, 0.1, 0.5, 0.9, 0.999, 1)
  expect_equal(
    mvnrange:::.quantile8_sorted(a, pr),
    as.numeric(stats::quantile(a, pr, type = 8, names = FALSE)),
    tolerance = 1e-12
  )
  # CDF via findInterval equals the empirical CDF
  qq <- c(0.5, 2, 4, 6)
  expect_equal(findInterval(qq, a) / length(a), stats::ecdf(a)(qq))
})

test_that("Centered moments match adaptive integration", {
  mu3 <- c(0, 0.5, 1)
  pars <- mvnrange:::.parse_maxdiff_params(3, mu3, c(1, 1.5, 2), 0.3)
  eng <- mvnrange:::.resolve_engine(pars, "auto")
  mom <- mvnrange:::.moments_det(pars, eng)
  ub <- mvnrange:::.maxdiff_upper_bound(pars)
  sf <- function(x) mvnrange:::.sf_eval(x, pars, eng)
  e1 <- stats::integrate(sf, 0, ub, rel.tol = 1e-10, subdivisions = 500L)$value
  e2 <- 2 * stats::integrate(function(x) x * sf(x), 0, ub, rel.tol = 1e-10, subdivisions = 500L)$value
  # p = 3 CDF error is ~1e-9, so the moments cannot be tighter than that
  expect_equal(mom$m1, e1, tolerance = 1e-8)
  expect_equal(mom$var, e2 - e1^2, tolerance = 1e-7)
})
