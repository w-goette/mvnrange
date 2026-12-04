# Regression tests for bugs fixed after the initial release, plus coverage of
# tails, densities, quantile edge cases and argument validation.

R3h <- matrix(c(1, -0.4, 0.3, -0.4, 1, -0.2, 0.3, -0.2, 1), 3)
mu3h <- c(0, 3, -2)
sd3h <- c(0.5, 2, 1)

L5 <- matrix(c(0.9, 0.2, 0.8, 0.3, 0.7, 0.4, 0.5, 0.6, 0.3, 0.7), 5, byrow = TRUE)
R5 <- tcrossprod(L5)
diag(R5) <- 1
mu5 <- c(0, 5, 10, 2, 7)

random_cor <- function(p, seed) {
  set.seed(seed)
  A <- matrix(stats::rnorm(p * (p + 5)), p)
  stats::cov2cor(tcrossprod(A))
}

test_that("seed = NULL gives fresh, uncached QMC draws", {
  set.seed(1)
  a <- pmaxdiff(2, 6, mean = 1:6, cor = 0.1, method = "qmc", n_sim = 2^10, seed = NULL)
  b <- pmaxdiff(2, 6, mean = 1:6, cor = 0.1, method = "qmc", n_sim = 2^10, seed = NULL)
  expect_true(is.finite(a) && a >= 0 && a <= 1)
  expect_false(identical(
    mvnrange:::.sim_qmc_ranges(2^10, mvnrange:::.parse_maxdiff_params(6, 1:6, 1, 0.1), seed = NULL),
    mvnrange:::.sim_qmc_ranges(2^10, mvnrange:::.parse_maxdiff_params(6, 1:6, 1, 0.1), seed = NULL)
  ))
})

test_that("QMC engine works in high dimension (cache key no longer overflows)", {
  for (pp in c(25L, 40L)) {
    R <- random_cor(pp, pp)
    v <- pmaxdiff(c(5, 8), pp, cor = R, method = "qmc", n_sim = 2^10)
    expect_true(all(is.finite(v)))
    expect_true(v[1] <= v[2])
  }
})

test_that("QMC cache is FIFO, exact-match, and reused", {
  rm(list = ls(mvnrange:::.qmc_cache), envir = mvnrange:::.qmc_cache)
  assign("entries", list(), envir = mvnrange:::.qmc_cache)
  pars <- lapply(1:5, function(i) mvnrange:::.parse_maxdiff_params(4, c(0, i, 0, 1), 1, 0.2))
  for (pr in pars) mvnrange:::.sim_qmc_ranges(2^8, pr, seed = 1)
  ents <- mvnrange:::.qmc_cache$entries
  expect_length(ents, 4L)
  # The oldest (first) entry was evicted, the newest four kept in order
  expect_equal(vapply(ents, function(e) e$mu[2], numeric(1)), 2:5)
})

test_that("Fixed-seed QMC does not alter the session RNG stream", {
  R <- random_cor(6, 3)
  set.seed(11)
  a <- stats::runif(3)
  set.seed(11)
  invisible(pmaxdiff(3, 6, cor = R, method = "qmc", n_sim = 2^10, seed = 99))
  b <- stats::runif(3)
  expect_identical(a, b)
})

test_that("factor_rank is validated under every method", {
  expect_error(pmaxdiff(2, 5, cor = R5, factor_rank = 0), "factor_rank")
  expect_error(pmaxdiff(2, 5, cor = R5, factor_rank = 9), "factor_rank")
  expect_error(pmaxdiff(2, 5, cor = R5, factor_rank = 1.7), "factor_rank")
  expect_error(pmaxdiff(2, 5, cor = R5, method = "factor", factor_rank = 5), "factor_rank")
  expect_error(pmaxdiff(2, 5, cor = R5, factor_rank = c(1, 2)), "factor_rank")
  expect_equal(maxdiff_engine(5, cor = R5, factor_rank = 1)$factor_rank, 1L)
})

test_that("method = 'exact' errors when no exact engine applies", {
  expect_error(pmaxdiff(2, 5, mean = mu5, cor = R5, method = "exact"), "Exact")
})

test_that("Analytic factor-model gradient matches finite differences", {
  R <- random_cor(7, 5)
  fit <- mvnrange:::.fit_factor_corr(R, 2L)
  # The fit should be a stationary point: perturbing loadings cannot improve it
  obj <- function(L) { D <- R - tcrossprod(L); diag(D) <- 0; sum(D^2) }
  f0 <- obj(fit$Lambda)
  set.seed(2)
  for (i in 1:5) {
    E <- matrix(stats::rnorm(length(fit$Lambda), sd = 1e-3), nrow(fit$Lambda))
    expect_gte(obj(fit$Lambda + E) - f0, -1e-6)
  }
  expect_true(all(fit$psi >= 0.005 - 1e-12))
})

test_that("Upper tails are computed directly, without 1 - F cancellation", {
  expect_equal(pmaxdiff(12, 2, lower.tail = FALSE), 2 * stats::pnorm(-12 / sqrt(2)), tolerance = 1e-12)
  # iid range: for large w, P(M > w) ~ choose(p, 2) * 2 * Phi(-w / sqrt(2)) to
  # leading order; stats::ptukey() computes 1 - F and returns 0 for w >= 16
  for (w in c(12, 16, 20, 30)) {
    lead <- choose(5, 2) * 2 * stats::pnorm(-w / sqrt(2))
    expect_equal(pmaxdiff(w, 5, lower.tail = FALSE), lead, tolerance = 0.06)
  }
  expect_equal(pmaxdiff(60, 5, lower.tail = FALSE, log.p = TRUE),
               log(choose(5, 2) * 2) + stats::pnorm(-60 / sqrt(2), log.p = TRUE), tolerance = 1e-3)
  # p = 3 engine: direct survival function against the exact iid range
  # (equicorrelated input forced through the p = 3 quadrature)
  for (rho in c(0.3, -0.4)) {
    pars <- mvnrange:::.parse_maxdiff_params(3, 0, 1, rho)
    ev <- mvnrange:::.make_p3_eval(pars)
    q <- sqrt(1 - rho) * c(3, 6, 8)
    expect_equal(ev(q, "sf")$S, pmaxdiff(q, 3, cor = rho, lower.tail = FALSE), tolerance = 1e-7)
  }
  # lower.tail = FALSE is the complement for every engine
  q <- c(0.5, 2, 5)
  for (args in list(
    list(p = 2, mean = c(0, 1), sd = c(1, 2), cor = 0.3),
    list(p = 4, cor = 0.4),
    list(p = 3, mean = mu3h, sd = sd3h, cor = R3h),
    list(p = 5, mean = mu5, cor = R5, method = "factor"),
    list(p = 5, mean = mu5, cor = R5, method = "qmc", n_sim = 2^12)
  )) {
    lo <- do.call(pmaxdiff, c(list(q = q), args))
    up <- do.call(pmaxdiff, c(list(q = q, lower.tail = FALSE), args))
    expect_equal(lo + up, rep(1, 3), tolerance = 1e-9)
    expect_equal(do.call(pmaxdiff, c(list(q = q, log.p = TRUE), args)), log(lo), tolerance = 1e-12)
  }
})

test_that("Tiny tail probabilities give finite quantiles with full relative precision", {
  for (args in list(
    list(p = 2, mean = c(0, 1), sd = c(1, 2), cor = 0.3),
    list(p = 5),
    list(p = 200),
    list(p = 3, mean = mu3h, sd = sd3h, cor = R3h),
    list(p = 5, mean = mu5, cor = R5, method = "factor")
  )) {
    pr <- c(1e-10, 1e-17, 1e-30)
    qu <- do.call(qmaxdiff, c(list(prob = pr, lower.tail = FALSE), args))
    expect_true(all(is.finite(qu)))
    expect_false(is.unsorted(qu))
    expect_equal(do.call(pmaxdiff, c(list(q = qu, lower.tail = FALSE), args)), pr, tolerance = 1e-10)
    # same targets given as log probabilities close to 0 in the lower tail
    ql <- do.call(qmaxdiff, c(list(prob = log1p(-pr), log.p = TRUE), args))
    expect_equal(ql[1], qu[1], tolerance = 1e-8)
  }
  # lower tail far below 1e-10 (exact engines with accurate small-q CDFs)
  for (args in list(list(p = 2, mean = c(0, 1), sd = c(1, 2), cor = 0.3), list(p = 5), list(p = 200))) {
    ql <- do.call(qmaxdiff, c(list(prob = c(1e-12, 1e-20)), args))
    expect_equal(do.call(pmaxdiff, c(list(q = ql), args)), c(1e-12, 1e-20), tolerance = 1e-10)
  }
})

test_that("Variance has no m2 - m1^2 cancellation for well-separated means", {
  for (sh in c(1e3, 1e5)) {
    # range is X3 - X1 to within negligible probability here
    expect_equal(vmaxdiff(3, mean = c(0, sh, 2 * sh), sd = c(1, 2, 3), cor = 0.3),
                 1 + 9 - 2 * 0.3 * 3, tolerance = 1e-8)
  }
  expect_equal(vmaxdiff(2, mean = c(0, 1e8)), 2, tolerance = 1e-12)
  # iid range variances (Tippett, 1925): p = 2 is 2 - 4 / pi
  expect_equal(vmaxdiff(2, cor = 0.5) / 0.5, 2 - 4 / pi, tolerance = 1e-12)
  expect_equal(vmaxdiff(5, cor = 0.1), 0.9 * vmaxdiff(5), tolerance = 1e-10)
})

test_that("Studentized-range engine is accurate where stats::ptukey is not", {
  # p = 200: ptukey errs by ~2.5e-6; compare with an independent integral
  ref <- function(w, p) stats::integrate(function(x) {
    p * stats::dnorm(x) * (stats::pnorm(x + w) - stats::pnorm(x))^(p - 1)
  }, -10, 10, rel.tol = 1e-12, subdivisions = 2000L)$value
  for (w in c(4, 5, 6)) expect_equal(pmaxdiff(w, 200), ref(w, 200), tolerance = 1e-10)
})

test_that("NA, Inf, zero and negative inputs are handled consistently", {
  for (args in list(
    list(p = 2, mean = c(0, 1)),
    list(p = 4, cor = 0.4),
    list(p = 3, mean = mu3h, sd = sd3h, cor = R3h),
    list(p = 5, mean = mu5, cor = R5, method = "factor"),
    list(p = 5, mean = mu5, cor = R5, method = "qmc", n_sim = 2^10)
  )) {
    P <- do.call(pmaxdiff, c(list(q = c(NA, -1, 0, Inf)), args))
    expect_true(is.na(P[1]))
    expect_equal(P[2:4], c(0, 0, 1))
    D <- do.call(dmaxdiff, c(list(x = c(NA, -1, Inf)), args))
    expect_true(is.na(D[1]))
    expect_equal(D[2:3], c(0, 0))
    Q <- do.call(qmaxdiff, c(list(prob = c(NA, 0, 1)), args))
    expect_true(is.na(Q[1]))
    expect_equal(Q[2:3], c(0, Inf))
  }
  expect_true(is.na(pmaxdiff(NA, 3)))
  expect_true(is.na(dmaxdiff(NA, 3)))
  expect_true(is.na(qmaxdiff(NA, 3)))
  expect_error(qmaxdiff(c(-0.1, 0.5), 3), "\\[0, 1\\]")
  expect_error(qmaxdiff(1.1, 3), "\\[0, 1\\]")
  expect_error(qmaxdiff("a", 3), "numeric")
  expect_equal(dmaxdiff(-1, 3, log = TRUE), -Inf)
})

test_that("Densities match finite differences of the CDF for every deterministic engine", {
  x <- c(0.3, 1, 2.5, 4)
  for (args in list(
    list(p = 2, mean = c(0, 1), sd = c(1, 2), cor = 0.3),
    list(p = 6, cor = -0.1),
    list(p = 3, mean = mu3h, sd = sd3h, cor = R3h),
    list(p = 5, mean = mu5, cor = R5, method = "factor")
  )) {
    h <- 1e-4
    fd <- (do.call(pmaxdiff, c(list(q = x + h), args)) -
             do.call(pmaxdiff, c(list(q = x - h), args))) / (2 * h)
    expect_equal(do.call(dmaxdiff, c(list(x = x), args)), fd, tolerance = 1e-5)
    expect_equal(do.call(dmaxdiff, c(list(x = x, log = TRUE), args)),
                 log(do.call(dmaxdiff, c(list(x = x), args))))
  }
})

test_that("Densities integrate to 1 and reproduce the mean", {
  for (args in list(
    list(p = 2, mean = c(0, 1), sd = c(1, 2), cor = 0.3),
    list(p = 6, cor = 0.2),
    list(p = 3, mean = mu3h, sd = sd3h, cor = R3h),
    list(p = 5, mean = mu5, cor = R5, method = "factor")
  )) {
    f <- function(x) do.call(dmaxdiff, c(list(x = x), args))
    ub <- 40
    expect_equal(stats::integrate(f, 0, ub, subdivisions = 500L)$value, 1, tolerance = 1e-6)
    expect_equal(stats::integrate(function(x) x * f(x), 0, ub, subdivisions = 500L)$value,
                 do.call(emaxdiff, args), tolerance = 1e-6)
  }
  # QMC kernel density estimate integrates to ~1
  f <- function(x) dmaxdiff(x, 5, mean = mu5, cor = R5, method = "qmc", n_sim = 2^14)
  expect_equal(stats::integrate(f, 0, 40, subdivisions = 500L)$value, 1, tolerance = 1e-2)
})

test_that("p = 2 moments are exact, including the degenerate case", {
  mu_d <- 1.3
  sd_d <- sqrt(1 + 4 - 2 * 0.3 * 2)
  ex <- sd_d * sqrt(2 / pi) * exp(-mu_d^2 / (2 * sd_d^2)) + mu_d * (2 * stats::pnorm(mu_d / sd_d) - 1)
  expect_equal(emaxdiff(2, c(1.3, 0), c(1, 2), 0.3), ex, tolerance = 1e-12)
  expect_equal(vmaxdiff(2, c(1.3, 0), c(1, 2), 0.3), mu_d^2 + sd_d^2 - ex^2, tolerance = 1e-12)
  # perfectly correlated, equal sd: |X1 - X2| = |mu1 - mu2| almost surely
  expect_equal(emaxdiff(2, c(0, 2), cor = matrix(1, 2, 2)), 2)
  expect_equal(vmaxdiff(2, c(0, 2), cor = matrix(1, 2, 2)), 0)
})

test_that("Quantiles invert the CDF across engines and tails", {
  pr <- c(1e-6, 0.01, 0.3, 0.7, 0.99, 1 - 1e-6)
  for (args in list(
    list(p = 2, mean = c(0, 1), sd = c(1, 2), cor = 0.3),
    list(p = 2),
    list(p = 7, cor = 0.25),
    list(p = 3, mean = mu3h, sd = sd3h, cor = R3h),
    list(p = 5, mean = mu5, cor = R5, method = "factor")
  )) {
    qs <- do.call(qmaxdiff, c(list(prob = pr), args))
    expect_false(is.unsorted(qs))
    expect_equal(do.call(pmaxdiff, c(list(q = qs), args)), pr, tolerance = 1e-7)
    qu <- do.call(qmaxdiff, c(list(prob = 1 - pr, lower.tail = FALSE), args))
    expect_equal(qu, qs, tolerance = 1e-6)
    ql <- do.call(qmaxdiff, c(list(prob = log(pr), log.p = TRUE), args))
    expect_equal(ql, qs, tolerance = 1e-7)
  }
  # far lower tail of the Studentized range (qtukey alone returns 0 here)
  q8 <- qmaxdiff(1e-8, 3, cor = 0.1)
  expect_gt(q8, 0)
  expect_equal(pmaxdiff(q8, 3, cor = 0.1), 1e-8, tolerance = 1e-8)
})

test_that("Newton-based quantiles agree with uniroot", {
  args <- list(p = 5, mean = mu5, cor = R5, method = "factor")
  pr <- c(0.05, 0.5, 0.95)
  qs <- do.call(qmaxdiff, c(list(prob = pr), args))
  ref <- vapply(pr, function(a) stats::uniroot(
    function(x) do.call(pmaxdiff, c(list(q = x), args)) - a,
    c(0, 50), tol = 1e-12)$root, numeric(1))
  expect_equal(qs, ref, tolerance = 1e-8)
})

test_that("Compiled kernel modes are consistent", {
  pars <- mvnrange:::.parse_maxdiff_params(5, mu5, 1, R5)
  fit <- mvnrange:::.fit_factor_corr(R5, 2L)
  fn <- mvnrange:::.make_factor_cdf(pars, fit, n_gh = 15L)
  q <- c(-1, 0, 0.5, 3, 8, NA, Inf)
  n <- length(q)
  all3 <- fn(q, 7L)
  expect_equal(all3[seq_len(n)], fn(q, 1L))
  expect_equal(all3[n + seq_len(n)], fn(q, 2L))
  expect_equal(all3[2 * n + seq_len(n)], fn(q, 4L))
  # the survival function is the exact complement under the same quadrature
  ok <- !is.na(q)
  expect_equal(fn(q, 1L)[ok] + fn(q, 4L)[ok], rep(1, sum(ok)), tolerance = 1e-14)
  # batched and one-at-a-time CDF values are identical
  qq <- c(0.5, 3, 8)
  expect_identical(fn(qq, 1L), vapply(qq, function(v) fn(v, 1L), numeric(1)))
})

test_that("maxdiff_engine reports the engine and diagnostics", {
  expect_equal(maxdiff_engine(2)$engine, "p2")
  expect_equal(maxdiff_engine(5, cor = -0.2)$engine, "tukey")
  expect_equal(maxdiff_engine(3, mu3h, sd3h, R3h)$engine, "p3")
  e <- maxdiff_engine(5, mean = mu5, cor = R5)
  expect_equal(e$engine, "factor")
  expect_false(e$exact)
  expect_true(e$factor_rmse <= 0.02)
  expect_true(is.integer(e$n_gh))
  expect_true(e$n_gh >= e$n_gh_needed)
  expect_lt(e$factor_misfit, 0.005)
  q <- maxdiff_engine(12, cor = random_cor(12, 4))
  expect_equal(q$engine, "qmc")
  expect_true(q$qmc_generator %in% c("sobol-owen", "sobol-shift", "antithetic-mc"))
})

test_that("Correlation matrix validation", {
  expect_error(pmaxdiff(1, 3, cor = matrix(c(1, .5, .2, .4, 1, .3, .2, .3, 1), 3)), "symmetric")
  bad_diag <- diag(3); bad_diag[1, 1] <- 0.9
  expect_error(pmaxdiff(1, 3, cor = bad_diag), "Diagonal")
  big <- matrix(1.2, 3, 3); diag(big) <- 1
  expect_error(pmaxdiff(1, 3, cor = big), "\\[-1, 1\\]")
  indef <- matrix(-0.9, 4, 4); diag(indef) <- 1
  expect_error(pmaxdiff(1, 4, cor = indef), "positive semi-definite")
  # mildly indefinite (rounded) matrix: warns and projects in simulation
  a <- 0.66  # smallest eigenvalue ~ -0.03
  R <- matrix(c(1, a, a, 0,
                a, 1, a, a,
                a, a, 1, a,
                0, a, a, 1), 4)
  expect_gt(-min(eigen(R)$values), 0.01)
  expect_warning(rmaxdiff(10, 4, cor = R), "PSD")
  # every engine sees the same projected matrix
  expect_warning(P <- mvnrange:::.parse_maxdiff_params(4, 0, 1, R), "PSD")
  expect_gte(min(eigen(P$R, only.values = TRUE)$values), -1e-12)
  expect_equal(diag(P$R), rep(1, 4))
  R3i <- matrix(c(1, .9, -.3, .9, 1, .15, -.3, .15, 1), 3)
  expect_lt(min(eigen(R3i)$values), 0)
  ex <- suppressWarnings(pmaxdiff(c(0.5, 1, 2), 3, cor = R3i))
  sim <- suppressWarnings(pmaxdiff(c(0.5, 1, 2), 3, cor = R3i, method = "qmc", n_sim = 2^20))
  expect_equal(ex, sim, tolerance = 2e-3)
  # named dimnames do not break symmetry checks
  Rn <- R5; dimnames(Rn) <- list(letters[1:5], LETTERS[1:5])
  expect_equal(pmaxdiff(3, 5, cor = Rn), pmaxdiff(3, 5, cor = R5))
})

test_that("rmaxdiff edge cases and reproducibility", {
  expect_length(rmaxdiff(0, 4), 0L)
  expect_error(rmaxdiff(-1, 4), "non-negative")
  expect_error(rmaxdiff(2.5, 4), "non-negative")
  set.seed(5); a <- rmaxdiff(50, 4, mean = 1:4, cor = 0.3)
  set.seed(5); b <- rmaxdiff(50, 4, mean = 1:4, cor = 0.3)
  expect_identical(a, b)
  expect_true(all(a >= 0))
})

test_that("Pseudo-random fallback (no qrng) is reproducible and leaves the RNG alone", {
  local_mocked_bindings(.qmc_generator = function() "antithetic-mc")
  R <- random_cor(6, 8)
  pars <- mvnrange:::.parse_maxdiff_params(6, 0, 1, R)
  set.seed(21)
  a <- stats::runif(2)
  set.seed(21)
  r1 <- mvnrange:::.sim_qmc_ranges(2^10 + 1, pars, seed = 123)
  b <- stats::runif(2)
  expect_identical(a, b)
  rm(list = ls(mvnrange:::.qmc_cache), envir = mvnrange:::.qmc_cache)
  assign("entries", list(), envir = mvnrange:::.qmc_cache)
  r2 <- mvnrange:::.sim_qmc_ranges(2^10 + 1, pars, seed = 123)
  expect_identical(r1, r2)
  expect_length(r1, 2^10 + 1)
})
