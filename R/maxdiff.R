# ==============================================================================
# Generalized Maximum Pairwise MVN Discrepancy Distribution
# Functions: dmaxdiff, pmaxdiff, qmaxdiff, rmaxdiff, emaxdiff, vmaxdiff,
#            maxdiff_engine
# ==============================================================================

# Symmetric PSD Matrix Square Root (input already projected at parse time;
# clipping here only absorbs eigenvalues that are negative by rounding)
.sqrt_cov <- function(Sigma) {
  eig <- eigen(Sigma, symmetric = TRUE)
  vals <- pmax(eig$values, 0.0)
  eig$vectors %*% (t(eig$vectors) * sqrt(vals))
}

# Gauss-Hermite Nodes and Weights for Standard Normal `E[g(Z)]`, `Z ~ N(0, 1)`
.gh_normal_quad <- local({
  cache <- list()
  function(n_nodes = 21L) {
    key <- as.character(n_nodes)
    if (is.null(cache[[key]])) {
      if (n_nodes == 1L) {
        out <- list(nodes = 0.0, weights = 1.0)
      } else {
        i <- seq_len(n_nodes - 1L)
        a <- sqrt(i / 2.0)
        J <- matrix(0.0, nrow = n_nodes, ncol = n_nodes)
        J[cbind(i, i + 1L)] <- a
        J[cbind(i + 1L, i)] <- a
        eig <- eigen(J, symmetric = TRUE)
        out <- list(nodes = sqrt(2.0) * eig$values, weights = eig$vectors[1L, ]^2)
      }
      cache[[key]] <<- out
    }
    cache[[key]]
  }
})

# Fit Minimum-Residual Rank-r Factor Model R ~ Lambda %*% t(Lambda) + diag(psi)
#
# Loadings are parameterized as L_i = m U_i / sqrt(1 + |U_i|^2) (m = sqrt(1 -
# min_psi)) so every unique variance stays >= min_psi. The objective is the sum
# of squared off-diagonal residuals; its gradient with respect to L is
# -4 D L (D the off-diagonal residual matrix), chained through the
# parameterization, so BFGS needs no finite-difference gradients.
.fit_factor_corr <- function(R, r = 2L, min_psi = 0.005, eig = NULL) {
  p <- nrow(R)
  r <- as.integer(r)
  max_norm <- sqrt(1.0 - min_psi)

  if (is.null(eig)) eig <- eigen(R, symmetric = TRUE)
  vals <- pmax(eig$values[seq_len(r)], 1e-4)
  L0 <- eig$vectors[, seq_len(r), drop = FALSE] %*% diag(sqrt(vals), r, r)
  norms0 <- sqrt(rowSums(L0^2))
  scale0 <- ifelse(norms0 >= max_norm * 0.99, (max_norm * 0.99) / norms0, 1.0)
  L0 <- L0 * scale0
  U0 <- L0 / sqrt(pmax(1e-8, max_norm^2 - rowSums(L0^2)))

  Roff <- R
  diag(Roff) <- 0.0

  resid <- function(L) {
    D <- Roff - tcrossprod(L)
    diag(D) <- 0.0
    D
  }
  obj_fn <- function(par) {
    U <- matrix(par, nrow = p, ncol = r)
    L <- max_norm * U / sqrt(1.0 + rowSums(U^2))
    sum(resid(L)^2)
  }
  grad_fn <- function(par) {
    U <- matrix(par, nrow = p, ncol = r)
    nrm <- sqrt(1.0 + rowSums(U^2))
    L <- max_norm * U / nrm
    G <- -4.0 * (resid(L) %*% L)
    as.vector(max_norm * (G / nrm - U * (rowSums(U * G) / nrm^3)))
  }

  opt <- stats::optim(
    as.vector(U0), obj_fn, grad_fn, method = "BFGS",
    control = list(maxit = 500L, reltol = 1e-10)
  )
  U <- matrix(opt$par, nrow = p, ncol = r)
  L <- max_norm * U / sqrt(1.0 + rowSums(U^2))
  psi <- 1.0 - rowSums(L^2)

  off_diag <- resid(L)[row(R) != col(R)]
  rmse <- sqrt(mean(off_diag^2))

  list(Lambda = L, psi = psi, rmse = rmse)
}

# Relative Misfit of a Fitted Factor Model on the Scale of Pairwise Differences
#
# The range depends on Sigma only through Var(X_i - X_j) =
# s_i^2 + s_j^2 - 2 s_i s_j R_ij, so a correlation error delta matters
# relative to that variance: misfit = max_{i < j} 2 s_i s_j |delta_ij| /
# Var(X_i - X_j). Absolute residuals understate the error when correlations
# are high (small difference variances).
.factor_misfit <- function(pars, fit) {
  sg <- pars$sigma
  D <- abs(pars$R - tcrossprod(fit$Lambda)) * (2.0 * tcrossprod(sg))
  V <- outer(sg^2, sg^2, "+") - 2.0 * pars$R * tcrossprod(sg)
  ut <- upper.tri(D)
  vals <- D[ut] / pmax(V[ut], 1e-300)
  if (!length(vals)) 0.0 else max(vals)
}

# Low-Rank Screen for method = "auto"
#
# Ranks r = 1, ..., max_rank are tried in increasing order; the first whose
# fitted model has off-diagonal RMSE <= `rmse_thresh`, relative misfit
# <= `misfit_thresh` (a relative misfit of 0.005 gave CDF errors of a few
# 1e-4 or less in calibration) and a Gauss-Hermite grid within budget is
# used. `cve_thresh` (> 0) optionally skips ranks whose top eigenvalues
# explain less than that share of tr(R).
.detect_factor_structure <- function(pars, max_rank = 3L, cve_thresh = 0,
                                     rmse_thresh = 0.02, misfit_thresh = 0.005) {
  R <- pars$R
  p <- nrow(R)
  max_r <- min(as.integer(max_rank), p - 1L)
  if (max_r < 1L) return(list(use_factor = FALSE))

  eig <- eigen(R, symmetric = TRUE)
  eig_vals <- pmax(eig$values, 0.0)
  cve <- cumsum(eig_vals) / sum(eig_vals)

  for (r in seq_len(max_r)) {
    if (cve_thresh > 0 && cve[r] < cve_thresh) next
    fit <- .fit_factor_corr(R, r = r, eig = eig)
    if (fit$rmse > rmse_thresh) next
    if (.factor_misfit(pars, fit) > misfit_thresh) next
    if (!.factor_plan(pars, fit)$within_budget) next
    return(list(use_factor = TRUE, rank = r, cve = cve[r], fit = fit))
  }

  list(use_factor = FALSE)
}

.parse_maxdiff_params <- function(p, mean, sd, cor, tol = 1e-12) {
  if (!is.numeric(p) || length(p) != 1L || is.na(p) || p < 2L || p %% 1 != 0) {
    stop("'p' must be a single integer >= 2.", call. = FALSE)
  }
  p <- as.integer(p)

  if (!is.numeric(mean)) stop("'mean' must be numeric.", call. = FALSE)
  if (!is.numeric(sd)) stop("'sd' must be numeric.", call. = FALSE)
  mu <- if (length(mean) == 1L) rep(as.numeric(mean), p) else as.numeric(mean)
  if (length(mu) != p || any(!is.finite(mu))) {
    stop("'mean' must be a finite scalar or numeric vector of length p.", call. = FALSE)
  }

  sigma <- if (length(sd) == 1L) rep(as.numeric(sd), p) else as.numeric(sd)
  if (length(sigma) != p || any(!is.finite(sigma)) || any(sigma <= 0)) {
    stop("'sd' must be a finite, strictly positive scalar or numeric vector of length p.", call. = FALSE)
  }

  if (is.numeric(cor) && length(cor) == 1L && !is.na(cor)) {
    min_rho <- -1.0 / (p - 1.0)
    if (cor < min_rho - tol || cor >= 1.0) {
      stop(sprintf("Scalar 'cor' must lie in [%g, 1) for p = %d.", min_rho, p), call. = FALSE)
    }
    R <- matrix(as.numeric(cor), nrow = p, ncol = p)
    diag(R) <- 1.0
  } else if (is.matrix(cor) && all(dim(cor) == c(p, p))) {
    R <- as.matrix(cor)
    if (anyNA(R)) stop("'cor' matrix cannot contain NA values.", call. = FALSE)
    if (!is.numeric(R) || any(!is.finite(R))) stop("'cor' matrix must be finite and numeric.", call. = FALSE)
    if (!isSymmetric(unname(R), tol = tol)) stop("'cor' matrix must be symmetric.", call. = FALSE)
    if (any(abs(diag(R) - 1.0) > tol)) stop("Diagonal elements of 'cor' must equal 1.", call. = FALSE)
    if (any(abs(R) > 1.0 + tol)) stop("Elements of 'cor' must lie in [-1, 1].", call. = FALSE)
    # Mild indefiniteness (e.g. rounded entries) is projected onto the
    # nearest PSD correlation matrix (eigenvalues clipped at 0, unit diagonal
    # restored) with a warning, so every engine sees the same valid model.
    # Gross indefiniteness is rejected.
    R <- unname((R + t(R)) / 2.0)
    eig <- eigen(R, symmetric = TRUE)
    min_eig <- min(eig$values)
    if (min_eig < -0.1) {
      stop("'cor' matrix must be positive semi-definite.", call. = FALSE)
    }
    if (min_eig < -1e-10) {
      warning(sprintf(
        "'cor' matrix is not positive semi-definite (smallest eigenvalue %.3g); using the nearest PSD correlation matrix.",
        min_eig), call. = FALSE)
      R <- eig$vectors %*% (t(eig$vectors) * pmax(eig$values, 0.0))
      d <- 1.0 / sqrt(diag(R))
      R <- R * tcrossprod(d)
      R <- (R + t(R)) / 2.0
      diag(R) <- 1.0
    }
  } else {
    stop("'cor' must be a single correlation scalar or a p x p correlation matrix.", call. = FALSE)
  }

  Sigma <- R * tcrossprod(sigma)
  off_diag <- R[row(R) != col(R)]
  equal_mu <- (max(mu) - min(mu)) <= tol
  equal_sd <- (max(sigma) - min(sigma)) <= tol
  equal_cor <- (max(off_diag) - min(off_diag)) <= tol
  rho_common <- off_diag[1L]

  # Equicorrelation (any valid rho < 1, including negative) gives pairwise
  # differences with the same covariance as iid N(0, 1 - rho) up to scale,
  # so the range is sqrt(1 - rho) * sigma times the Studentized range.
  is_exact_tukey <- equal_mu && equal_sd && equal_cor && (rho_common < 1.0 - tol)

  list(
    p = p,
    mu = mu,
    sigma = sigma,
    R = R,
    Sigma = Sigma,
    is_p2 = (p == 2L),
    is_tukey = is_exact_tukey,
    scale = if (is_exact_tukey) sigma[1L] * sqrt(max(0.0, 1.0 - rho_common)) else NA_real_
  )
}

# Validate a user-supplied factor rank
.check_factor_rank <- function(factor_rank, p) {
  if (!is.numeric(factor_rank) || length(factor_rank) != 1L || !is.finite(factor_rank) ||
      factor_rank %% 1 != 0 || factor_rank < 1 || factor_rank >= p) {
    stop("'factor_rank' must be a single integer in [1, p - 1].", call. = FALSE)
  }
  as.integer(factor_rank)
}

# Coerce an all-NA logical argument (e.g. `NA`) to numeric, as base d/p/q do
.as_num_arg <- function(x, name) {
  if (is.logical(x) && all(is.na(x))) x <- as.numeric(x)
  if (!is.numeric(x)) stop(sprintf("'%s' must be numeric.", name), call. = FALSE)
  x
}

# Gauss-Legendre Nodes and Weights on [-1, 1] (Golub-Welsch, cached)
.gl_nodes <- local({
  cache <- list()
  function(n) {
    key <- as.character(n)
    if (is.null(cache[[key]])) {
      i <- seq_len(n - 1L)
      b <- i / sqrt(4.0 * i^2 - 1.0)
      J <- matrix(0.0, n, n)
      J[cbind(i, i + 1L)] <- b
      J[cbind(i + 1L, i)] <- b
      e <- eigen(J, symmetric = TRUE)
      o <- order(e$values)
      cache[[key]] <<- list(x = e$values[o], w = 2.0 * e$vectors[1L, o]^2)
    }
    cache[[key]]
  }
})

# Composite Gauss-Legendre Rule on [lo, hi]
.gl_composite <- function(lo, hi, n_panels, n_gl) {
  gl <- .gl_nodes(n_gl)
  edges <- seq(lo, hi, length.out = n_panels + 1L)
  a <- edges[-length(edges)]
  b <- edges[-1L]
  half <- (b - a) / 2.0
  list(
    x = as.vector(outer(gl$x, half) + rep((a + b) / 2.0, each = n_gl)),
    w = as.vector(outer(gl$w, half))
  )
}

# Setup for the Bivariate Normal CDF via Plackett's Identity
#
# Phi2(h, k; rho) = Phi(h) Phi(k) +
#   (1 / 2 pi) * int_0^{asin(rho)} exp(-(h^2 - 2 h k sin(t) + k^2) / (2 cos(t)^2)) dt.
# The sin() substitution removes the 1/sqrt(1 - r^2) singularity, and extra
# panels are used as |rho| -> 1 where the integrand becomes steep.
.bvn_setup <- function(rho, n_gl = 24L) {
  rho <- max(-1.0 + 1e-12, min(1.0 - 1e-12, rho))
  if (abs(rho) < 1e-15) return(list(zero = TRUE, rho = 0.0))
  n_pan <- if (abs(rho) < 0.9) 1L else if (abs(rho) < 0.99) 3L else 8L
  q <- .gl_composite(0.0, asin(rho), n_pan, n_gl)
  list(zero = FALSE, rho = rho, w = q$w, s = sin(q$x), inv2c2 = 1.0 / (2.0 * cos(q$x)^2))
}

.bvn_cdf <- function(h, k, setup) {
  base <- stats::pnorm(h) * stats::pnorm(k)
  if (setup$zero) return(base)
  hk <- outer(2.0 * h * k, setup$s)
  E <- exp(-(((h^2 + k^2) - hk) * rep(setup$inv2c2, each = length(h))))
  base + as.vector(E %*% setup$w) / (2.0 * pi)
}

# Upper orthant P(Y1 > h, Y2 > k) = Phi2(-h, -k; rho): the Plackett integral
# term is unchanged under (h, k) -> (-h, -k), so only the base term differs.
# Evaluated directly, small orthant probabilities keep their relative accuracy.
.bvn_upper <- function(h, k, setup) {
  base <- stats::pnorm(h, lower.tail = FALSE) * stats::pnorm(k, lower.tail = FALSE)
  if (setup$zero) return(base)
  hk <- outer(2.0 * h * k, setup$s)
  E <- exp(-(((h^2 + k^2) - hk) * rep(setup$inv2c2, each = length(h))))
  pmax(0.0, base + as.vector(E %*% setup$w) / (2.0 * pi))
}

# Exact CDF, Survival Function and Density for the Trivariate Normal Range
#
# Conditioning on the index k attaining the minimum,
# P(M <= c) = sum_k int f_k(x) P(X_i, X_j in [x, x + c] | X_k = x) dx.
# The inner probability is a bivariate normal rectangle (inclusion-exclusion
# over four bivariate CDFs with a constant conditional correlation), and the
# outer integral uses a fixed composite Gauss-Legendre rule. The survival
# function uses the same decomposition with the bracket
#   P(Y1 > a1, Y2 > a2) - P(a1 < Y1 < b1, a2 < Y2 < b2)
#     = U(b1, a2) + U(a1, b2) - U(b1, b2),   U = upper orthant,
# whose subtracted term is a subset of each added one, so upper-tail
# probabilities are computed without 1 - F cancellation. The density
# differentiates the rectangle probability in c analytically:
#   d/dc P(a1 < Y1 < b1, a2 < Y2 < b2)
#     = phi(b1) / s1 * [Phi((b2 - r b1) / t) - Phi((a2 - r b1) / t)]
#     + phi(b2) / s2 * [Phi((b1 - r b2) / t) - Phi((a1 - r b2) / t)],
# with t = sqrt(1 - r^2). All c-independent setup is done once here; the
# returned closure is cached on the engine.
.make_p3_eval <- function(pars, n_panels = 16L, n_gl = 16L) {
  mu <- pars$mu
  Sigma <- pars$Sigma

  parts <- lapply(1:3, function(k) {
    idx <- setdiff(1:3, k)
    s_kk <- Sigma[k, k]
    sd_k <- sqrt(s_kk)
    s_ik <- Sigma[idx, k]
    Sc <- Sigma[idx, idx, drop = FALSE] - tcrossprod(s_ik) / s_kk
    s_c <- sqrt(pmax(diag(Sc), (1e-8 * sd_k)^2))
    rho_c <- Sc[1L, 2L] / (s_c[1L] * s_c[2L])
    grid <- .gl_composite(mu[k] - 8.5 * sd_k, mu[k] + 8.5 * sd_k, n_panels, n_gl)
    x <- grid$x
    bvn <- .bvn_setup(rho_c)
    list(
      x = x,
      wf = grid$w * stats::dnorm(x, mean = mu[k], sd = sd_k),
      a1 = (x - (mu[idx[1L]] + (s_ik[1L] / s_kk) * (x - mu[k]))) / s_c[1L],
      a2 = (x - (mu[idx[2L]] + (s_ik[2L] / s_kk) * (x - mu[k]))) / s_c[2L],
      s = s_c,
      bvn = bvn,
      r = bvn$rho,
      t = sqrt(1.0 - bvn$rho^2)
    )
  })

  # q must be > 0 and non-NA; returns list(F, S, f) with the requested parts.
  function(q, what = c("cdf", "sf", "pdf")) {
    want_F <- "cdf" %in% what
    want_S <- "sf" %in% what
    want_f <- "pdf" %in% what
    Fv <- numeric(length(q))
    Sv <- numeric(length(q))
    fv <- numeric(length(q))
    for (ii in seq_along(q)) {
      c_val <- q[ii]
      if (!is.finite(c_val)) {
        Fv[ii] <- 1.0
        next
      }
      tf <- 0.0
      ts <- 0.0
      td <- 0.0
      for (pt in parts) {
        a1 <- pt$a1
        a2 <- pt$a2
        b1 <- a1 + c_val / pt$s[1L]
        b2 <- a2 + c_val / pt$s[2L]
        if (want_F) {
          prob <- .bvn_cdf(b1, b2, pt$bvn) - .bvn_cdf(a1, b2, pt$bvn) -
            .bvn_cdf(b1, a2, pt$bvn) + .bvn_cdf(a1, a2, pt$bvn)
          tf <- tf + sum(pt$wf * prob)
        }
        if (want_S) {
          up <- .bvn_upper(b1, a2, pt$bvn) + .bvn_upper(a1, b2, pt$bvn) -
            .bvn_upper(b1, b2, pt$bvn)
          ts <- ts + sum(pt$wf * pmax(0.0, up))
        }
        if (want_f) {
          r <- pt$r
          tt <- pt$t
          dprob <- stats::dnorm(b1) / pt$s[1L] *
            (stats::pnorm((b2 - r * b1) / tt) - stats::pnorm((a2 - r * b1) / tt)) +
            stats::dnorm(b2) / pt$s[2L] *
            (stats::pnorm((b1 - r * b2) / tt) - stats::pnorm((a1 - r * b2) / tt))
          td <- td + sum(pt$wf * dprob)
        }
      }
      Fv[ii] <- min(1.0, max(0.0, tf))
      Sv[ii] <- min(1.0, max(0.0, ts))
      fv[ii] <- max(0.0, td)
    }
    list(F = Fv, S = Sv, f = fv)
  }
}

.pmaxdiff_p3_exact <- function(q, pars, n_panels = 16L, n_gl = 16L) {
  ev <- .make_p3_eval(pars, n_panels, n_gl)
  out <- numeric(length(q))
  pos <- !is.na(q) & q > 0
  out[is.na(q)] <- NA_real_
  out[pos] <- ev(q[pos], "cdf")$F
  out
}

# log(1 - exp(a)) for a <= 0, accurate over the whole range (Maechler, 2012)
.log1mexp <- function(a) {
  ifelse(a > -log(2), log(-expm1(a)), log1p(-exp(a)))
}

# Log-sum-exp of log terms `lt` with weights `w` (> 0)
.logsumexp_w <- function(lt, w) {
  lt <- lt + log(w)
  m <- max(lt)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(lt - m)))
}

# Range of p iid N(0, 1) Variables (Studentized Range with df = Inf)
#
# With n = p - 1, D(x) = Phi(x + w) - Phi(x), S(x) = 1 - Phi(x) and
# T(x) = S(x + w) (so S = D + T):
#   F(w) = p int phi(x) D^n dx,
#   1 - F(w) = p int phi(x) (S^n - D^n) dx
#            = p int phi(x) S^n (1 - exp(n log(1 - T / S))) dx,
#   f(w) = p n int phi(x) phi(x + w) D^(n - 1) dx.
# All three are evaluated in log space on a composite Gauss-Legendre grid in
# x, so both tails keep full relative accuracy far beyond stats::ptukey()
# (which computes the upper tail as 1 - F, caps w at 16, and loses accuracy
# for large p). For w <= 1, D is itself an 8-point Gauss-Legendre integral of
# phi, which is accurate to machine precision without cancellation.
# Returns the log of the requested quantity.
.iid_range_log <- function(w, p, what = c("cdf", "sf", "pdf"), h = 0.5, n_gl = 10L) {
  what <- match.arg(what)
  n <- p - 1L
  g8 <- .gl_nodes(8L)
  vapply(w, function(wi) {
    if (is.na(wi)) return(NA_real_)
    if (!(wi > 0)) return(if (what == "sf") 0.0 else -Inf)
    if (!is.finite(wi)) return(if (what == "cdf") 0.0 else -Inf)
    lo <- -9.0 - (if (what == "cdf") 0.0 else 0.5 * wi)
    hi <- 9.0
    grid <- .gl_composite(lo, hi, as.integer(ceiling((hi - lo) / h)), n_gl)
    x <- grid$x
    lphi <- stats::dnorm(x, log = TRUE)
    lS <- stats::pnorm(x, lower.tail = FALSE, log.p = TRUE)
    lT <- stats::pnorm(x + wi, lower.tail = FALSE, log.p = TRUE)
    lD <- if (wi <= 1.0) {
      # D = (w / 2) sum_m g_m phi(x + w (1 + t_m) / 2), summed in log space
      L <- outer(x, wi * (1.0 + g8$x) / 2.0, "+")
      lp <- stats::dnorm(L, log = TRUE) + rep(log(g8$w * wi / 2.0), each = length(x))
      m <- apply(lp, 1L, max)
      m + log(rowSums(exp(lp - m)))
    } else {
      lS + .log1mexp(pmin(0.0, lT - lS))
    }
    lt <- switch(
      what,
      cdf = log(p) + lphi + n * lD,
      sf = {
        # log(S^n - D^n) = n log S + log(1 - (D / S)^n)
        lr <- n * .log1mexp(pmin(0.0, lT - lS))   # n log(D / S) <= 0
        log(p) + lphi + n * lS + .log1mexp(pmin(0.0, lr))
      },
      pdf = log(p) + log(n) + lphi + stats::dnorm(x + wi, log = TRUE) +
        (if (n > 1L) (n - 1L) * lD else 0.0)
    )
    .logsumexp_w(lt, grid$w)
  }, numeric(1L))
}

# Inner x Rules for the Factor Engine, One per Minimum Index k
#
# For the margin k attaining the minimum, x = M_k + s_k z with z ~ N(0, 1),
# and the integrand prod_{j != k} D_j has edges of width s_j / s_k in z.
# Margins whose ratio min_{j != k} s_j / s_k is at least `gh_ratio` use an
# n-node Gauss-Hermite rule (n growing with p, because the minimum of p
# variables sits further in the tail); sharper margins use a composite
# Gauss-Legendre rule on [-z_max, z_max] with panels narrow enough to resolve
# the edges. Returns flattened nodes / weights (weights include phi(z)) and
# 0-based offsets `koff` (length p + 1).
.inner_rules <- function(s_cond, n_inner = NULL, gh_ratio = 0.5, z_max = 8.5,
                         n_gl = 8L, rel_width = 1.5) {
  p <- length(s_cond)
  if (is.null(n_inner)) n_inner <- min(101L, 31L + 2L * p)
  n_inner <- as.integer(n_inner)
  gh <- .gh_normal_quad(n_inner)
  z <- vector("list", p)
  w <- vector("list", p)
  for (k in seq_len(p)) {
    ratio <- min(s_cond[-k]) / s_cond[k]
    if (ratio >= gh_ratio) {
      z[[k]] <- gh$nodes
      w[[k]] <- gh$weights
    } else {
      n_pan <- as.integer(ceiling(2.0 * z_max / (rel_width * ratio)))
      g <- .gl_composite(-z_max, z_max, n_pan, n_gl)
      z[[k]] <- g$x
      w[[k]] <- g$w * stats::dnorm(g$x)
    }
  }
  list(z = as.double(unlist(z)), w = as.double(unlist(w)),
       koff = as.integer(c(0L, cumsum(lengths(z)))))
}

# Sharpness of P(M <= c | F) as a Function of the Factor Scores
#
# Given F, X_i - X_j has mean (B_i - B_j) F + const and SD
# sqrt(s_i^2 + s_j^2), so the conditional probability changes over a distance
# in F of order 1 / kappa with
# kappa = max_{i < j} ||B_i - B_j|| / sqrt(s_i^2 + s_j^2).
.factor_sharpness <- function(B, s_cond) {
  p <- nrow(B)
  if (p < 2L) return(0.0)
  G <- tcrossprod(B)
  dg <- diag(G)
  d2 <- outer(dg, dg, "+") - 2.0 * G
  s2 <- outer(s_cond^2, s_cond^2, "+")
  sqrt(max(pmax(d2, 0.0)[upper.tri(d2)] / s2[upper.tri(s2)]))
}

# Default Gauss-Hermite Nodes per Factor Axis
#
# Nodes must resolve the transition of P(M <= c | F) in F, whose width is of
# order 1 / kappa (`.factor_sharpness()`). Gauss-Hermite node spacing near
# the centre shrinks only like 1 / sqrt(n), so the nodes needed grow like
# kappa^2 for sharp transitions. max(4 + 12 kappa, 9 + 6 kappa^2) nodes gave a
# CDF error below 1e-6 against converged references for random rank-1 to
# rank-3 models (p = 5 to 9, heterogeneous SDs, kappa up to ~3.5) and p = 30;
# at least 9 nodes are used. The result is not capped here: `.factor_plan()`
# compares the grid size with the budget, and `method = "auto"` falls back to
# QMC when the grid needed exceeds it.
.default_n_gh <- function(r, kappa) {
  as.integer(min(401, max(9, ceiling(4 + 12 * kappa), ceiling(9 + 6 * kappa^2))))
}

# Quadrature Plan for a Fitted Factor Model
#
# `budget` caps the tensor grid (n_gh^r factor nodes). With a user-supplied
# `n_gh` that value is used as given.
.factor_plan <- function(pars, fit, n_gh = NULL, budget = 4e4) {
  r <- ncol(fit$Lambda)
  B <- fit$Lambda * pars$sigma
  s_cond <- pars$sigma * sqrt(fit$psi)
  kappa <- .factor_sharpness(B, s_cond)
  needed <- .default_n_gh(r, kappa)
  cap <- max(9L, as.integer(floor(budget^(1 / r) + 1e-9)))
  n <- if (is.null(n_gh)) min(needed, cap) else as.integer(n_gh)
  list(n_gh = as.integer(n), n_needed = needed, kappa = kappa,
       within_budget = needed <= cap)
}

# Double-Quadrature Rank-r Factor CDF Evaluator
#
# Conditional on the factor scores F, the coordinates are independent
# N(M_j, s_j^2), and with k the index attaining the minimum
# P(M <= c | F) = sum_k int N(x; M_k, s_k^2) prod_{j != k} [Phi((x + c - M_j) / s_j) - Phi((x - M_j) / s_j)] dx.
# F is integrated with a tensor Gauss-Hermite rule and x with the per-margin
# rules of `.inner_rules()`. The inner loops run in compiled code
# (`C_factor_cdf`), which also returns the survival function without
# cancellation and normalizes by the quadrature's total mass.
# `.make_factor_cdf()` does all the c-independent setup once and returns a
# function of `q` and `mode` (bits: 1 = CDF, 2 = density, 4 = survival;
# requested blocks are concatenated in that order).
.make_factor_cdf <- function(pars, fit, n_gh = NULL, drop_tol = 1e-20,
                             n_inner = NULL, w_tol = 1e-14) {
  p <- pars$p
  r <- ncol(fit$Lambda)
  plan <- .factor_plan(pars, fit, n_gh)
  if (is.null(n_gh) && !plan$within_budget) {
    warning(sprintf(paste0(
      "Factor quadrature needs about %d nodes per axis (rank %d) but the grid is capped at %d; ",
      "accuracy may be reduced. Set 'n_gh' explicitly or use method = \"qmc\"."),
      plan$n_needed, r, plan$n_gh), call. = FALSE)
  }
  n_gh <- plan$n_gh

  B <- fit$Lambda * pars$sigma
  s_cond <- pars$sigma * sqrt(fit$psi)

  gh_out <- .gh_normal_quad(n_gh)
  grid_idx <- as.matrix(expand.grid(rep(list(seq_len(n_gh)), r)))
  F_nodes <- matrix(gh_out$nodes[grid_idx], ncol = r)
  # Tensor weights in expand.grid order (first index fastest)
  W_nodes <- as.vector(Reduce(outer, rep(list(gh_out$weights), r)))

  keep <- W_nodes > w_tol
  F_nodes <- F_nodes[keep, , drop = FALSE]
  W_nodes <- W_nodes[keep]

  M_cond <- sweep(F_nodes %*% t(B), 2L, pars$mu, "+")   # N x p
  storage.mode(M_cond) <- "double"
  inner <- .inner_rules(s_cond, n_inner)

  # Visit the best-separated margins first so negligible entries stop early.
  ord <- vapply(seq_len(p), function(k) {
    others <- setdiff(seq_len(p), k)
    sep <- vapply(others, function(j) {
      sum(W_nodes * abs(M_cond[, k] - M_cond[, j])) / s_cond[j]
    }, numeric(1L))
    others[order(sep, decreasing = TRUE)]
  }, integer(p - 1L))
  ord <- matrix(as.integer(ord), nrow = p - 1L)

  s_cond <- as.double(s_cond)
  W_nodes <- as.double(W_nodes)
  drop_tol <- as.double(drop_tol)

  function(q, mode = 1L) {
    .Call(C_factor_cdf, M_cond, s_cond, W_nodes, inner$z, inner$w, inner$koff,
          as.double(q), ord, drop_tol, as.integer(mode))
  }
}

.pmaxdiff_factor_gh <- function(q, pars, fit, n_gh = NULL, drop_tol = 1e-20,
                                n_inner = NULL, w_tol = 1e-14) {
  .make_factor_cdf(pars, fit, n_gh, drop_tol, n_inner, w_tol)(q)
}

# Row-wise range of (X + mu) in compiled code
.row_range <- function(X, mu) {
  storage.mode(X) <- "double"
  .Call(C_row_range, X, as.double(mu))
}

# Evaluate `expr` without disturbing the caller's global RNG state
.with_rng_restored <- function(expr) {
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = genv)
    } else if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
      rm(".Random.seed", envir = genv)
    }
  })
  expr
}

.qmc_cache <- new.env(parent = emptyenv())
.qmc_cache$entries <- list()
.qmc_cache_size <- 4L

# Point-set generator available in this session
.qmc_generator <- function() {
  if (requireNamespace("qrng", quietly = TRUE)) {
    if (requireNamespace("spacefillr", quietly = TRUE)) "sobol-owen" else "sobol-shift"
  } else {
    "antithetic-mc"
  }
}

# Sorted Sobol QMC (or antithetic MC fallback) draws of the range, cached per
# (parameters, n_sim, seed, generator) so repeated d/p/q/e/v calls reuse one
# simulation. The cache keeps the most recent `.qmc_cache_size` entries and
# compares inputs exactly. A NULL seed draws a fresh seed from the session RNG
# (so consecutive calls differ) and is never cached. Fixed seeds never touch
# the caller's RNG state.
.sim_qmc_ranges <- function(n_sim, pars, seed = 42) {
  p <- pars$p
  n_sim <- as.integer(n_sim)
  if (is.na(n_sim) || n_sim < 2L) stop("'n_sim' must be an integer >= 2.", call. = FALSE)
  gen <- .qmc_generator()
  use_cache <- !is.null(seed)

  if (use_cache) {
    for (e in .qmc_cache$entries) {
      if (e$n_sim == n_sim && identical(e$seed, seed) && e$gen == gen &&
          identical(e$mu, pars$mu) && identical(e$Sigma, pars$Sigma)) {
        return(e$ranges)
      }
    }
  } else {
    seed <- sample.int(.Machine$integer.max, 1L)
  }

  S_half <- .sqrt_cov(pars$Sigma)
  Z <- .with_rng_restored({
    if (gen != "antithetic-mc") {
      U <- qrng::sobol(
        n = n_sim, d = p,
        randomize = if (gen == "sobol-owen") "Owen" else "digital.shift",
        seed = seed
      )
      stats::qnorm(pmin(pmax(U, 1e-12), 1.0 - 1e-12))
    } else {
      set.seed(seed)
      half_n <- ceiling(n_sim / 2L)
      Z_half <- matrix(stats::rnorm(half_n * p), nrow = half_n, ncol = p)
      rbind(Z_half, -Z_half)[seq_len(n_sim), , drop = FALSE]
    }
  })
  if (!is.matrix(Z)) Z <- matrix(Z, nrow = n_sim, ncol = p)
  ranges <- sort(.row_range(Z %*% S_half, pars$mu), method = "radix")

  if (use_cache) {
    entry <- list(mu = pars$mu, Sigma = pars$Sigma, n_sim = n_sim, seed = seed,
                  gen = gen, ranges = ranges)
    ents <- c(.qmc_cache$entries, list(entry))
    if (length(ents) > .qmc_cache_size) ents <- ents[-seq_len(length(ents) - .qmc_cache_size)]
    .qmc_cache$entries <- ents
  }
  ranges
}

# Type-8 sample quantiles of an already-sorted vector (matches stats::quantile)
.quantile8_sorted <- function(x, probs) {
  n <- length(x)
  h <- (n + 1.0 / 3.0) * probs + 1.0 / 3.0
  lo <- pmin(pmax(floor(h), 1), n)
  hi <- pmin(lo + 1, n)
  out <- x[lo] + (h - lo) * (x[hi] - x[lo])
  out[probs <= 0] <- x[1L]
  out[probs >= 1] <- x[n]
  out
}

# Resolve Computation Engine Under method = "auto" / "exact" / "factor" / "qmc"
#
# Under "auto", the factor engine is only considered for ranks r <= 3 whose
# fitted model passes the misfit checks and whose Gauss-Hermite grid fits the
# budget (see `.detect_factor_structure()`); otherwise QMC is used. A rank-4
# (or higher) factor model remains available through `method = "factor"`.
.resolve_engine <- function(pars, method, factor_rank = NULL,
                            cve_thresh = 0, rmse_thresh = 0.02) {
  new_cache <- function() new.env(parent = emptyenv())

  if (method == "exact") {
    if (pars$is_p2) return(list(engine = "p2"))
    if (pars$is_tukey) return(list(engine = "tukey"))
    if (pars$p == 3L) return(list(engine = "p3", cache = new_cache()))
    stop("Exact closed-form/nested quadrature is supported for p = 2, p = 3, or homogeneous equicorrelated models.", call. = FALSE)
  }

  if (method == "factor") {
    r <- if (is.null(factor_rank)) min(2L, pars$p - 1L) else .check_factor_rank(factor_rank, pars$p)
    return(list(engine = "factor", fit = .fit_factor_corr(pars$R, r = r), cache = new_cache()))
  }

  if (method == "qmc") {
    return(list(engine = "qmc"))
  }

  # method == "auto": hierarchical selection
  if (!is.null(factor_rank)) factor_rank <- .check_factor_rank(factor_rank, pars$p)
  if (pars$is_p2) return(list(engine = "p2"))
  if (pars$is_tukey) return(list(engine = "tukey"))
  if (pars$p == 3L) return(list(engine = "p3", cache = new_cache()))
  if (!is.null(factor_rank)) {
    return(list(engine = "factor", fit = .fit_factor_corr(pars$R, r = factor_rank), cache = new_cache()))
  }
  fac_check <- .detect_factor_structure(
    pars, max_rank = 3L, cve_thresh = cve_thresh, rmse_thresh = rmse_thresh
  )
  if (fac_check$use_factor) {
    return(list(engine = "factor", fit = fac_check$fit, cache = new_cache()))
  }
  list(engine = "qmc")
}

# ------------------------------------------------------------------------------
# Internal engine-level evaluators. Parameter parsing and engine resolution
# (including the factor-model fit) happen once in the exported functions; the
# helpers below are what quantile search and numerical integration call
# repeatedly.
# ------------------------------------------------------------------------------

.p2_moments <- function(pars) {
  list(
    mu_d = pars$mu[1L] - pars$mu[2L],
    sd_d = sqrt(max(0.0, pars$Sigma[1L, 1L] + pars$Sigma[2L, 2L] - 2.0 * pars$Sigma[1L, 2L]))
  )
}

# P(ctr - h < Z < ctr + h) for Z ~ N(0, 1), without cancellation. Taking the
# centre and half-width (rather than the endpoints) keeps narrow intervals
# exact: short intervals (2 h <= 1) use an 8-point Gauss-Legendre rule of the
# density, accurate to machine precision; longer ones difference the normal
# CDF on the side of 0 where the interval lies.
.pnorm_interval <- function(ctr, h) {
  n <- max(length(ctr), length(h))
  ctr <- rep_len(ctr, n)
  h <- rep_len(h, n)
  a <- ctr - h
  b <- ctr + h
  out <- numeric(n)
  short <- 2.0 * h <= 1.0
  short[is.na(short)] <- FALSE
  lower <- !short & b <= 0
  upper <- !short & a >= 0
  mid <- !short & !lower & !upper
  out[lower] <- stats::pnorm(b[lower]) - stats::pnorm(a[lower])
  out[upper] <- stats::pnorm(a[upper], lower.tail = FALSE) - stats::pnorm(b[upper], lower.tail = FALSE)
  out[mid] <- 1.0 - stats::pnorm(a[mid]) - stats::pnorm(b[mid], lower.tail = FALSE)
  if (any(short)) {
    g <- .gl_nodes(8L)
    out[short] <- h[short] * as.vector(stats::dnorm(ctr[short] + outer(h[short], g$x)) %*% g$w)
  }
  out[is.na(a) | is.na(b)] <- NA_real_
  pmax(0.0, out)
}

.maxdiff_upper_bound <- function(pars) {
  max(pars$mu) - min(pars$mu) + 14.0 * max(pars$sigma)
}

# Evaluator for the deterministic engines: `ev(q, what)` takes q > 0 (non-NA)
# and returns list(F, S, f) with the requested parts ("cdf", "sf", "pdf").
# The survival function S is computed directly (no 1 - F cancellation) by
# every deterministic engine.
.det_eval <- function(pars, eng, n_gh = NULL) {
  switch(
    eng$engine,
    p2 = {
      m <- .p2_moments(pars)
      function(q, what = c("cdf", "sf", "pdf")) {
        list(
          F = if ("cdf" %in% what) {
            if (m$sd_d > 0) .pnorm_interval(-m$mu_d / m$sd_d, q / m$sd_d)
            else as.numeric(q >= abs(m$mu_d))
          },
          S = if ("sf" %in% what) stats::pnorm(q, m$mu_d, m$sd_d, lower.tail = FALSE) + stats::pnorm(-q, m$mu_d, m$sd_d),
          f = if ("pdf" %in% what) stats::dnorm(q, m$mu_d, m$sd_d) + stats::dnorm(-q, m$mu_d, m$sd_d)
        )
      }
    },
    tukey = function(q, what = c("cdf", "sf", "pdf")) {
      w <- q / pars$scale
      list(
        F = if ("cdf" %in% what) exp(.iid_range_log(w, pars$p, "cdf")),
        S = if ("sf" %in% what) exp(.iid_range_log(w, pars$p, "sf")),
        f = if ("pdf" %in% what) exp(.iid_range_log(w, pars$p, "pdf")) / pars$scale
      )
    },
    p3 = {
      fn <- eng$cache$p3
      if (is.null(fn)) {
        fn <- .make_p3_eval(pars)
        assign("p3", fn, envir = eng$cache)
      }
      fn
    },
    factor = {
      key <- if (is.null(n_gh)) "default" else as.character(n_gh)
      fn <- eng$cache[[key]]
      if (is.null(fn)) {
        fn <- .make_factor_cdf(pars, eng$fit, n_gh = n_gh)
        assign(key, fn, envir = eng$cache)
      }
      function(q, what = c("cdf", "sf", "pdf")) {
        bits <- c(cdf = 1L, pdf = 2L, sf = 4L)
        want <- names(bits)[names(bits) %in% what]
        v <- fn(q, sum(bits[want]))
        n <- length(q)
        out <- list(F = NULL, S = NULL, f = NULL)
        for (i in seq_along(want)) {
          out[[c(cdf = "F", pdf = "f", sf = "S")[[want[i]]]]] <- v[(i - 1L) * n + seq_len(n)]
        }
        out
      }
    },
    stop("No deterministic evaluator for engine '", eng$engine, "'.", call. = FALSE)
  )
}

# Lower- or upper-tail probability for a pre-parsed model and pre-resolved
# engine. Deterministic engines compute the requested tail directly; QMC uses
# the empirical CDF (resolution 1 / n_sim).
.prob_eval <- function(q, pars, eng, lower.tail = TRUE, n_gh = NULL,
                       n_sim = 2^17, seed = 42) {
  res <- rep(if (lower.tail) 0.0 else 1.0, length(q))
  valid <- !is.na(q)
  res[!valid] <- NA_real_
  pos <- valid & q > 0.0
  if (any(pos)) {
    qp <- q[pos]
    res[pos] <- if (eng$engine == "qmc") {
      ranges <- .sim_qmc_ranges(n_sim, pars, seed = seed)
      Fq <- findInterval(qp, ranges) / length(ranges)
      if (lower.tail) Fq else 1.0 - Fq
    } else {
      v <- .det_eval(pars, eng, n_gh)(qp, if (lower.tail) "cdf" else "sf")
      if (lower.tail) v$F else v$S
    }
  }
  pmin(1.0, pmax(0.0, res))
}

.cdf_eval <- function(q, pars, eng, n_gh = NULL, n_sim = 2^17, seed = 42) {
  .prob_eval(q, pars, eng, TRUE, n_gh = n_gh, n_sim = n_sim, seed = seed)
}

.sf_eval <- function(q, pars, eng, n_gh = NULL, n_sim = 2^17, seed = 42) {
  .prob_eval(q, pars, eng, FALSE, n_gh = n_gh, n_sim = n_sim, seed = seed)
}

# Tail-Aware Vectorized Quantile Inversion for the Deterministic Engines
#
# Each target is given as a tail ("lower": F(x) = t, "upper": S(x) = t) and a
# log target lt = log(t); the caller picks the upper tail when its
# probability is small, so tiny tail probabilities keep full relative
# precision. A batched coarse grid (extended
# geometrically until it brackets every target) gives brackets; safeguarded
# Newton steps on log G (G = F or S, d log G / dx = +-f / G) are then taken
# with bisection whenever a step leaves the bracket. The density is the
# exact derivative of the same quadrature, so convergence is fast.
.invert_tail <- function(lt, upper, ev, ub, x0 = NULL, n_grid = 24L, max_iter = 80L) {
  n <- length(lt)
  logG <- function(x, up, need_f = FALSE) {
    out <- numeric(length(x))
    dl <- numeric(length(x))
    for (u in c(FALSE, TRUE)) {
      i <- which(up == u)
      if (!length(i)) next
      v <- ev(x[i], c(if (u) "sf" else "cdf", if (need_f) "pdf"))
      G <- if (u) v$S else v$F
      out[i] <- log(G)
      if (need_f) dl[i] <- (if (u) -v$f else v$f) / G
    }
    list(l = out, dl = dl)
  }

  # Coarse bracket on [0, hi]; extend hi until every upper target is covered
  hi_max <- ub
  repeat {
    g <- hi_max * seq_len(n_grid) / n_grid
    vg <- ev(g, c("cdf", if (any(upper)) "sf"))
    if (is.null(vg$S)) vg$S <- pmax(0.0, 1.0 - vg$F)
    if (!any(upper) || log(vg$S[n_grid]) <= min(lt[upper]) || hi_max > 1e3 * ub) break
    hi_max <- 2.0 * hi_max
  }
  lF <- c(-Inf, log(cummax(vg$F)))
  lS <- c(0.0, log(rev(cummax(rev(vg$S)))))
  gx <- c(0.0, g)
  lo <- numeric(n)
  hi <- numeric(n)
  for (i in seq_len(n)) {
    if (upper[i]) {
      j <- which(lS <= lt[i])
      j <- if (length(j)) j[1L] else n_grid + 1L
    } else {
      j <- which(lF >= lt[i])
      j <- if (length(j)) j[1L] else n_grid + 1L
    }
    j <- max(2L, min(j, n_grid + 1L))
    lo[i] <- gx[j - 1L]
    hi[i] <- gx[j]
  }
  x <- 0.5 * (lo + hi)
  if (!is.null(x0)) {
    use0 <- is.finite(x0) & x0 > lo & x0 < hi
    x[use0] <- x0[use0]
  }
  active <- seq_len(n)
  for (it in seq_len(max_iter)) {
    xa <- x[active]
    v <- logG(xa, upper[active], need_f = TRUE)
    # G increasing in x for the lower tail, decreasing for the upper tail
    below <- ifelse(upper[active], v$l > lt[active], v$l < lt[active])
    lo[active[below]] <- xa[below]
    hi[active[!below]] <- xa[!below]
    lo_a <- lo[active]
    hi_a <- hi[active]
    conv <- abs(v$l - lt[active]) <= 1e-14
    xn <- xa - (v$l - lt[active]) / v$dl
    xn[conv] <- xa[conv]
    bad <- !conv & (!is.finite(xn) | xn <= lo_a | xn >= hi_a)
    xn[bad] <- 0.5 * (lo_a[bad] + hi_a[bad])
    # Relative tolerances: quantiles of tiny lower-tail probabilities can be
    # many orders of magnitude below the scale of the distribution
    done <- conv | abs(xn - xa) <= 1e-14 * abs(xa) | (hi_a - lo_a) <= 1e-14 * hi_a
    x[active] <- xn
    active <- active[!done]
    if (!length(active)) break
  }
  x
}

# First Two Moments of M from the CDF and Survival Function
#
# With a centre a (the median, found by inversion),
#   E[M] = a + int_a^inf S(c) dc - int_0^a F(c) dc,
#   E[(M - a)^2] = 2 int_0^a (a - c) F(c) dc + 2 int_a^inf (c - a) S(c) dc,
# so Var(M) = E[(M - a)^2] - (E[M] - a)^2 is a sum of positive integrals of
# small tail probabilities, with no m2 - m1^2 cancellation when E[M] is large
# relative to SD(M). The integrals run over [q(1e-15), a] and
# [a, q_upper(1e-17)] with composite Gauss-Legendre panels a fraction of the
# interdecile width wide (one batched evaluation for both moments).
.moments_det <- function(pars, eng, n_gh = NULL, n_gl = 8L) {
  ev <- .det_eval(pars, eng, n_gh)
  ub <- .maxdiff_upper_bound(pars)
  qs <- .invert_tail(log(c(1e-15, 0.1, 0.5, 0.9, 1e-17)),
                     c(FALSE, FALSE, FALSE, FALSE, TRUE), ev, ub)
  a <- qs[3L]
  width <- max(qs[4L] - qs[2L], 1e-8 * max(1.0, a))
  panel <- width / 4.0
  gL <- .gl_composite(qs[1L], a, max(4L, ceiling((a - qs[1L]) / panel)), n_gl)
  gU <- .gl_composite(a, qs[5L], max(4L, ceiling((qs[5L] - a) / panel)), n_gl)
  vL <- ev(gL$x, "cdf")$F
  vU <- ev(gU$x, "sf")$S
  d <- sum(gU$w * vU) - sum(gL$w * vL)
  m1 <- a + d
  v <- 2.0 * sum(gL$w * (a - gL$x) * vL) + 2.0 * sum(gU$w * (gU$x - a) * vU) - d^2
  list(m1 = m1, var = max(0.0, v))
}

# Expected range for a pre-parsed model and pre-resolved engine
.emax_eval <- function(pars, eng, n_gh = NULL, n_sim = 2^17, seed = 42) {
  if (eng$engine == "p2") {
    m <- .p2_moments(pars)
    if (m$sd_d == 0) return(abs(m$mu_d))
    return(m$sd_d * sqrt(2.0 / pi) * exp(-m$mu_d^2 / (2.0 * m$sd_d^2)) +
             m$mu_d * (2.0 * stats::pnorm(m$mu_d / m$sd_d) - 1.0))
  }
  if (eng$engine == "tukey") {
    d_p <- stats::integrate(function(x) {
      px <- stats::pnorm(x)
      1.0 - px^pars$p - (1.0 - px)^pars$p
    }, lower = -10.0, upper = 10.0, rel.tol = 1e-12)$value
    return(pars$scale * d_p)
  }
  if (eng$engine %in% c("p3", "factor")) {
    return(.moments_det(pars, eng, n_gh = n_gh)$m1)
  }
  mean(.sim_qmc_ranges(n_sim, pars, seed = seed))
}

#' Maximum Pairwise Discrepancy Distribution for Multivariate Normal Vectors
#'
#' @description
#' Density (`dmaxdiff`), distribution function (`pmaxdiff`), quantile function
#' (`qmaxdiff`), random generation (`rmaxdiff`), expected value (`emaxdiff`),
#' and variance (`vmaxdiff`) for the maximum absolute pairwise difference
#' (multivariate normal range)
#' \deqn{M_p = \max_{1 \le i < j \le p} |X_i - X_j| = X_{(p)} - X_{(1)},}
#' where \eqn{\mathbf{X} \sim \mathcal{N}_p(\boldsymbol{\mu}, \boldsymbol{\Sigma})}
#' and \eqn{\boldsymbol{\Sigma} = \mathrm{diag}(\boldsymbol{\sigma})\,\mathbf{R}\,\mathrm{diag}(\boldsymbol{\sigma})}.
#'
#' @details
#' Under `method = "auto"` (the default), the package selects the sharpest
#' deterministic engine available before falling back to quasi-Monte Carlo:
#' \enumerate{
#'   \item \strong{Bivariate closed form (\eqn{p = 2}):} exact folded normal
#'     distribution (Leone, Nelson, & Nottingham, 1961).
#'   \item \strong{Homogeneous equicorrelated} (\eqn{\mu_i \equiv \mu},
#'     \eqn{\sigma_i \equiv \sigma}, \eqn{R_{ij} \equiv \rho} for any valid
#'     \eqn{\rho \in [-1/(p-1), 1)}): \eqn{M_p} is
#'     \eqn{\sigma\sqrt{1-\rho}} times the range of \eqn{p} iid standard
#'     normals (Tippett, 1925; Hartley, 1942). The distribution function,
#'     survival function and density are 1D integrals evaluated in log space
#'     with composite Gauss--Legendre quadrature, so both tails keep full
#'     relative accuracy (for example \eqn{P(M_5 > 20) \approx 2 \times
#'     10^{-44}}) and accuracy does not degrade for large \eqn{p}.
#'     ([stats::ptukey()] is not used: it computes upper tails as \eqn{1 - F},
#'     returns 0 beyond \eqn{w = 16}, and loses accuracy for
#'     \eqn{p \gtrsim 50}.)
#'   \item \strong{General trivariate (\eqn{p = 3}):} exact 1D Gauss--Legendre
#'     integral over bivariate normal rectangle and orthant probabilities
#'     (Plackett, 1954); absolute error roughly \eqn{10^{-10}}. Upper-tail
#'     probabilities are computed directly; their relative accuracy is near
#'     machine precision down to about \eqn{10^{-20}} (less far out when
#'     conditional correlations are strongly negative). Very small lower-tail
#'     probabilities (below about \eqn{10^{-10}}) have relative error up to
#'     about \eqn{10^{-5}}.
#'   \item \strong{Dominant low-rank structure (\eqn{r \in \{1, 2, 3\}}):}
#'     ranks are tried in increasing order, and the first fitted factor model
#'     \eqn{\mathbf{R} \approx \mathbf{\Lambda}\mathbf{\Lambda}^\top + \mathbf{\Psi}}
#'     that has off-diagonal residual RMSE at most `rmse_thresh`, relative
#'     misfit at most 0.005 on the scale of the pairwise-difference variances
#'     \eqn{\mathrm{Var}(X_i - X_j)}, and a Gauss--Hermite grid within budget
#'     is used. The distribution is then a double quadrature: tensor
#'     Gauss--Hermite over the \eqn{r} latent factors, and an inner rule over
#'     the minimum chosen per margin (Gauss--Hermite, or composite
#'     Gauss--Legendre when conditional SDs differ strongly). This engine is
#'     \emph{approximate}: it evaluates the distribution under the fitted
#'     factor model, so its error combines quadrature error (below about
#'     \eqn{10^{-6}} in the CDF at the default `n_gh`; see that argument) and
#'     model misfit (up to a few \eqn{10^{-4}} at the misfit limit; zero when
#'     \eqn{\mathbf{R}} has exact rank-\eqn{r} factor structure). Ranks
#'     \eqn{\ge 4} are only used when requested through `method = "factor"`.
#'   \item \strong{Fallback:} randomized Sobol quasi-Monte Carlo
#'     ([qrng::sobol()]; Owen, 1995). The CDF is the empirical CDF of `n_sim`
#'     draws (a step function with resolution `1 / n_sim`; at the default
#'     \eqn{2^{17}} its standard error near the median is roughly
#'     \eqn{5 \times 10^{-4}}, and no error estimate is returned), quantiles
#'     are type-8 sample quantiles, and the density is a kernel density
#'     estimate reflected at 0 (which smooths peaks; expect errors of a few
#'     percent). Owen scrambling is used when \pkg{spacefillr} is installed,
#'     otherwise a digital shift; without \pkg{qrng}, antithetic
#'     pseudo-random sampling is used. Draws are cached per (parameters,
#'     `n_sim`, `seed`), so repeated calls with the same inputs reuse one
#'     simulation. Powers of 2 for `n_sim` keep the Sobol points balanced.
#' }
#' Use [maxdiff_engine()] to see which engine a given call would use.
#'
#' `method = "exact"` forces one of the first three engines (and errors if none
#' applies); `method = "factor"` forces the factor engine (rank `factor_rank`,
#' default 2); `method = "qmc"` forces simulation.
#'
#' Upper-tail probabilities (`lower.tail = FALSE`) are computed directly by
#' every deterministic engine, without \eqn{1 - F} cancellation, and
#' `qmaxdiff` inverts whichever tail holds the smaller probability, so small
#' probabilities in either tail (given on the natural or log scale) give
#' finite quantiles with full relative precision. For the QMC engine, upper
#' tails are \eqn{1 - F} of the empirical CDF.
#'
#' Means and variances (`emaxdiff`, `vmaxdiff`) of the quadrature engines are
#' integrals of the CDF and survival function about the median, so the
#' variance has no \eqn{E[M^2] - E[M]^2} cancellation when \eqn{E[M]} is large
#' relative to \eqn{\mathrm{SD}(M)}.
#'
#' @param x,q Numeric vector of quantiles (discrepancy thresholds).
#' @param prob Numeric vector of probabilities.
#' @param n Number of random observations to generate.
#' @param p Integer \eqn{\ge 2}; dimension of the multivariate normal vector.
#' @param mean Scalar or length-`p` vector of means.
#' @param sd Scalar or length-`p` vector of strictly positive standard
#'   deviations.
#' @param cor Scalar common correlation (giving an equicorrelation matrix) or
#'   a \eqn{p \times p} correlation matrix. A mildly indefinite matrix (e.g.
#'   from rounded entries; smallest eigenvalue between \eqn{-0.1} and
#'   \eqn{-10^{-10}}) is replaced, with a warning, by the nearest positive
#'   semi-definite correlation matrix (eigenvalues clipped at 0, unit diagonal
#'   restored), which every engine then uses; more strongly indefinite
#'   matrices are an error.
#' @param log,log.p Logical; if `TRUE`, densities/probabilities are given on
#'   the log scale.
#' @param lower.tail Logical; if `TRUE` (default), probabilities are
#'   \eqn{P(M_p \le q)}, otherwise \eqn{P(M_p > q)}.
#' @param method Computation engine: `"auto"` (default), `"exact"`,
#'   `"factor"`, or `"qmc"`. See Details.
#' @param factor_rank Optional integer rank \eqn{r \in [1, p-1]} for the factor
#'   engine. Under `method = "auto"` it skips automatic rank selection but is
#'   ignored when an exact engine applies (\eqn{p \le 3} or equicorrelated).
#' @param cve_thresh Optional screen for `method = "auto"`: ranks whose top
#'   \eqn{r} eigenvalues explain less than this share of
#'   \eqn{\mathrm{tr}(\mathbf{R})} are not tried. The default `0` disables
#'   the screen (explained variance includes the unique variances, so it is a
#'   poor guide to whether a factor model fits).
#' @param rmse_thresh Maximum off-diagonal residual RMSE of the fitted factor
#'   model for the factor engine to be selected under `method = "auto"`
#'   (default `0.02`). A relative misfit limit of 0.005 on the scale of the
#'   pairwise-difference variances also applies.
#' @param n_gh Optional integer number of Gauss--Hermite nodes per factor axis
#'   (factor engine only). By default it is chosen from the sharpness
#'   \eqn{\kappa = \max_{i<j} \|\mathbf{b}_i - \mathbf{b}_j\| /
#'   \sqrt{s_i^2 + s_j^2}} of the conditional distribution in the factors
#'   (\eqn{\mathbf{b}_i} the loadings on the data scale and \eqn{s_i} the
#'   unique SDs), as \eqn{\max(4 + 12\kappa, 9 + 6\kappa^2)}, which kept the
#'   CDF error below \eqn{10^{-6}} in calibration. The tensor grid is capped
#'   at about \eqn{4 \times 10^4} nodes; under `method = "auto"` a model that
#'   needs more uses QMC instead, and under `method = "factor"` a warning is
#'   given.
#' @param n_sim Integer number of QMC draws (QMC engine only; default
#'   \eqn{2^{17}}).
#' @param seed Seed for the randomized QMC point set (QMC engine only). A fixed
#'   seed gives reproducible results and does not alter the session's random
#'   number stream; `NULL` draws a fresh randomization from the session RNG on
#'   every call.
#'
#' @return
#' `dmaxdiff`, `pmaxdiff` and `qmaxdiff` return numeric vectors the length of
#' `x`, `q` or `prob` (`NA` inputs give `NA`). `rmaxdiff` returns a numeric
#' vector of length `n`. `emaxdiff` and `vmaxdiff` return a single number.
#' `qmaxdiff` returns `0` for probability 0 and `Inf` for probability 1.
#'
#' @seealso [maxdiff_engine()] to inspect engine selection;
#'   [stats::ptukey()] for the iid special case.
#'
#' @references
#' \itemize{
#'   \item Tippett, L. H. C. (1925). On the extreme individuals and the range of
#'     samples taken from a normal population. \emph{Biometrika}, 17(3/4), 364--387.
#'   \item Hartley, H. O. (1942). The range in random samples. \emph{Biometrika},
#'     32(3/4), 334--348.
#'   \item Leone, F. C., Nelson, L. S., & Nottingham, R. B. (1961). The folded
#'     normal distribution. \emph{Technometrics}, 3(4), 543--550.
#'   \item Golub, G. H., & Welsch, J. H. (1969). Calculation of Gauss quadrature
#'     rules. \emph{Mathematics of Computation}, 23(106), 221--230.
#'   \item Maechler, M. (2012). Accurately computing \eqn{\log(1 - \exp(-|a|))}.
#'     Vignette of the \pkg{Rmpfr} package.
#'   \item Plackett, R. L. (1954). A reduction formula for normal multivariate
#'     integrals. \emph{Biometrika}, 41(3/4), 351--360.
#'   \item Owen, A. B. (1995). Randomly permuted (t, m, s)-nets and (t, s)-sequences.
#'     In \emph{Monte Carlo and Quasi-Monte Carlo Methods in Scientific Computing}
#'     (pp. 299--317). Springer.
#' }
#'
#' @examples
#' # Equicorrelated: exact via the Studentized range
#' pmaxdiff(c(10, 20, 30), p = 5, mean = 50, sd = 10, cor = 0.3)
#' qmaxdiff(c(0.5, 0.95), p = 5, mean = 50, sd = 10, cor = 0.3)
#' emaxdiff(p = 5, mean = 50, sd = 10, cor = 0.3)
#'
#' # Heterogeneous trivariate: exact nested quadrature
#' R3 <- matrix(c(1, 0.5, 0.2,
#'                0.5, 1, 0.4,
#'                0.2, 0.4, 1), 3)
#' dmaxdiff(15, p = 3, mean = c(47, 50, 54), sd = c(8, 10, 13), cor = R3)
#' vmaxdiff(p = 3, mean = c(47, 50, 54), sd = c(8, 10, 13), cor = R3)
#'
#' # Simulation
#' set.seed(1)
#' summary(rmaxdiff(1000, p = 4, mean = c(0, 1, 2, 3), cor = 0.2))
#'
#' @name maxdiff
#' @aliases dmaxdiff pmaxdiff qmaxdiff rmaxdiff emaxdiff vmaxdiff
NULL

#' @rdname maxdiff
#' @export
pmaxdiff <- function(q, p, mean = 0, sd = 1, cor = 0,
                     lower.tail = TRUE, log.p = FALSE,
                     method = c("auto", "exact", "factor", "qmc"),
                     factor_rank = NULL, cve_thresh = 0, rmse_thresh = 0.02,
                     n_gh = NULL, n_sim = 2^17, seed = 42) {
  method <- match.arg(method)
  q <- .as_num_arg(q, "q")
  pars <- .parse_maxdiff_params(p, mean, sd, cor)
  eng <- .resolve_engine(pars, method, factor_rank, cve_thresh, rmse_thresh)
  if (eng$engine == "tukey") {
    # Log-space quadrature: both tails keep relative accuracy even where the
    # probability underflows on the natural scale
    res <- rep(if (lower.tail) -Inf else 0.0, length(q))
    res[is.na(q)] <- NA_real_
    pos <- !is.na(q) & q > 0
    if (any(pos)) {
      res[pos] <- .iid_range_log(q[pos] / pars$scale, pars$p, if (lower.tail) "cdf" else "sf")
    }
    return(if (log.p) res else exp(res))
  }
  res <- .prob_eval(q, pars, eng, lower.tail, n_gh = n_gh, n_sim = n_sim, seed = seed)
  if (log.p) res <- log(res)
  res
}

#' @rdname maxdiff
#' @export
dmaxdiff <- function(x, p, mean = 0, sd = 1, cor = 0,
                     log = FALSE,
                     method = c("auto", "exact", "factor", "qmc"),
                     factor_rank = NULL, cve_thresh = 0, rmse_thresh = 0.02,
                     n_gh = NULL, n_sim = 2^17, seed = 42) {
  method <- match.arg(method)
  x <- .as_num_arg(x, "x")
  pars <- .parse_maxdiff_params(p, mean, sd, cor)
  eng <- .resolve_engine(pars, method, factor_rank, cve_thresh, rmse_thresh)
  res <- numeric(length(x))
  valid <- !is.na(x)
  res[!valid] <- NA_real_
  # The p = 2 density (folded normal) is positive at 0; other engines vanish
  # there. The density is 0 at +Inf for every engine.
  pos <- valid & is.finite(x) & (if (eng$engine == "p2") x >= 0.0 else x > 0.0)
  if (eng$engine == "tukey") {
    lres <- ifelse(valid, -Inf, NA_real_)
    if (any(pos)) {
      lres[pos] <- .iid_range_log(x[pos] / pars$scale, pars$p, "pdf") - log(pars$scale)
    }
    return(if (log) lres else exp(lres))
  }
  if (any(pos)) {
    xp <- x[pos]
    res[pos] <- if (eng$engine == "qmc") {
      ranges <- .sim_qmc_ranges(n_sim, pars, seed = seed)
      dens <- stats::density(c(ranges, -ranges), from = 0.0, n = 4096L)
      2.0 * stats::approx(dens$x, dens$y, xout = xp, rule = 2)$y
    } else {
      .det_eval(pars, eng, n_gh)(xp, "pdf")$f
    }
  }
  if (log) res <- log(res)
  res
}

#' @rdname maxdiff
#' @export
qmaxdiff <- function(prob, p, mean = 0, sd = 1, cor = 0,
                     lower.tail = TRUE, log.p = FALSE,
                     method = c("auto", "exact", "factor", "qmc"),
                     factor_rank = NULL, cve_thresh = 0, rmse_thresh = 0.02,
                     n_gh = NULL, n_sim = 2^17, seed = 42) {
  method <- match.arg(method)
  prob <- .as_num_arg(prob, "prob")
  pars <- .parse_maxdiff_params(p, mean, sd, cor)
  eng <- .resolve_engine(pars, method, factor_rank, cve_thresh, rmse_thresh)

  # Log of the probability in the tail the caller gave
  if (log.p) {
    if (any(prob > 0.0, na.rm = TRUE)) stop("'prob' values must be <= 0 when log.p = TRUE.", call. = FALSE)
    lp <- prob
  } else {
    if (any(prob < 0.0 | prob > 1.0, na.rm = TRUE)) stop("'prob' values must lie in [0, 1].", call. = FALSE)
    lp <- log(prob)
  }

  out <- rep(NA_real_, length(lp))
  ok <- !is.na(lp)
  # Probability 0 / 1 in the given tail
  out[ok & lp == -Inf] <- if (lower.tail) 0.0 else Inf
  out[ok & lp == 0.0] <- if (lower.tail) Inf else 0.0
  mid <- which(ok & lp > -Inf & lp < 0.0)
  if (!length(mid)) return(out)
  lpm <- lp[mid]

  if (eng$engine == "qmc") {
    pl <- if (lower.tail) exp(lpm) else -expm1(lpm)
    ranges <- .sim_qmc_ranges(n_sim, pars, seed = seed)
    out[mid] <- .quantile8_sorted(ranges, pl)
    return(out)
  }

  # Invert the CDF unless the upper-tail probability is small (< 1e-4), where
  # 1 - F would lose relative precision; then invert the survival function.
  # (The survival function costs more for the factor engine, which cannot
  # prune its terms, so it is used only where it matters.)
  lu <- if (lower.tail) .log1mexp(lpm) else lpm   # log upper-tail probability
  upper <- lu < log(1e-4)
  lt <- ifelse(upper, lu, if (lower.tail) lpm else .log1mexp(lpm))

  x0 <- NULL
  if (eng$engine == "tukey") {
    x0 <- pars$scale * suppressWarnings(stats::qtukey(
      lt, nmeans = pars$p, df = Inf, lower.tail = !upper, log.p = TRUE
    ))
  }
  out[mid] <- .invert_tail(lt, upper, .det_eval(pars, eng, n_gh),
                           .maxdiff_upper_bound(pars), x0 = x0)
  out
}

#' @rdname maxdiff
#' @export
rmaxdiff <- function(n, p, mean = 0, sd = 1, cor = 0) {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 0 || n %% 1 != 0) {
    stop("'n' must be a single non-negative integer.", call. = FALSE)
  }
  pars <- .parse_maxdiff_params(p, mean, sd, cor)
  if (pars$is_tukey) {
    Z <- matrix(stats::rnorm(n * pars$p), nrow = n, ncol = pars$p)
    return(pars$scale * .row_range(Z, rep(0.0, pars$p)))
  }
  S_half <- .sqrt_cov(pars$Sigma)
  Z <- matrix(stats::rnorm(n * pars$p), nrow = n, ncol = pars$p)
  .row_range(Z %*% S_half, pars$mu)
}

#' @rdname maxdiff
#' @export
emaxdiff <- function(p, mean = 0, sd = 1, cor = 0,
                     method = c("auto", "exact", "factor", "qmc"),
                     factor_rank = NULL, cve_thresh = 0, rmse_thresh = 0.02,
                     n_gh = NULL, n_sim = 2^17, seed = 42) {
  method <- match.arg(method)
  pars <- .parse_maxdiff_params(p, mean, sd, cor)
  eng <- .resolve_engine(pars, method, factor_rank, cve_thresh, rmse_thresh)
  .emax_eval(pars, eng, n_gh = n_gh, n_sim = n_sim, seed = seed)
}

#' @rdname maxdiff
#' @export
vmaxdiff <- function(p, mean = 0, sd = 1, cor = 0,
                     method = c("auto", "exact", "factor", "qmc"),
                     factor_rank = NULL, cve_thresh = 0, rmse_thresh = 0.02,
                     n_gh = NULL, n_sim = 2^17, seed = 42) {
  method <- match.arg(method)
  pars <- .parse_maxdiff_params(p, mean, sd, cor)
  eng <- .resolve_engine(pars, method, factor_rank, cve_thresh, rmse_thresh)
  if (eng$engine == "p2") {
    # Var = sd^2 + mu^2 - E^2 = sd^2 - (E - |mu|)(E + |mu|), with
    # E - |mu| = sd sqrt(2 / pi) exp(-d^2 / 2) - 2 |mu| Phi(-|d|), d = mu / sd
    m <- .p2_moments(pars)
    if (m$sd_d == 0) return(0.0)
    amu <- abs(m$mu_d)
    d <- amu / m$sd_d
    e_minus <- m$sd_d * sqrt(2.0 / pi) * exp(-d^2 / 2.0) - 2.0 * amu * stats::pnorm(-d)
    return(max(0.0, m$sd_d^2 - e_minus * (e_minus + 2.0 * amu)))
  }
  if (eng$engine %in% c("tukey", "p3", "factor")) {
    return(.moments_det(pars, eng, n_gh = n_gh)$var)
  }
  ranges <- .sim_qmc_ranges(n_sim, pars, seed = seed)
  stats::var(ranges)
}

#' Report the Engine Used for a Maximum Pairwise Discrepancy Model
#'
#' Resolves the computation engine that [pmaxdiff()] and its siblings would
#' use for the given model and settings, without evaluating the distribution.
#'
#' @inheritParams maxdiff
#'
#' @return A list with elements
#' \describe{
#'   \item{`engine`}{One of `"p2"`, `"tukey"`, `"p3"`, `"factor"`, `"qmc"`.}
#'   \item{`exact`}{`TRUE` for the closed-form / exact quadrature engines.}
#'   \item{`factor_rank`, `factor_rmse`, `factor_misfit`}{For the factor
#'     engine: the rank, the off-diagonal residual RMSE of the fitted factor
#'     model, and its largest relative misfit on the scale of the
#'     pairwise-difference variances; otherwise `NA`.}
#'   \item{`n_gh`, `n_gh_needed`}{For the factor engine: the Gauss--Hermite
#'     nodes per axis that will be used, and the number the default rule asks
#'     for (larger than `n_gh` only when the grid budget caps it); otherwise
#'     `NA`.}
#'   \item{`qmc_generator`}{For the QMC engine: `"sobol-owen"`,
#'     `"sobol-shift"` or `"antithetic-mc"`, depending on installed packages;
#'     otherwise `NA`.}
#' }
#'
#' @seealso [maxdiff]
#'
#' @examples
#' maxdiff_engine(p = 5, cor = 0.3)
#' L <- cbind(c(0.9, 0.85, 0.8, 0.3, 0.2, 0.25), c(0.2, 0.3, 0.35, 0.85, 0.9, 0.8))
#' R <- tcrossprod(L); diag(R) <- 1
#' maxdiff_engine(p = 6, cor = R)
#' @export
maxdiff_engine <- function(p, mean = 0, sd = 1, cor = 0,
                           method = c("auto", "exact", "factor", "qmc"),
                           factor_rank = NULL, cve_thresh = 0, rmse_thresh = 0.02,
                           n_gh = NULL) {
  method <- match.arg(method)
  pars <- .parse_maxdiff_params(p, mean, sd, cor)
  eng <- .resolve_engine(pars, method, factor_rank, cve_thresh, rmse_thresh)
  is_factor <- eng$engine == "factor"
  list(
    engine = eng$engine,
    exact = eng$engine %in% c("p2", "tukey", "p3"),
    factor_rank = if (is_factor) ncol(eng$fit$Lambda) else NA_integer_,
    factor_rmse = if (is_factor) eng$fit$rmse else NA_real_,
    factor_misfit = if (is_factor) .factor_misfit(pars, eng$fit) else NA_real_,
    n_gh = if (is_factor) .factor_plan(pars, eng$fit, n_gh)$n_gh else NA_integer_,
    n_gh_needed = if (is_factor) .factor_plan(pars, eng$fit)$n_needed else NA_integer_,
    qmc_generator = if (eng$engine == "qmc") .qmc_generator() else NA_character_
  )
}
