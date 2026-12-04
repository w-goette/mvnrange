# Plain-R reference implementations used to validate the compiled kernels.

# Same quadrature as the compiled kernel (tensor Gauss-Hermite over factors,
# per-margin inner rules from .inner_rules(), normalized by the total mass
# sum_k P(X_k = min)), written with plain vectorized R.
ref_factor_cdf <- function(q, pars, fit, n_gh, w_tol = 1e-14) {
  p <- pars$p
  r <- ncol(fit$Lambda)
  B <- fit$Lambda * pars$sigma
  s_cond <- pars$sigma * sqrt(fit$psi)
  g <- mvnrange:::.gh_normal_quad(n_gh)
  idx <- as.matrix(expand.grid(rep(list(seq_len(n_gh)), r)))
  Fn <- matrix(g$nodes[idx], ncol = r)
  Wn <- apply(matrix(g$weights[idx], ncol = r), 1L, prod)
  keep <- Wn > w_tol
  M <- sweep(Fn[keep, , drop = FALSE] %*% t(B), 2L, pars$mu, "+")
  Wn <- Wn[keep]
  inner <- mvnrange:::.inner_rules(s_cond)
  mass_k <- function(k, cv) {
    i <- (inner$koff[k] + 1L):inner$koff[k + 1L]
    x <- outer(M[, k], s_cond[k] * inner$z[i], "+")
    prod_other <- matrix(1, nrow(M), length(i))
    for (j in seq_len(p)[-k]) {
      zl <- sweep(x, 1L, M[, j], "-") / s_cond[j]
      prod_other <- prod_other * if (is.finite(cv)) {
        stats::pnorm(zl + cv / s_cond[j]) - stats::pnorm(zl)
      } else {
        stats::pnorm(zl, lower.tail = FALSE)
      }
    }
    sum(Wn * as.vector(prod_other %*% inner$w[i]))
  }
  total <- sum(vapply(seq_len(p), mass_k, numeric(1L), cv = Inf))
  vapply(q, function(cv) {
    if (is.na(cv)) return(NA_real_)
    if (cv <= 0) return(0)
    min(1, max(0, sum(vapply(seq_len(p), mass_k, numeric(1L), cv = cv)) / total))
  }, numeric(1L))
}

# Quiet the projection warning for matrices that are indefinite by rounding
quiet_psd <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("positive semi-definite", conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

ref_row_range <- function(X, mu) {
  X <- sweep(X, 2L, mu, "+")
  do.call(pmax, as.data.frame(X)) - do.call(pmin, as.data.frame(X))
}
