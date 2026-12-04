# mvnrange 0.1.0

## Accuracy

* Factor engine: the inner integral over the minimum now uses a rule per
  margin (Gauss-Hermite with more nodes as `p` grows, or composite
  Gauss-Legendre when conditional SDs differ strongly). The fixed 21-node
  rule gave CDF errors up to ~3e-2 with unequal SDs and a few 1e-3 for
  p >= 20 (the CDF did not reach 1 at p = 30).
* Factor engine: the default `n_gh` now follows the sharpness of the
  conditional distribution in the factors (which depends on the SDs and the
  loading differences), not only the smallest unique variance. Results are
  normalized by the quadrature's total mass.
* Factor engine: the unique-variance floor in the fit is lowered from 0.04 to
  0.005, so loadings up to ~0.997 can be fitted.
* `method = "auto"` tries factor ranks 1, 2, 3 in order and uses the first
  that fits; `cve_thresh` now defaults to 0 (no explained-variance screen).
  A relative misfit limit on the pairwise-difference variances and a grid
  budget check were added; models that fail them use QMC.
* Equicorrelated engine: `stats::ptukey()` is replaced by log-space
  quadrature. Upper tails were 1 - F (wrong by orders of magnitude beyond
  ~1e-13, and 0 for w >= 16) and accuracy degraded for p >= 50.
* Every deterministic engine computes the survival function directly, and
  `qmaxdiff()` inverts the smaller tail, so small upper-tail probabilities
  no longer give `Inf` quantiles.
* `vmaxdiff()` integrates about the median, removing the E[M^2] - E[M]^2
  cancellation when the mean range is large relative to its SD.
* Mildly indefinite `cor` matrices are projected to the nearest PSD
  correlation matrix (with a warning) for every engine, not only QMC.

## Interface

* `maxdiff_engine()` also reports `factor_misfit` and `n_gh_needed`.
* `method = "factor"` warns when the Gauss-Hermite grid needed exceeds the
  budget.
