# mvnrange

**mvnrange** computes the distribution of the range of a multivariate normal vector: the largest absolute difference between any two of its elements,

$$
M_p = \max_{i<j} \lvert X_i - X_j \rvert = X_{(p)} - X_{(1)}, \qquad \mathbf{X} \sim N_p(\boldsymbol{\mu}, \boldsymbol{\Sigma}).
$$

In neuropsychology, this is the *maximum discrepancy* between the highest and lowest scores in a test profile. When all tests share the same mean, standard deviation and intercorrelation, the distribution is a rescaled studentized range, which `stats::ptukey()` handles. **mvnrange** also covers test-specific means, test-specific standard deviations and arbitrary correlation matrices, so a profile can be compared with the distribution for the tests actually given.

## Installation

```r
# install.packages("remotes")
remotes::install_github("w-goette/mvnrange")
```

The package contains C code, so installing from source needs a compiler: the Xcode Command Line Tools on macOS (`xcode-select --install`) or Rtools on Windows. The optional packages **qrng** and **spacefillr** improve the simulation engine (see below).

## Functions

The functions follow R's usual `d`/`p`/`q`/`r` naming:

| Function | Returns |
|---|---|
| `dmaxdiff(x, p, mean, sd, cor)` | Density |
| `pmaxdiff(q, p, mean, sd, cor)` | Distribution function; `lower.tail = FALSE` gives upper-tail probabilities |
| `qmaxdiff(prob, p, mean, sd, cor)` | Quantiles |
| `rmaxdiff(n, p, mean, sd, cor)` | Random draws |
| `emaxdiff(p, mean, sd, cor)` | Expected value |
| `vmaxdiff(p, mean, sd, cor)` | Variance |
| `maxdiff_engine(p, mean, sd, cor)` | Which computation engine a call would use, and whether it is exact |

`mean` and `sd` may each be a single value or a vector of length `p`. `cor` may be a single common correlation or a `p` × `p` correlation matrix.

## Example

```r
library(mvnrange)

# Nine T-scores (mean 50, SD 10) that intercorrelate at .35.
# Probability that a healthy person's highest and lowest scores differ by 28 points or more:
pmaxdiff(28, p = 9, mean = 50, sd = 10, cor = 0.35, lower.tail = FALSE)

# 95th percentile of the maximum discrepancy:
qmaxdiff(0.95, p = 9, mean = 50, sd = 10, cor = 0.35)

# The same questions for a battery with its own correlation matrix R:
# pmaxdiff(28, p = nrow(R), mean = 50, sd = 10, cor = R, lower.tail = FALSE)
# maxdiff_engine(p = nrow(R), cor = R)   # check which engine was used
```

## Computation engines

With the default `method = "auto"`, the package uses the most accurate engine that applies to the inputs:

| Engine | Applies when | Accuracy |
|---|---|---|
| Folded normal | *p* = 2 | Exact closed form |
| Studentized range | Equal means, equal SDs and one common correlation | Exact; one-dimensional quadrature on the log scale, so both tails keep full relative precision |
| Bivariate normal quadrature | *p* = 3, any parameters | Exact up to quadrature error (about 1e-10) |
| Factor quadrature | The correlation matrix is well fitted by 1 to 3 factors | Approximate: the result is exact for the fitted factor model, so its error includes the model's misfit (a CDF error of a few 1e-4 at most at the default misfit limit) |
| Quasi-Monte Carlo | Anything else | Simulation (randomized Sobol points); the CDF has a standard error of about 5e-4 near the median at the default 2^17 draws |

Use `maxdiff_engine()` to see which engine a call uses, and `method = "exact"`, `"factor"` or `"qmc"` to force one. Only the first three engines are exact. Results from the factor and quasi-Monte Carlo engines should be reported as approximations. The documentation (`?pmaxdiff`) gives the details and references.

## Citation

If you use **mvnrange**, please cite the archived release:

> Goette, W. F. (2026). *mvnrange: Distribution of the maximum pairwise discrepancy for multivariate normal vectors* (Version 0.1.0) [R package]. [⟨DOI⟩](https://doi.org/10.5281/zenodo.24842016)

## License

MIT © William Goette
