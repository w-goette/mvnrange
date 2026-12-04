#' mvnrange: Distribution of the Maximum Pairwise Discrepancy for Multivariate Normal Vectors
#'
#' Density, distribution, quantile, random generation, mean and variance of
#' the range \eqn{M_p = X_{(p)} - X_{(1)}} of a multivariate normal vector,
#' computed with the most accurate engine available for the given covariance
#' structure.
#'
#' @section Main functions:
#' \itemize{
#'   \item [pmaxdiff()], [dmaxdiff()], [qmaxdiff()], [rmaxdiff()]: the
#'     distribution functions.
#'   \item [emaxdiff()], [vmaxdiff()]: expectation and variance.
#'   \item [maxdiff_engine()]: which computation engine a call would use.
#' }
#'
#' @keywords internal
#' @useDynLib mvnrange, .registration = TRUE, .fixes = "C_"
"_PACKAGE"
