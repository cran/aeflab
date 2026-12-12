.finite <- function(values) {
  v <- as.numeric(values)
  v[is.finite(v)]
}

# Sequential double-precision cumulative sum (NumPy's cumsum); base cumsum() accumulates in
# long double on most platforms.
.cumsum_double <- function(x) Reduce(`+`, x, accumulate = TRUE)

# np.histogram with uniform bins on [lo, hi], including its edge corrections.
.histogram <- function(v, bins, lo, hi) {
  step <- (hi - lo) / bins
  edges <- (0:bins) * step + lo
  edges[bins + 1] <- hi
  idx <- floor(((v - lo) / (hi - lo)) * bins)
  idx[idx == bins] <- bins - 1
  dec <- v < edges[idx + 1]
  idx[dec] <- idx[dec] - 1
  inc <- v >= edges[idx + 2] & idx != bins - 1
  idx[inc] <- idx[inc] + 1
  list(counts = tabulate(idx + 1, nbins = bins), edges = edges)
}

#' Automatic thresholds for a score or distance distribution
#'
#' \describe{
#'   \item{`otsu_threshold()`}{Otsu (1979): the histogram cut that maximises the
#'     between-class variance
#'     \eqn{t^{*} = \arg\max_t \omega_0(t)\,\omega_1(t)\,(\mu_0(t) - \mu_1(t))^2}.
#'     A plateau of equal maxima (empty bins between the modes) resolves to its middle.
#'     Values \eqn{\le t^{*}} form the lower class.}
#'   \item{`mad_threshold()`}{\eqn{t = \tilde{d} + k \cdot 1.4826 \cdot
#'     \mathrm{median}_i |d_i - \tilde{d}|} (Leys et al. 2013).}
#'   \item{`percentile_threshold()`}{the value above which the top `top_percent` per cent
#'     lie (linear interpolation, R quantile type 7).}
#' }
#' Non-finite values are ignored.
#'
#' @param values Numeric vector (or any numeric object).
#' @param bins Number of histogram bins.
#' @param k Multiplier of the scaled MAD.
#' @param top_percent Share of values above the threshold, in per cent.
#' @return A single number; `NaN` when it is undefined (for Otsu: fewer than two
#'   distinct values).
#' @examples
#' set.seed(1)
#' v <- c(stats::rnorm(500, 0.2, 0.05), stats::rnorm(500, 0.8, 0.05))
#' otsu_threshold(v)
#' mad_threshold(c(1, 2, 3, 4, 100), 3)
#' percentile_threshold(0:100, 10)
#' @name thresholds
NULL

#' @rdname thresholds
#' @export
otsu_threshold <- function(values, bins = 256) {
  v <- .finite(values)
  if (length(v) < 2) return(NaN)
  lo <- min(v)
  hi <- max(v)
  if (lo == hi) return(NaN)
  h <- .histogram(v, bins, lo, hi)
  p <- h$counts / sum(h$counts)
  edges <- h$edges
  centres <- 0.5 * (edges[-length(edges)] + edges[-1])
  w0 <- .cumsum_double(p)
  w1 <- 1 - w0
  m <- .cumsum_double(p * centres)
  mt <- m[length(m)]
  between <- (mt * w0 - m)^2 / (w0 * w1)
  between[!is.finite(between)] <- -1
  b <- between[-length(between)]
  k <- which.max(b)
  tol <- b[k] * (1 - 1e-12)
  lo_i <- k
  hi_i <- k
  while (lo_i > 1 && b[lo_i - 1] >= tol) lo_i <- lo_i - 1
  while (hi_i < length(b) && b[hi_i + 1] >= tol) hi_i <- hi_i + 1
  0.5 * (edges[lo_i + 1] + edges[hi_i + 1])
}

#' @rdname thresholds
#' @export
mad_threshold <- function(values, k = 3) {
  v <- .finite(values)
  if (length(v) == 0) return(NaN)
  med <- stats::median(v)
  med + k * 1.4826 * stats::median(abs(v - med))
}

#' @rdname thresholds
#' @export
percentile_threshold <- function(values, top_percent = 1) {
  v <- .finite(values)
  if (length(v) == 0) return(NaN)
  q <- min(100, max(0, 100 - as.numeric(top_percent)))
  unname(stats::quantile(v, q / 100, type = 7))
}
