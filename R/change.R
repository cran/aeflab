#' Change between annual embeddings
#'
#' `pair_distance()` gives \eqn{d = 1 - \hat{\mathbf{x}}_t^{\top}\hat{\mathbf{x}}_{t+1}}, which lies
#' in \eqn{[0, 2]} for unit vectors. `change_trajectory()` summarises a series of
#' \eqn{T} years: the total \eqn{\sum_t d_t}, the largest step \eqn{\max_t d_t}, the year
#' step of that maximum \eqn{t^{*} = \arg\max_t d_t} (the change from year \eqn{t^{*}} to
#' \eqn{t^{*}+1}) and the distance between the first and last years. A non-finite value in
#' any year makes the summaries `NaN` for that pixel, never 0.
#'
#' @param X1,X2 Numeric matrices of unit embeddings with matching rows.
#' @param stack A list of \eqn{T \ge 2} such matrices (one per year), or an array with
#'   dimensions `c(T, n, d)`.
#' @return `pair_distance()`: a numeric vector. `change_trajectory()`: a list with `total`,
#'   `max`, `max_step` (1-based: step `t` is the change from year `t` to `t + 1`),
#'   `endpoints` and `steps` (a `(T - 1)` by `n` matrix).
#' @examples
#' x <- normalise_rows(matrix(stats::rnorm(20), ncol = 4))
#' pair_distance(x, -x)
#' change_trajectory(list(x, x, -x))$max_step
#' @export
pair_distance <- function(X1, X2) {
  d <- 1 - rowSums(.as_rows(X1) * .as_rows(X2))
  pmin(2, pmax(0, d))
}

#' @rdname pair_distance
#' @export
change_trajectory <- function(stack) {
  if (is.array(stack) && length(dim(stack)) == 3) {
    stack <- lapply(seq_len(dim(stack)[1]), function(t) stack[t, , ])
  }
  nt <- length(stack)
  if (nt < 2) stop("Change needs at least two years.", call. = FALSE)
  steps <- t(vapply(seq_len(nt - 1), function(t) pair_distance(stack[[t]], stack[[t + 1]]),
                    numeric(nrow(.as_rows(stack[[1]])))))
  if (nt == 2) steps <- matrix(steps, nrow = 1)
  bad <- colSums(!is.finite(steps)) > 0
  filled <- steps
  filled[!is.finite(filled)] <- -Inf
  arg <- apply(filled, 2, which.max)
  total <- colSums(steps)
  mx <- apply(steps, 2, max)
  arg <- as.numeric(arg)
  arg[bad] <- NaN
  total[bad] <- NaN
  mx[bad] <- NaN
  list(total = total, max = mx, max_step = arg,
       endpoints = pair_distance(stack[[1]], stack[[nt]]), steps = steps)
}
