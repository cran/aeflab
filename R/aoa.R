#' Area of applicability
#'
#' The dissimilarity index and area of applicability of Meyer and Pebesma (2021), without
#' weights or per-axis scaling because the embedding axes share one scale:
#' \deqn{\mathrm{DI}(\hat{\mathbf{x}}) = \frac{\min_i \lVert \hat{\mathbf{x}} - \hat{\mathbf{x}}_i \rVert}{\bar{d}},}
#' with \eqn{\bar{d}} the mean pairwise chordal distance between the training vectors. Each
#' training sample's DI is computed against the samples in other cross-validation folds. The
#' threshold is \eqn{\min(Q_3 + 1.5\,\mathrm{IQR}, \max_i \mathrm{DI}_i)} with type 7
#' quantiles, the rule of `CAST`'s `.di_threshold`; the area of applicability is
#' \eqn{\mathrm{DI} \le} threshold.
#'
#' The threshold comes from the training data alone. With few labels sitting in a few
#' spatial clusters, even the training DI against other folds is large, so the threshold is
#' lenient and much of an unseen class can fall inside the area of applicability. Treat the
#' mask as a statement about support, map the DI itself and check it with a reference sample.
#'
#' @param X_train Numeric matrix of training embeddings (scaled to unit length here).
#' @param folds Fold id per training row.
#' @return `fit_aoa()`: an object of class `aef_aoa` with `train`, `mean_pairwise`,
#'   `threshold` and `train_di`.
#' @examples
#' Tr <- normalise_rows(matrix(stats::rnorm(400), ncol = 10))
#' m <- fit_aoa(Tr, rep(1:5, 8))
#' m$threshold
#' aoa_inside(m, normalise_rows(matrix(stats::rnorm(30), ncol = 10)))
#' @export
fit_aoa <- function(X_train, folds) {
  Tm <- normalise_rows(.as_rows(X_train))
  if (is.null(dim(Tm))) Tm <- matrix(Tm, nrow = 1)
  ok <- .finite_rows(Tm)
  Tm <- Tm[ok, , drop = FALSE]
  folds <- folds[ok]
  n <- nrow(Tm)
  if (n < 2) stop("The area of applicability needs at least two training samples.", call. = FALSE)
  D <- pairwise_chordal(Tm)
  dbar <- mean(D[upper.tri(D)])
  if (!(dbar > 0)) {
    stop("All training vectors are identical; the dissimilarity index is undefined.", call. = FALSE)
  }
  other <- outer(folds, folds, "!=")
  if (!any(other)) other <- !diag(n)
  Dm <- D
  Dm[!other] <- Inf
  di <- apply(Dm, 1, min) / dbar
  di <- di[is.finite(di)]
  structure(list(train = Tm, mean_pairwise = dbar, threshold = aoa_threshold(di), train_di = di),
            class = "aef_aoa")
}

#' @rdname fit_aoa
#' @param train_di Training dissimilarity indices.
#' @return `aoa_threshold()`: the threshold.
#' @export
aoa_threshold <- function(train_di) {
  t <- train_di[is.finite(train_di)]
  q <- stats::quantile(t, c(0.25, 0.75), type = 7, names = FALSE)
  min(q[2] + 1.5 * (q[2] - q[1]), max(t))
}

#' @rdname fit_aoa
#' @param model An `aef_aoa` object.
#' @param X Numeric matrix of unit embeddings.
#' @return `aoa_dissimilarity()`: DI per row (`NaN` for rows with a non-finite value).
#' @export
aoa_dissimilarity <- function(model, X) {
  X <- .as_rows(X)
  ok <- .finite_rows(X)
  out <- rep(NaN, nrow(X))
  if (any(ok)) out[ok] <- chordal_from_cos(max_cosine(X[ok, , drop = FALSE], model$train)$cos) /
      model$mean_pairwise
  out
}

#' @rdname fit_aoa
#' @return `aoa_inside()`: logical per row, `FALSE` for rows with a non-finite value.
#' @export
aoa_inside <- function(model, X) {
  di <- aoa_dissimilarity(model, X)
  is.finite(di) & di <= model$threshold
}

#' @export
print.aef_aoa <- function(x, ...) {
  cat("Area of applicability from", nrow(x$train), "training vectors\n")
  cat("mean pairwise distance:", format(x$mean_pairwise, digits = 6),
      " threshold:", format(x$threshold, digits = 6), "\n")
  invisible(x)
}
