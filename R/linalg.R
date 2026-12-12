#' Principal component analysis of embeddings
#'
#' PCA (Jolliffe 2002) by the singular value decomposition of the centred rows,
#' \eqn{\mathbf{X} - \bar{\mathbf{x}} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^{\top}}.
#' Rows with a non-finite value are dropped. The sign of each axis is fixed so that its
#' largest-magnitude loading is positive, which makes the scores deterministic.
#'
#' @param X Numeric matrix, one row per pixel.
#' @return An object of class `aef_pca`: a list with `mean`, `components` (one principal
#'   axis per row, by decreasing variance), `explained_variance` and `explained_ratio`.
#' @seealso [pca_scores()]
#' @examples
#' p <- pca_embeddings(matrix(stats::rnorm(200), ncol = 4))
#' p$explained_ratio
#' @export
pca_embeddings <- function(X) {
  A <- .as_rows(X)
  A <- A[.finite_rows(A), , drop = FALSE]
  if (nrow(A) < 2) stop("PCA needs at least two valid rows.", call. = FALSE)
  mu <- colMeans(A)
  s <- svd(sweep(A, 2, mu))
  vt <- t(s$v)
  idx <- max.col(abs(vt), ties.method = "first")
  sg <- sign(vt[cbind(seq_len(nrow(vt)), idx)])
  sg[sg == 0] <- 1
  vt <- vt * sg
  v <- s$d^2 / (nrow(A) - 1)
  total <- sum(v)
  ratio <- if (total > 0) v / total else v * 0
  structure(list(mean = mu, components = vt, explained_variance = v, explained_ratio = ratio),
            class = "aef_pca")
}

#' Principal component scores
#'
#' @param object An `aef_pca` object from [pca_embeddings()].
#' @param X Numeric matrix with the same columns as the fitted data.
#' @param n Number of leading components to return.
#' @return A matrix with `n` columns of scores.
#' @examples
#' X <- matrix(stats::rnorm(300), ncol = 6)
#' head(pca_scores(pca_embeddings(X), X, 3))
#' @export
pca_scores <- function(object, X, n = 3) {
  A <- .as_rows(X)
  sweep(A, 2, object$mean) %*% t(object$components[seq_len(n), , drop = FALSE])
}

#' @export
print.aef_pca <- function(x, ...) {
  k <- min(5, length(x$explained_ratio))
  cat("PCA of", length(x$mean), "channels; explained ratio of the first", k, "axes:\n")
  print(round(x$explained_ratio[seq_len(k)], 4))
  invisible(x)
}

#' Cosine and chordal distance between unit vectors
#'
#' For unit vectors the chordal (Euclidean) distance and the cosine are tied by
#' \eqn{\lVert \hat{\mathbf{x}} - \hat{\mathbf{y}} \rVert^2 = 2 - 2\,\hat{\mathbf{x}}^{\top}\hat{\mathbf{y}}},
#' so every distance here is computed from dot products.
#'
#' @param X,Y Numeric matrices of unit rows with the same number of columns.
#' @param cos Cosine values.
#' @return `cosine_matrix()`: the `nrow(X)` by `nrow(Y)` matrix of cosines clipped to
#'   \eqn{[-1, 1]}. `chordal_from_cos()`: \eqn{\sqrt{2 - 2c}}. `pairwise_chordal()`: the
#'   matrix of chordal distances between the rows of `X`. `max_cosine()`: a list with the
#'   largest cosine of each row of `X` against the rows of `Y` and its (1-based) index.
#' @examples
#' X <- normalise_rows(matrix(stats::rnorm(12), ncol = 3))
#' cosine_matrix(X, X)
#' chordal_from_cos(c(1, 0, -1))
#' @name distances
NULL

#' @rdname distances
#' @export
cosine_matrix <- function(X, Y) {
  C <- tcrossprod(.as_rows(X), .as_rows(Y))
  .clip(C, -1, 1)
}

#' @rdname distances
#' @export
chordal_from_cos <- function(cos) sqrt(.clip(2 - 2 * cos, 0, Inf))

#' @rdname distances
#' @export
pairwise_chordal <- function(X) chordal_from_cos(cosine_matrix(X, X))

#' @rdname distances
#' @export
max_cosine <- function(X, Y) {
  C <- tcrossprod(.as_rows(X), .as_rows(Y))
  if (nrow(C) == 0) return(list(cos = numeric(0), index = integer(0)))
  idx <- max.col(C, ties.method = "first")
  list(cos = pmin(1, pmax(-1, C[cbind(seq_len(nrow(C)), idx)])), index = idx)
}
