#' Polygon embedding and coherence
#'
#' The mean resultant vector of the unit embeddings inside a polygon (Mardia and Jupp
#' 2000, sect. 2.3.1): \eqn{\bar{\mathbf{m}} = \frac{1}{n}\sum_i \hat{\mathbf{x}}_i},
#' coherence \eqn{\bar{R} = \lVert \bar{\mathbf{m}} \rVert \in [0, 1]} and polygon
#' embedding \eqn{\hat{\mathbf{e}} = \bar{\mathbf{m}} / \bar{R}}.
#'
#' @param X Numeric matrix of unit embeddings of the pixels in one polygon; rows with a
#'   non-finite value are dropped.
#' @return A list with `embedding` (unit vector) and `coherence`. With no valid row both are
#'   `NaN`; when the vectors cancel out (\eqn{\bar{R} = 0}) the embedding is `NaN` and the
#'   coherence 0.
#' @examples
#' x <- normalise_rows(matrix(stats::rnorm(64), nrow = 1))
#' mean_resultant(rbind(x, x, x))$coherence
#' @export
mean_resultant <- function(X) {
  A <- .as_rows(X)
  d <- ncol(A)
  A <- A[.finite_rows(A), , drop = FALSE]
  if (nrow(A) == 0) return(list(embedding = rep(NaN, d), coherence = NaN))
  m <- colMeans(A)
  R <- sqrt(sum(m * m))
  if (R <= 1e-12) return(list(embedding = rep(NaN, d), coherence = 0))
  list(embedding = m / R, coherence = min(1, R))
}

#' Cosine similarity between polygon embeddings
#'
#' @param V Numeric matrix, one polygon embedding per row (rescaled to unit length here).
#' @return A symmetric matrix of cosines; a non-finite row gives a `NaN` row and column.
#' @examples
#' polygon_similarity(rbind(c(1, 0), c(1, 1), c(-1, 0)))
#' @export
polygon_similarity <- function(V) {
  U <- normalise_rows(.as_rows(V))
  .clip(tcrossprod(U), -1, 1)
}
