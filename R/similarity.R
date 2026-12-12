.clean_examples <- function(vectors) {
  V <- .as_rows(vectors)
  V <- V[.finite_rows(V), , drop = FALSE]
  if (nrow(V) > 0) V <- normalise_rows(V)
  V
}

#' Prototype of example embeddings
#'
#' The normalised sum of the unit example vectors,
#' \eqn{\hat{\mathbf{p}} = \sum_i \hat{\mathbf{x}}_i / \lVert \sum_i \hat{\mathbf{x}}_i \rVert}.
#'
#' @param vectors Numeric matrix of examples (one per row); rows with a non-finite value
#'   are dropped and the rest are scaled to unit length first.
#' @return A unit vector.
#' @examples
#' prototype_vector(rbind(c(1, 0), c(0, 1)))
#' @export
prototype_vector <- function(vectors) {
  V <- .clean_examples(vectors)
  if (nrow(V) == 0) stop("No valid example vector.", call. = FALSE)
  p <- normalise_rows(colSums(V))
  if (!all(is.finite(p))) stop("The examples cancel out (their vector sum is zero).", call. = FALSE)
  p
}

#' Example-based similarity score
#'
#' Scores every row of `X` against example embeddings (Brown et al. 2025):
#' \itemize{
#'   \item `"mean"`: \eqn{s = \hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}} with \eqn{\hat{\mathbf{p}}}
#'     the [prototype_vector()] of the positives;
#'   \item `"max"`: \eqn{s = \max_i \hat{\mathbf{x}}^{\top}\hat{\mathbf{x}}_i} over the positives;
#'   \item `"contrast"`: \eqn{s = \hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}_{+} - \hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}_{-}},
#'     which needs negatives.
#' }
#' Rows of `X` with a non-finite value score `NaN`.
#'
#' @param X Numeric matrix of unit embeddings, one row per pixel.
#' @param positives Matrix of positive examples.
#' @param negatives Matrix of negative examples (contrast mode only).
#' @param mode One of `"mean"`, `"max"`, `"contrast"`.
#' @return Numeric vector of scores, one per row of `X`.
#' @examples
#' X <- normalise_rows(matrix(stats::rnorm(40), ncol = 4))
#' similarity_score(X, X[1:2, ], mode = "max")
#' @export
similarity_score <- function(X, positives, negatives = NULL, mode = c("mean", "max", "contrast")) {
  mode <- match.arg(mode)
  X <- .as_rows(X)
  ok <- .finite_rows(X)
  out <- rep(NaN, nrow(X))
  Xv <- X[ok, , drop = FALSE]
  s <- switch(mode,
    mean = as.vector(Xv %*% prototype_vector(positives)),
    max = max_cosine(Xv, .clean_examples(positives))$cos,
    contrast = {
      if (is.null(negatives) || nrow(.clean_examples(negatives)) == 0) {
        stop("Contrast mode needs negative examples.", call. = FALSE)
      }
      as.vector(Xv %*% prototype_vector(positives) - Xv %*% prototype_vector(negatives))
    })
  out[ok] <- pmin(2, pmax(-2, s))
  out
}
