#' De-quantise AlphaEarth Int8 embeddings
#'
#' Google stores each of the 64 embedding channels as a signed 8-bit integer
#' \eqn{q \in [-127, 127]}, with \eqn{-128} marking a masked pixel. The stored value maps
#' back to \eqn{x = \mathrm{sign}(q)\,(q / 127.5)^2}.
#'
#' @param q Integer (or numeric) vector, matrix or array of raw values.
#' @return A double object of the same shape; `-128` gives `NaN`.
#' @seealso [quantise()], [normalise_rows()], [to_unit()]
#' @examples
#' dequantise(c(-128, -127, 0, 64, 127))
#' @export
dequantise <- function(q) {
  f <- as.numeric(q)
  out <- sign(f) * (f / 127.5)^2
  out[!is.na(f) & f == -128] <- NaN
  out[is.na(f)] <- NaN
  attributes(out) <- attributes(q)
  storage.mode(out) <- "double"
  out
}

#' Quantise embeddings to AlphaEarth Int8 values
#'
#' The inverse of [dequantise()]: \eqn{q = \mathrm{round}(\mathrm{sign}(x)\sqrt{|x|}\cdot 127.5)},
#' clipped to \eqn{[-127, 127]}; non-finite values give \eqn{-128}.
#'
#' @param x Numeric vector, matrix or array.
#' @return An integer object of the same shape.
#' @examples
#' quantise(dequantise(-127:127))
#' @export
quantise <- function(x) {
  a <- as.numeric(x)
  bad <- !is.finite(a)
  a[bad] <- 0
  q <- round(sign(a) * sqrt(abs(a)) * 127.5)
  q <- pmin(127, pmax(-127, q))
  q[bad] <- -128
  out <- as.integer(q)
  attributes(out) <- attributes(x)
  storage.mode(out) <- "integer"
  out
}

# Clip keeping dim and names (pmin/pmax copy attributes from their first argument only).
.clip <- function(x, lo, hi) {
  x[!is.na(x) & x < lo] <- lo
  x[!is.na(x) & x > hi] <- hi
  x
}

.as_rows <- function(X) {
  if (is.data.frame(X)) X <- as.matrix(X)
  if (is.null(dim(X))) X <- matrix(as.numeric(X), nrow = 1)
  if (length(dim(X)) != 2) stop("Expected a matrix with one row per pixel.", call. = FALSE)
  storage.mode(X) <- "double"
  X
}

.finite_rows <- function(X) {
  if (ncol(X) == 0) return(rep(TRUE, nrow(X)))
  rowSums(!is.finite(X)) == 0
}

#' Scale rows to unit length
#'
#' Divides each row of `X` by its Euclidean norm, so that the dot product of two rows is
#' their cosine. A zero or non-finite row becomes `NaN` in every column.
#'
#' @param X Numeric matrix with one row per pixel (a vector is treated as one row).
#' @return A matrix of the same shape (a vector when `X` is a vector).
#' @examples
#' normalise_rows(rbind(c(3, 4), c(0, 0)))
#' @export
normalise_rows <- function(X) {
  was_vector <- is.null(dim(X))
  A <- .as_rows(X)
  n <- sqrt(rowSums(A * A))
  ok <- is.finite(n) & n > 0
  inv <- ifelse(ok, 1 / ifelse(ok, n, 1), NaN)
  out <- A * inv
  if (was_vector) as.vector(out) else out
}

#' Rows without nodata
#'
#' @param X Numeric matrix of de-quantised values or raw integers.
#' @return Logical vector, `TRUE` where no column is `-128` (raw integers) or
#'   non-finite (doubles).
#' @examples
#' valid_rows(rbind(c(1L, 2L), c(-128L, 3L)))
#' @export
valid_rows <- function(X) {
  if (is.data.frame(X)) X <- as.matrix(X)
  if (is.null(dim(X))) X <- matrix(X, nrow = 1)
  if (is.integer(X)) return(rowSums(X == -128L | is.na(X)) == 0)
  .finite_rows(X)
}

#' Unit embedding vectors from raw values
#'
#' De-quantises integer input with [dequantise()] (double input is used as it is), then
#' scales every row to unit length with [normalise_rows()].
#'
#' @param q Integer or numeric matrix, one row per pixel and one column per channel.
#' @return A list with `x` (unit rows, `NaN` for nodata) and `valid` (logical per row).
#' @examples
#' u <- to_unit(matrix(c(10L, -20L, 30L, -128L, 5L, 5L), nrow = 2, byrow = TRUE))
#' u$valid
#' @export
to_unit <- function(q) {
  if (is.data.frame(q)) q <- as.matrix(q)
  x <- if (is.integer(q)) dequantise(q) else q
  u <- normalise_rows(x)
  if (is.null(dim(u))) u <- matrix(u, nrow = 1)
  list(x = u, valid = .finite_rows(u))
}
