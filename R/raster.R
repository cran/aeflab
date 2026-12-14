#' Embedding matrix from a raster or table
#'
#' Turns the 64 bands of an AlphaEarth embedding raster (or any multi-band raster, matrix or
#' data frame) into the pixel-by-channel matrix the analytics expect. Raw Int8 values
#' (detected from the value range, or forced with `raw = TRUE`) are de-quantised and every
#' row is scaled to unit length with [to_unit()]. A `terra::SpatRaster` needs the `terra`
#' package, which is suggested, not required.
#'
#' The automatic detection (`raw = NA`) looks only at the values, so it can be wrong: raw
#' values that are all 0 or 1 (or all in \eqn{[-1, 1]}) are taken as already de-quantised,
#' and de-quantised values that happen to be whole numbers above 1 are taken as raw. The
#' storage type of `x` is not used. When the source is known, set `raw = TRUE` or
#' `raw = FALSE` explicitly.
#'
#' @param x A `terra::SpatRaster`, a matrix or a data frame with one column per channel.
#' @param raw `TRUE` for stored Int8 values, `FALSE` for de-quantised values, `NA` to decide
#'   from the data (all finite values whole numbers in \eqn{[-128, 127]} and at least one
#'   outside \eqn{[-1, 1]}). Setting it explicitly is recommended.
#' @return A numeric matrix of unit rows, `NaN` for nodata pixels, in the raster's cell
#'   order (row by row from the top left).
#' @examples
#' q <- matrix(c(10L, -20L, 30L, -128L, 5L, 5L), nrow = 2, byrow = TRUE)
#' embedding_matrix(q)
#' \donttest{
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   r <- terra::rast(nrows = 2, ncols = 2, nlyrs = 3, vals = rep(c(10, -20, 30, 5), 3))
#'   embedding_matrix(r)
#' }
#' }
#' @export
embedding_matrix <- function(x, raw = NA) {
  if (inherits(x, "SpatRaster")) {
    if (!requireNamespace("terra", quietly = TRUE)) {
      stop("Reading a SpatRaster needs the 'terra' package.", call. = FALSE)
    }
    x <- terra::values(x, mat = TRUE)
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  x <- .as_rows(x)
  if (is.na(raw)) {
    f <- x[is.finite(x)]
    raw <- length(f) > 0 && all(f == round(f)) && all(f >= -128 & f <= 127) && any(abs(f) > 1)
  }
  if (isTRUE(raw)) {
    x[!is.finite(x)] <- -128
    storage.mode(x) <- "integer"
  }
  to_unit(x)$x
}

#' Put per-pixel values back on a raster grid
#'
#' @param values Numeric vector (or matrix with one column per layer) in the cell order of
#'   `template`.
#' @param template A `terra::SpatRaster` giving the grid.
#' @param names Layer names.
#' @return A `terra::SpatRaster` with the template's extent, resolution and CRS.
#' @examples
#' \donttest{
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   r <- terra::rast(nrows = 2, ncols = 2, nlyrs = 3, vals = stats::rnorm(12))
#'   X <- embedding_matrix(r, raw = FALSE)
#'   to_raster(similarity_score(X, X[1, , drop = FALSE]), r, "score")
#' }
#' }
#' @export
to_raster <- function(values, template, names = NULL) {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Writing a SpatRaster needs the 'terra' package.", call. = FALSE)
  }
  v <- as.matrix(values)
  out <- terra::rast(template, nlyrs = ncol(v))
  terra::values(out) <- v
  if (!is.null(names)) names(out) <- names
  out
}
