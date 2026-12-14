#' Synthetic embeddings with planted classes
#'
#' Generates unit vectors around random class prototypes in a planted model: prototypes
#' \eqn{\boldsymbol{\mu}_c} are random unit vectors in \eqn{\mathbb{R}^d}, and a sample of
#' class \eqn{c} in patch \eqn{g} is
#' \eqn{\hat{\mathbf{x}} = \mathrm{normalise}(\boldsymbol{\mu}_c + \tau \mathbf{b}_g + \sigma \mathbf{z})}
#' with \eqn{\mathbf{b}_g, \mathbf{z} \sim N(\mathbf{0}, \mathbf{I}/d)}. Samples sit in
#' spatial patches, so nearby samples share a class and the patch offset
#' \eqn{\mathbf{b}_g}: they resemble each other more than distant samples of the same class,
#' as in real maps.
#' The output is synthetic and is not AlphaEarth data. It uses R's own generator
#' ([set.seed()]), not [np_rng()]. A `seed` is local to the call: the global random stream
#' is restored on exit, so code after the call draws as if it had not run.
#'
#' @param n_per_class Samples per class.
#' @param n_classes Number of classes.
#' @param d Embedding dimension.
#' @param noise Scale \eqn{\sigma} of the noise of each sample.
#' @param patch_noise Scale \eqn{\tau} of the offset shared by the samples of a patch.
#' @param extent Side of the square study area in metres.
#' @param patches Number of spatial patches per class.
#' @param seed Seed passed to [set.seed()] for this call only; `NULL` draws from (and
#'   advances) the current stream.
#' @return A list with `X` (unit rows), `y` (integer class 1 to `n_classes`), `patch`
#'   (patch id), `xy` (coordinates in metres) and `prototypes`.
#' @examples
#' s <- simulate_embeddings(20, 3, seed = 1)
#' dim(s$X)
#' table(s$y)
#' @export
simulate_embeddings <- function(n_per_class = 50, n_classes = 4, d = 64, noise = 1,
                                patch_noise = 0.5, extent = 5000, patches = 3, seed = NULL) {
  if (!is.null(seed)) {
    # Local seed: restore the caller's stream (or its absence) on exit.
    genv <- globalenv()
    old <- if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
      get(".Random.seed", envir = genv, inherits = FALSE)
    }
    on.exit(if (is.null(old)) {
      rm(".Random.seed", envir = genv)
    } else {
      assign(".Random.seed", old, envir = genv)
    }, add = TRUE)
    set.seed(seed)
  }
  P <- normalise_rows(matrix(stats::rnorm(n_classes * d), n_classes, d))
  y <- rep(seq_len(n_classes), each = n_per_class)
  which_patch <- (y - 1) * patches + sample.int(patches, length(y), replace = TRUE)
  B <- matrix(stats::rnorm(n_classes * patches * d), n_classes * patches, d) / sqrt(d)
  Z <- matrix(stats::rnorm(length(y) * d), length(y), d) / sqrt(d)
  X <- normalise_rows(P[y, , drop = FALSE] + patch_noise * B[which_patch, , drop = FALSE] +
                        noise * Z)
  centres <- matrix(stats::runif(n_classes * patches * 2, 0.1 * extent, 0.9 * extent), ncol = 2)
  xy <- centres[which_patch, , drop = FALSE] +
    matrix(stats::rnorm(length(y) * 2, 0, 0.04 * extent), ncol = 2)
  colnames(xy) <- c("x", "y")
  list(X = X, y = y, patch = which_patch, xy = xy, prototypes = P)
}
