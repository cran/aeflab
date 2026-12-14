.cluster_rows <- function(X) {
  A <- .as_rows(X)
  if (!all(is.finite(A))) {
    stop("Clustering input contains non-finite rows; drop nodata first.", call. = FALSE)
  }
  A
}

# k-means++ seeding on the sphere: the next centre is drawn with probability proportional to
# the squared chordal distance to the nearest chosen centre, 2 - 2 x.c.
.plusplus <- function(X, k, g) {
  n <- nrow(X)
  idx <- g$integers(n) + 1
  d2 <- pmax(0, 2 - 2 * as.vector(X %*% X[idx[1], ]))
  if (k > 1) {
    for (j in 2:k) {
      total <- sum(d2)
      if (total <= 0) {
        remaining <- setdiff(seq_len(n), idx)
        nxt <- if (length(remaining)) remaining[g$integers(length(remaining)) + 1] else g$integers(n) + 1
      } else {
        nxt <- g$choice_p(d2 / total) + 1
      }
      idx <- c(idx, nxt)
      d2 <- pmin(d2, pmax(0, 2 - 2 * as.vector(X %*% X[nxt, ])))
    }
  }
  X[idx, , drop = FALSE]
}

.update_centres <- function(X, labels, k, old) {
  # rowsum() leaves out empty clusters, so the sums go into a full k-row matrix
  C <- matrix(0, k, ncol(X))
  present <- sort(unique(labels))
  C[present, ] <- rowsum(X, labels, reorder = TRUE)
  norms <- sqrt(rowSums(C * C))
  out <- old
  ok <- norms > 0
  out[ok, ] <- C[ok, , drop = FALSE] / norms[ok]
  unname(out)
}

.one_run <- function(X, k, g, max_iter, tol) {
  C <- .plusplus(X, k, g)
  history <- numeric(0)
  labels <- max.col(tcrossprod(X, C), ties.method = "first")
  for (it in seq_len(max_iter)) {
    C <- .update_centres(X, labels, k, C)
    sims <- tcrossprod(X, C)
    labels <- max.col(sims, ties.method = "first")
    obj <- sum(1 - sims[cbind(seq_len(nrow(X)), labels)])
    history <- c(history, obj)
    nh <- length(history)
    if (nh > 1 && history[nh - 1] - obj <= tol * max(1, abs(history[nh - 1]))) break
  }
  list(labels = labels, centroids = C, objective = history[length(history)], history = history)
}

#' Spherical k-means
#'
#' Spherical k-means (Dhillon and Modha 2001) assigns each unit vector to the centre with
#' the largest cosine, \eqn{k(i) = \arg\max_k \hat{\mathbf{x}}_i^{\top}\mathbf{c}_k}, and
#' updates each centre to the normalised sum of its members. The objective
#' \eqn{J = \sum_i (1 - \hat{\mathbf{x}}_i^{\top}\mathbf{c}_{k(i)})} never increases over the
#' iterations. Centres are seeded by k-means++ (Arthur and Vassilvitskii 2007) on the
#' squared chordal distance. The best of `n_init` runs (lowest \eqn{J}) is returned.
#'
#' The random draws come from [np_rng()], so for the same `X`, `k` and `seed` the labels
#' equal those of a NumPy implementation (shifted to start at 1). An emptied cluster keeps its previous
#' centre.
#'
#' @param X Numeric matrix of unit embeddings without non-finite values.
#' @param k Number of clusters.
#' @param seed Seed of the NumPy-compatible generator.
#' @param n_init Number of seeded runs.
#' @param max_iter Maximum number of iterations per run.
#' @param tol Relative decrease of \eqn{J} below which a run stops.
#' @return A list with `labels` (1-based), `centroids` (unit rows), `objective` and
#'   `history` (\eqn{J} after every iteration of the chosen run).
#' @examples
#' X <- normalise_rows(rbind(matrix(stats::rnorm(60, 3), ncol = 3),
#'                           matrix(stats::rnorm(60, -3), ncol = 3)))
#' table(spherical_kmeans(X, 2)$labels)
#' @export
spherical_kmeans <- function(X, k, seed = 42, n_init = 4, max_iter = 100, tol = 1e-6) {
  X <- .cluster_rows(X)
  k <- as.integer(k)
  if (k < 1 || k > nrow(X)) {
    stop(sprintf("k must be between 1 and the number of samples (%d).", nrow(X)), call. = FALSE)
  }
  g <- np_rng(seed)
  best <- NULL
  for (r in seq_len(max(1L, as.integer(n_init)))) {
    res <- .one_run(X, k, g, max_iter, tol)
    if (is.null(best) || res$objective < best$objective - 1e-12) best <- res
  }
  best
}

#' Assign embeddings to the nearest centroid
#'
#' @param X Numeric matrix of unit embeddings.
#' @param centroids Matrix of unit centroids, one per row.
#' @return Integer vector of 1-based labels; `NA` for rows with a non-finite value.
#' @examples
#' assign_clusters(rbind(c(1, 0), c(0, 1), c(NA, 1)), rbind(c(1, 0), c(0, 1)))
#' @export
assign_clusters <- function(X, centroids) {
  X <- .as_rows(X)
  ok <- .finite_rows(X)
  out <- rep(NA_integer_, nrow(X))
  if (any(ok)) out[ok] <- max.col(tcrossprod(X[ok, , drop = FALSE], .as_rows(centroids)),
                                  ties.method = "first")
  out
}

#' Cluster validity indices on unit embeddings
#'
#' \describe{
#'   \item{`silhouette_cosine()`}{the mean silhouette (Rousseeuw 1987)
#'     \eqn{s_i = (b_i - a_i) / \max(a_i, b_i)} with the cosine distance
#'     \eqn{d = 1 - \hat{\mathbf{x}}^{\top}\hat{\mathbf{y}}}; singletons score 0.}
#'   \item{`calinski_harabasz()`}{\eqn{\mathrm{CH} = \frac{B/(k-1)}{W/(n-k)}} (Calinski and
#'     Harabasz 1974) on the chordal (Euclidean) distance.}
#'   \item{`davies_bouldin()`}{\eqn{\mathrm{DB} = \frac{1}{k}\sum_c \max_{c' \ne c}
#'     \frac{S_c + S_{c'}}{\lVert \boldsymbol{\mu}_c - \boldsymbol{\mu}_{c'} \rVert}}
#'     (Davies and Bouldin 1979) on the chordal distance.}
#' }
#'
#' @param X Numeric matrix of unit embeddings without non-finite values.
#' @param labels Cluster label per row.
#' @return A single number; `NaN` with fewer than two clusters.
#' @examples
#' X <- rbind(c(1, 0), c(1, 0), c(-1, 0), c(-1, 0))
#' silhouette_cosine(X, c(1, 1, 2, 2))
#' davies_bouldin(X, c(1, 1, 2, 2))
#' @name cluster_indices
NULL

#' @rdname cluster_indices
#' @export
silhouette_cosine <- function(X, labels) {
  X <- .cluster_rows(X)
  ks <- sort(unique(labels))
  if (length(ks) < 2) return(NaN)
  D <- 1 - .clip(tcrossprod(X), -1, 1)
  n <- nrow(X)
  own <- match(labels, ks)
  M <- matrix(0, length(ks), n)
  M[cbind(own, seq_len(n))] <- 1
  sums <- D %*% t(M)
  counts <- tabulate(own, nbins = length(ks))
  own_n <- counts[own]
  a <- ifelse(own_n > 1, sums[cbind(seq_len(n), own)] / pmax(own_n - 1, 1), 0)
  mean_other <- sweep(sums, 2, counts, "/")
  mean_other[cbind(seq_len(n), own)] <- Inf
  b <- apply(mean_other, 1, min)
  s <- ifelse(own_n > 1, (b - a) / pmax(pmax(a, b), 1e-300), 0)
  mean(s)
}

#' @rdname cluster_indices
#' @export
calinski_harabasz <- function(X, labels) {
  X <- .cluster_rows(X)
  ks <- sort(unique(labels))
  n <- nrow(X)
  k <- length(ks)
  if (k < 2 || n <= k) return(NaN)
  mu <- colMeans(X)
  B <- 0
  W <- 0
  for (c in ks) {
    m <- X[labels == c, , drop = FALSE]
    mc <- colMeans(m)
    B <- B + nrow(m) * sum((mc - mu)^2)
    W <- W + sum(sweep(m, 2, mc)^2)
  }
  if (W > 0) (B / (k - 1)) / (W / (n - k)) else Inf
}

#' @rdname cluster_indices
#' @export
davies_bouldin <- function(X, labels) {
  X <- .cluster_rows(X)
  ks <- sort(unique(labels))
  k <- length(ks)
  if (k < 2) return(NaN)
  cents <- t(vapply(ks, function(c) colMeans(X[labels == c, , drop = FALSE]), numeric(ncol(X))))
  S <- vapply(seq_len(k), function(j) {
    m <- sweep(X[labels == ks[j], , drop = FALSE], 2, cents[j, ])
    mean(sqrt(rowSums(m * m)))
  }, numeric(1))
  M <- as.matrix(stats::dist(cents))
  R <- outer(S, S, "+") / M
  diag(R) <- -Inf
  R[!is.finite(R) & R != -Inf] <- Inf
  mean(apply(R, 1, max))
}

#' Choose the number of clusters
#'
#' Fits [spherical_kmeans()] for every \eqn{k} from `k_min` to `k_max` and reports the
#' cosine silhouette (on a seeded subsample of at most `n_silhouette` rows), the
#' Calinski-Harabasz and Davies-Bouldin indices and the objective. The chosen \eqn{k} has the
#' largest silhouette (rounded to six decimals), ties going to the smaller \eqn{k}.
#'
#' @inheritParams spherical_kmeans
#' @param k_min,k_max Range of \eqn{k}; `k_max` is capped at `nrow(X) - 1`.
#' @param n_silhouette Size of the silhouette subsample.
#' @return A list with `k`, `silhouette`, `ch`, `db`, `objective` (one value per \eqn{k})
#'   and `chosen_k`.
#' @examples
#' X <- normalise_rows(rbind(matrix(stats::rnorm(60, 3), ncol = 3),
#'                           matrix(stats::rnorm(60, -3), ncol = 3)))
#' select_k(X, 2, 4, n_init = 1)$chosen_k
#' @export
select_k <- function(X, k_min = 2, k_max = 15, seed = 42, n_silhouette = 4000, n_init = 4) {
  X <- .cluster_rows(X)
  g <- np_rng(seed)
  sub <- sort(g$choice_noreplace(nrow(X), min(n_silhouette, nrow(X)))) + 1
  k_hi <- min(as.integer(k_max), nrow(X) - 1L)
  ks <- integer(0)
  sil <- ch <- db <- obj <- numeric(0)
  if (k_hi >= k_min) {
    for (k in seq(as.integer(k_min), k_hi)) {
      fit <- spherical_kmeans(X, k, seed = seed, n_init = n_init)
      ks <- c(ks, k)
      obj <- c(obj, fit$objective)
      sil <- c(sil, silhouette_cosine(X[sub, , drop = FALSE], fit$labels[sub]))
      ch <- c(ch, calinski_harabasz(X, fit$labels))
      db <- c(db, davies_bouldin(X, fit$labels))
    }
  }
  s <- ifelse(is.finite(sil), round(sil, 6), -Inf)
  chosen <- if (length(ks)) ks[which.max(s)] else NA_integer_
  list(k = ks, silhouette = sil, ch = ch, db = db, objective = obj, chosen_k = chosen)
}

#' Cluster summary table
#'
#' @param labels Integer cluster label per pixel (1-based; `NA` for unlabelled pixels).
#' @param centroids Matrix of unit centroids.
#' @param coherence Coherence of each cluster, for example from [mean_resultant()].
#' @param pixel_area_m2 Area of one pixel in square metres.
#' @return A data frame with one row per cluster: `cluster`, `pixels`, `share`, `area_ha`,
#'   `coherence`, `nearest` (the most similar other cluster) and `nearest_cos`.
#' @examples
#' cluster_profiles(c(1, 1, 2, NA), rbind(c(1, 0), c(0, 1)), c(0.9, 0.8), 100)
#' @export
cluster_profiles <- function(labels, centroids, coherence, pixel_area_m2) {
  centroids <- .as_rows(centroids)
  k <- nrow(centroids)
  lab <- labels[!is.na(labels) & labels >= 1]
  counts <- tabulate(lab, nbins = k)
  total <- sum(counts)
  S <- .clip(tcrossprod(centroids), -1, 1)
  diag(S) <- -Inf
  nn <- if (k > 1) max.col(S, ties.method = "first") else rep(NA_integer_, k)
  data.frame(cluster = seq_len(k), pixels = counts,
             share = if (total > 0) counts / total else rep(NA_real_, k),
             area_ha = counts * pixel_area_m2 / 1e4, coherence = as.numeric(coherence),
             nearest = nn,
             nearest_cos = if (k > 1) S[cbind(seq_len(k), nn)] else rep(NA_real_, k))
}
