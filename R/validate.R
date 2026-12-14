#' Spatial block and random cross-validation folds
#'
#' `block_folds()` lays square blocks of side `block_size` over the samples, anchored at the
#' minimum of the sample extent so that the folds do not change under translation, and puts
#' all samples of a block in one fold (Roberts et al. 2017). Blocks are shuffled with the
#' seed, stably sorted by sample count (largest first) and each goes to the fold holding the
#' fewest samples so far (Valavi et al. 2019). `random_folds()` deals a seeded permutation
#' round-robin into `n_folds` folds.
#'
#' `block_folds()` stops when all samples fall in one block (a `block_size` larger than the extent
#' of the samples), since nothing could be held out, and warns when fewer blocks than
#' `n_folds` hold samples, since some folds are then empty.
#'
#' Both draw from [np_rng()] seeded with `c(seed, 1)` (blocks) or `c(seed, 0)` (random), so the
#' folds equal the 0-based fold ids of a NumPy implementation plus one.
#'
#' @param xy Two-column matrix of projected coordinates.
#' @param block_size Block side in the units of `xy`.
#' @param n Number of samples.
#' @param n_folds Number of folds.
#' @param seed Seed.
#' @return `block_ids()`: integer block id per sample (blocks numbered in row-major order of
#'   their grid cell, from 1). `block_folds()`, `random_folds()`: integer fold id per sample,
#'   from 1 to `n_folds`.
#' @examples
#' xy <- cbind(stats::runif(50, 0, 3000), stats::runif(50, 0, 3000))
#' table(block_folds(xy, 1000, 4))
#' table(random_folds(50, 5))
#' @export
block_folds <- function(xy, block_size, n_folds = 5, seed = 42) {
  bid <- block_ids(xy, block_size)
  nb <- if (length(bid)) max(bid) else 0L
  # One block leaves nothing to hold out; fewer blocks than folds leave folds empty.
  if (nb == 1L && n_folds > 1) {
    stop("All samples fall in one block, so no fold can be held out; ",
         "the block size exceeds the extent of the samples.", call. = FALSE)
  }
  if (nb > 1L && nb < n_folds) {
    warning(sprintf(paste0("Only %d blocks hold samples for %d folds, so %d fold(s) are empty; ",
                           "use a smaller block size or fewer folds."), nb, n_folds, n_folds - nb),
            call. = FALSE)
  }
  counts <- tabulate(bid, nbins = nb)
  g <- np_rng(c(seed, 1))
  ord <- g$permutation(nb) + 1
  ord <- ord[order(-counts[ord], method = "radix")]
  load <- numeric(n_folds)
  fold_of_block <- integer(nb)
  for (b in ord) {
    f <- which.min(load)
    fold_of_block[b] <- f
    load[f] <- load[f] + counts[b]
  }
  fold_of_block[bid]
}

#' @rdname block_folds
#' @export
block_ids <- function(xy, block_size) {
  xy <- .as_rows(xy)
  if (!(is.numeric(block_size) && length(block_size) == 1 && block_size > 0)) {
    stop("The block size must be positive.", call. = FALSE)
  }
  ij <- floor(sweep(xy, 2, apply(xy, 2, min)) / block_size)
  key <- do.call(order, c(as.data.frame(ij), method = "radix"))
  u <- !duplicated(ij[key, , drop = FALSE])
  id <- integer(nrow(ij))
  id[key] <- cumsum(u)
  id
}

#' @rdname block_folds
#' @export
random_folds <- function(n, n_folds = 5, seed = 42) {
  g <- np_rng(c(seed, 0))
  fold <- integer(n)
  fold[g$permutation(n) + 1] <- (seq_len(n) - 1L) %% as.integer(n_folds) + 1L
  fold
}

#' Confusion matrix and accuracy measures
#'
#' Rows of the confusion matrix are the reference classes, columns the predicted classes.
#' Besides overall, user's and producer's accuracy and the F1 score, the quantity and
#' allocation disagreement of Pontius and Millones (2011) are reported:
#' \eqn{Q = \tfrac{1}{2}\sum_g |p_{+g} - p_{g+}|} and
#' \eqn{A = \tfrac{1}{2}\sum_g 2\min(p_{g+} - p_{gg}, p_{+g} - p_{gg})}, with
#' \eqn{Q + A = 1 - \mathrm{OA}}.
#'
#' @param y_true Reference class per sample.
#' @param y_pred Predicted class per sample (`NA` for no prediction).
#' @param classes The classes, in the order of the matrix.
#' @return A list with `confusion`, `oa`, `quantity`, `allocation`, `users`, `producers`,
#'   `f1` (named vectors, `NA` where undefined) and `macro_f1`.
#' @examples
#' yt <- c(rep(0, 50), rep(1, 30), rep(2, 20))
#' yp <- yt
#' yp[1:10] <- 1
#' confusion_metrics(yt, yp, 0:2)$oa
#' @export
confusion_metrics <- function(y_true, y_pred, classes) {
  k <- length(classes)
  ti <- match(y_true, classes)
  pi <- match(y_pred, classes)
  keep <- !is.na(ti) & !is.na(pi)
  C <- matrix(0L, k, k, dimnames = list(reference = as.character(classes),
                                         predicted = as.character(classes)))
  if (any(keep)) {
    tab <- table(factor(ti[keep], levels = seq_len(k)), factor(pi[keep], levels = seq_len(k)))
    C[] <- as.integer(tab)
  }
  n <- sum(C)
  P <- if (n > 0) C / n else C * 1
  ref <- rowSums(P)
  mapped <- colSums(P)
  dg <- diag(P)
  oa <- if (n > 0) sum(dg) else NaN
  q <- 0.5 * sum(abs(mapped - ref))
  a <- 0.5 * sum(2 * pmin(ref - dg, mapped - dg))
  ua <- ifelse(colSums(C) > 0, diag(C) / colSums(C), NA_real_)
  pa <- ifelse(rowSums(C) > 0, diag(C) / rowSums(C), NA_real_)
  f1 <- ifelse(!is.na(ua) & !is.na(pa) & (ua + pa) > 0, 2 * ua * pa / (ua + pa),
               ifelse(!is.na(ua) | !is.na(pa), 0, NA_real_))
  names(ua) <- names(pa) <- names(f1) <- as.character(classes)
  list(confusion = C, oa = oa, quantity = q, allocation = a, users = ua, producers = pa,
       f1 = f1, macro_f1 = if (any(!is.na(f1))) mean(f1, na.rm = TRUE) else NaN)
}

#' Cross-validated accuracy of an embedding classifier
#'
#' Fits [fit_classifier()] once per fold on the other folds, predicts the held-out samples
#' and pools the out-of-fold predictions into [confusion_metrics()]. With
#' [block_folds()] this is spatial block cross-validation; the optimism gap
#' \eqn{\Delta_{\mathrm{opt}} = \mathrm{OA}_{\mathrm{random}} - \mathrm{OA}_{\mathrm{blocks}}}
#' compares it with [random_folds()].
#'
#' @param X Numeric matrix of embeddings.
#' @param y Class label per row; a factor is used through its labels (`as.character()`).
#' @param folds Fold id per row.
#' @param method,... Classifier and its settings, passed to [fit_classifier()].
#' @return The list of [confusion_metrics()] plus `fold_oa` (accuracy per fold) and `y_pred`.
#' @examples
#' X <- normalise_rows(matrix(stats::rnorm(240), ncol = 4))
#' y <- rep(1:3, 20)
#' cross_validate(X, y, random_folds(60, 5), "prototype")$oa
#' @export
cross_validate <- function(X, y, folds, method = c("knn", "prototype", "logistic"), ...) {
  method <- match.arg(method)
  X <- .as_rows(X)
  if (is.factor(y)) y <- as.character(y)
  classes <- .sorted_classes(y)
  pred <- rep(NA, length(y))
  storage.mode(pred) <- storage.mode(y)
  fold_oa <- numeric(0)
  for (f in sort(unique(folds))) {
    test <- folds == f
    train <- !test
    if (!any(train) || !any(test)) next
    model <- fit_classifier(X[train, , drop = FALSE], y[train], method = method, ...)
    pf <- predict(model, X[test, , drop = FALSE], type = "class")
    pred[test] <- pf
    fold_oa <- c(fold_oa, mean(!is.na(pf) & pf == y[test]))
  }
  res <- confusion_metrics(y, pred, classes)
  res$fold_oa <- fold_oa
  res$y_pred <- pred
  res
}
