.softmax_rows <- function(Z) {
  Z <- Z - apply(Z, 1, max)
  E <- exp(Z)
  E / rowSums(E)
}

.sorted_classes <- function(y) sort(unique(y), method = "radix")

#' Classifiers for unit embeddings
#'
#' Fits one of three dependency-free classifiers to labelled embeddings:
#' \describe{
#'   \item{`"knn"`}{k nearest neighbours by cosine (Cover and Hart 1967); votes are weighted
#'     by \eqn{w_i = \max(\hat{\mathbf{x}}^{\top}\hat{\mathbf{x}}_i, 10^{-6})} and
#'     \eqn{k} is capped at the smallest class count.}
#'   \item{`"prototype"`}{nearest class prototype with probabilities
#'     \eqn{\mathrm{softmax}(\hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}_c / \tau)}, \eqn{\tau = 0.05}.}
#'   \item{`"logistic"`}{multinomial logistic regression with an intercept and an L2
#'     penalty \eqn{\lambda} on the weights, fitted from zero by full-batch Nesterov
#'     accelerated gradient with step \eqn{1/L},
#'     \eqn{L = \tfrac{1}{2}\lambda_{\max}(\tilde{\mathbf{X}}^{\top}\tilde{\mathbf{X}})/n + \lambda}
#'     (Bishop 2006, sect. 4.3.4), until the weight change falls below `tol`.}
#' }
#' Training rows with a non-finite value are dropped.
#'
#' @param X Numeric matrix of training embeddings (scaled to unit length for `"knn"` and
#'   `"prototype"`).
#' @param y Class label per row; a factor is used through its labels (`as.character()`).
#' @param method One of `"knn"`, `"prototype"`, `"logistic"`.
#' @param k Number of neighbours for `"knn"`.
#' @param tau Softmax temperature for `"prototype"`.
#' @param lambda L2 penalty for `"logistic"`.
#' @param max_iter,tol Iteration limit and stopping tolerance for `"logistic"`.
#' @return An object of class `aef_classifier`; use [predict.aef_classifier()].
#' @examples
#' X <- normalise_rows(matrix(stats::rnorm(120), ncol = 4))
#' y <- rep(c("a", "b", "c"), 10)
#' fit <- fit_classifier(X, y, "prototype")
#' head(predict(fit, X, type = "prob"))
#' @export
fit_classifier <- function(X, y, method = c("knn", "prototype", "logistic"), k = 5, tau = 0.05,
                           lambda = 1e-3, max_iter = 500, tol = 1e-6) {
  method <- match.arg(method)
  A <- .as_rows(X)
  ok <- .finite_rows(A)
  if (is.factor(y)) y <- as.character(y)
  y <- y[ok]
  A <- A[ok, , drop = FALSE]
  classes <- .sorted_classes(y)
  yi <- match(y, classes)
  obj <- list(method = method, classes = classes)
  if (method == "knn") {
    obj$X <- normalise_rows(A)
    obj$y <- yi
    obj$k <- max(1L, min(as.integer(k), min(tabulate(yi, length(classes)))))
  } else if (method == "prototype") {
    P <- rowsum(normalise_rows(A), factor(yi, levels = seq_along(classes)), reorder = TRUE)
    obj$prototypes <- unname(normalise_rows(P))
    obj$tau <- tau
  } else {
    Xa <- cbind(A, 1)
    n <- nrow(Xa)
    d <- ncol(Xa)
    K <- length(classes)
    Y <- matrix(0, n, K)
    Y[cbind(seq_len(n), yi)] <- 1
    L <- 0.5 * max(eigen(crossprod(Xa) / n, symmetric = TRUE, only.values = TRUE)$values) + lambda
    step <- 1 / L
    reg <- c(rep(1, d - 1), 0)
    W <- matrix(0, d, K)
    V <- W
    t0 <- 1
    n_iter <- 0L
    for (it in seq_len(max_iter)) {
      G <- crossprod(Xa, .softmax_rows(Xa %*% V) - Y) / n + lambda * reg * V
      W_new <- V - step * G
      t_new <- 0.5 * (1 + sqrt(1 + 4 * t0 * t0))
      V <- W_new + ((t0 - 1) / t_new) * (W_new - W)
      delta <- sqrt(sum((W_new - W)^2))
      W <- W_new
      t0 <- t_new
      n_iter <- it
      if (delta < tol) break
    }
    obj$W <- W
    obj$n_iter <- n_iter
    obj$lambda <- lambda
  }
  structure(obj, class = "aef_classifier")
}

.knn_proba <- function(object, A) {
  nc <- length(object$classes)
  S <- tcrossprod(A, object$X)
  k <- min(object$k, ncol(S))
  out <- matrix(0, nrow(A), nc)
  for (i in seq_len(nrow(S))) {
    nb <- order(-S[i, ], method = "radix")[seq_len(k)]
    w <- pmax(S[i, nb], 1e-6)
    v <- vapply(seq_len(nc), function(c) sum(w[object$y[nb] == c]), numeric(1))
    out[i, ] <- v / sum(v)
  }
  out
}

#' Predict with an embedding classifier
#'
#' @param object An `aef_classifier` from [fit_classifier()].
#' @param newdata Numeric matrix of embeddings.
#' @param type `"prob"` for class probabilities (rows sum to 1, columns named by class) or
#'   `"class"` for the most probable class.
#' @param ... Not used.
#' @return A probability matrix or a vector of classes; rows of `newdata` with a non-finite
#'   value give `NaN` probabilities and an `NA` class.
#' @examples
#' X <- normalise_rows(matrix(stats::rnorm(120), ncol = 4))
#' fit <- fit_classifier(X, rep(1:3, 10), "knn", k = 3)
#' predict(fit, X[1:3, ])
#' @export
predict.aef_classifier <- function(object, newdata, type = c("class", "prob"), ...) {
  type <- match.arg(type)
  A <- .as_rows(newdata)
  ok <- .finite_rows(A)
  nc <- length(object$classes)
  P <- matrix(NaN, nrow(A), nc, dimnames = list(NULL, as.character(object$classes)))
  Av <- A[ok, , drop = FALSE]
  if (nrow(Av) > 0) {
    P[ok, ] <- switch(object$method,
      knn = .knn_proba(object, Av),
      prototype = .softmax_rows(tcrossprod(Av, object$prototypes) / object$tau),
      logistic = .softmax_rows(cbind(Av, 1) %*% object$W))
  }
  if (type == "prob") return(P)
  idx <- rep(NA_integer_, nrow(A))
  if (any(ok)) idx[ok] <- max.col(P[ok, , drop = FALSE], ties.method = "first")
  object$classes[idx]
}

#' @export
print.aef_classifier <- function(x, ...) {
  cat("Embedding classifier:", x$method, "with", length(x$classes), "classes\n")
  invisible(x)
}

#' Winning class, confidence and margin
#'
#' @param P Probability matrix, one row per pixel.
#' @return A data frame with `winner` (1-based column index), `top` (the largest
#'   probability) and `margin` (top minus second); rows with a non-finite value give `NA`.
#' @examples
#' winner_margin(rbind(c(0.7, 0.2, 0.1), c(0.4, 0.5, 0.1)))
#' @export
winner_margin <- function(P) {
  P <- .as_rows(P)
  ok <- .finite_rows(P)
  win <- rep(NA_integer_, nrow(P))
  top <- marg <- rep(NA_real_, nrow(P))
  if (any(ok)) {
    Q <- P[ok, , drop = FALSE]
    s <- t(apply(Q, 1, sort))
    if (ncol(Q) == 1) s <- t(s)
    win[ok] <- max.col(Q, ties.method = "first")
    top[ok] <- s[, ncol(s)]
    marg[ok] <- s[, ncol(s)] - (if (ncol(Q) > 1) s[, ncol(s) - 1] else 0)
  }
  data.frame(winner = win, top = top, margin = marg)
}
