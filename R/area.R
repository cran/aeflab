.largest_remainder <- function(shares, n) {
  raw <- shares * n
  base <- floor(raw)
  rest <- n - sum(base)
  if (rest > 0) {
    ord <- order(-(raw - base), method = "radix")
    base[ord[seq_len(rest)]] <- base[ord[seq_len(rest)]] + 1
  }
  base
}

#' Sample size for a target precision of overall accuracy
#'
#' The total size of a stratified random sample (Olofsson et al. 2014, eq. 13; Cochran
#' 1977): \eqn{n = \left(\sum_i W_i S_i / S(\hat{O})\right)^2} with
#' \eqn{S_i = \sqrt{U_i (1 - U_i)}}, rounded up.
#'
#' @param weights Mapped area share \eqn{W_i} of each class (normalised here).
#' @param users Conjectured user's accuracy \eqn{U_i} of each class (one value applies to
#'   all).
#' @param target_se Standard error wanted for the overall accuracy.
#' @return An integer.
#' @examples
#' sample_size(c(0.1, 0.3, 0.6), c(0.7, 0.8, 0.9), 0.01)
#' @export
sample_size <- function(weights, users, target_se) {
  W <- as.numeric(weights)
  if (length(W) == 0 || !all(is.finite(W)) || any(W < 0) || sum(W) <= 0) {
    stop("The mapped area shares must be non-negative with a positive sum.", call. = FALSE)
  }
  W <- W / sum(W)
  U <- rep_len(as.numeric(users), length(W))
  if (!all(U > 0 & U < 1)) {
    stop("Conjectured user's accuracies must lie strictly between 0 and 1.", call. = FALSE)
  }
  if (!(is.finite(target_se) && target_se > 0)) {
    stop("The target standard error must be positive.", call. = FALSE)
  }
  n <- (sum(W * sqrt(U * (1 - U))) / target_se)^2
  as.integer(ceiling(n - 1e-9))
}

#' Stratified sample allocation
#'
#' Every class gets at least `min_per_class` samples; the rest is shared in proportion to
#' mapped area, repeating until no proportional share falls below the floor. When
#' `n_total` cannot give every class its floor the sample is split equally. Shares are
#' rounded by the largest remainder, so the allocation sums to `n_total`.
#'
#' @param map_areas Named numeric vector of mapped area per class.
#' @param n_total Total sample size.
#' @param min_per_class Floor per class.
#' @return A named integer vector.
#' @examples
#' allocate_sample(c(x = 1, y = 2, z = 97), 300, 50)
#' @export
allocate_sample <- function(map_areas, n_total, min_per_class = 50) {
  keys <- names(map_areas)
  a <- pmax(0, as.numeric(map_areas))
  k <- length(a)
  n_total <- as.integer(n_total)
  if (k == 0) return(stats::setNames(integer(0), character(0)))
  if (n_total < min_per_class * k || sum(a) <= 0) {
    return(stats::setNames(as.integer(.largest_remainder(rep(1 / k, k), n_total)), keys))
  }
  floored <- rep(FALSE, k)
  repeat {
    free <- !floored
    n_free <- n_total - min_per_class * sum(floored)
    share <- ifelse(free, a, 0)
    share <- if (sum(share) > 0) share / sum(share) else free / max(1, sum(free))
    alloc <- .largest_remainder(share, n_free)
    newly <- free & alloc < min_per_class
    if (!any(newly)) break
    floored <- floored | newly
  }
  alloc[floored] <- min_per_class
  stats::setNames(as.integer(alloc), keys)
}

#' Design-based accuracy and area estimation
#'
#' The stratified estimator of Olofsson et al. (2014) with map classes as strata. With
#' sample counts \eqn{n_{ij}} (rows: map class, columns: reference class), mapped area shares
#' \eqn{W_i} and total area \eqn{A}:
#' \deqn{\hat{p}_{ij} = W_i \frac{n_{ij}}{n_{i\cdot}}, \qquad \hat{A}_j = A \sum_i \hat{p}_{ij},}
#' \deqn{S(\hat{p}_{\cdot j}) = \sqrt{\sum_i W_i^2 \frac{\frac{n_{ij}}{n_{i\cdot}}\left(1 - \frac{n_{ij}}{n_{i\cdot}}\right)}{n_{i\cdot} - 1}},}
#' with 95 per cent intervals \eqn{\pm 1.96\,S} (times \eqn{A} for areas). Overall, user's
#' and producer's accuracies and their intervals follow eqs. 1 to 7 of the paper.
#'
#' Every map class needs reference samples. A class with mapped area but no samples drops
#' out of the estimates (the areas then sum to less than the mapped total) and a class with a
#' single sample contributes no variance, so its intervals are too narrow; both give a
#' warning.
#'
#' @param counts Square matrix of sample counts, rows map class, columns reference class.
#' @param map_areas Mapped area of each class (any unit).
#' @param classes Class names.
#' @return An object of class `aef_area`: a list with `classes`, `area`, `area_ci95`,
#'   `proportion`, `se`, `oa`, `oa_ci95`, `users`, `producers`, `users_ci95`,
#'   `producers_ci95`, `p` and `map_area`.
#' @examples
#' r <- area_estimate(matrix(c(45, 5, 5, 45), 2, byrow = TRUE), c(200, 800), c("a", "b"))
#' r$area
#' r$area_ci95
#' @export
area_estimate <- function(counts, map_areas, classes = seq_len(nrow(counts))) {
  n <- as.matrix(counts) * 1
  N <- as.numeric(map_areas)
  k <- nrow(n)
  if (ncol(n) != k || length(N) != k) {
    stop("The count matrix must be k x k and the map areas length k.", call. = FALSE)
  }
  A <- sum(N)
  W <- N / A
  ni <- rowSums(n)
  # Unsampled strata drop out of every estimate; singletons have no variance term.
  empty <- ni <= 0 & N > 0
  if (any(empty)) {
    warning("Map class(es) ", paste(classes[empty], collapse = ", "), " have mapped area but no ",
            "reference samples; their area is left out of the estimates and their user's ",
            "accuracy is NaN.", call. = FALSE)
  }
  single <- ni == 1
  if (any(single)) {
    warning("Map class(es) ", paste(classes[single], collapse = ", "), " have a single ",
            "reference sample and no variance term, so the intervals are too narrow.",
            call. = FALSE)
  }
  f <- n / ifelse(ni > 0, ni, 1)
  f[ni <= 0, ] <- 0
  p <- W * f
  pj <- colSums(p)
  pi <- rowSums(p)
  dfree <- ifelse(ni > 1, ni - 1, NaN)
  var_pj <- colSums(W^2 * f * (1 - f) / dfree, na.rm = TRUE)
  se <- sqrt(var_pj)
  U <- ifelse(pi > 0, diag(p) / pi, NaN)
  P <- ifelse(pj > 0, diag(p) / pj, NaN)
  oa <- sum(diag(p))
  v_oa <- sum(W^2 * U * (1 - U) / dfree, na.rm = TRUE)
  v_u <- U * (1 - U) / dfree
  Nj_hat <- colSums(N * f)
  v_p <- rep(NaN, k)
  for (j in seq_len(k)) {
    if (Nj_hat[j] <= 0 || !is.finite(dfree[j])) next
    t1 <- N[j]^2 * (1 - P[j])^2 * U[j] * (1 - U[j]) / dfree[j]
    others <- setdiff(which(is.finite(dfree)), j)
    t2 <- P[j]^2 * sum(N[others]^2 * f[others, j] * (1 - f[others, j]) / dfree[others])
    v_p[j] <- (t1 + t2) / Nj_hat[j]^2
  }
  z <- 1.96
  structure(list(classes = classes, area = A * pj, area_ci95 = z * A * se, proportion = pj,
                 se = se, oa = oa, oa_ci95 = z * sqrt(v_oa), users = U, producers = P,
                 users_ci95 = z * sqrt(v_u), producers_ci95 = z * sqrt(v_p), p = unname(p),
                 map_area = N), class = "aef_area")
}

#' @export
print.aef_area <- function(x, ...) {
  tab <- data.frame(class = x$classes, area = x$area, ci95 = x$area_ci95, users = x$users,
                    producers = x$producers)
  cat("Design-based area estimate (Olofsson et al. 2014); OA =", format(x$oa, digits = 4),
      "+/-", format(x$oa_ci95, digits = 3), "\n")
  print(tab, row.names = FALSE, digits = 4)
  invisible(x)
}
