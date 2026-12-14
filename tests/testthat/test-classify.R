test_that("classifier probabilities equal the reference", {
  X <- fx("cls_X")
  y <- fxv("cls_y")
  Xt <- fx("cls_Xt")
  for (kind in c("knn", "prototype", "logistic")) {
    fit <- fit_classifier(X, y, kind, k = 5)
    expect_equal(predict(fit, Xt, type = "prob"), fx(paste0("cls_P_", kind)), tolerance = 1e-6,
                 ignore_attr = TRUE, label = kind)
  }
  lg <- fit_classifier(X, y, "logistic")
  expect_identical(lg$n_iter, as.integer(fxv("cls_logistic_iter")))
  expect_equal(lg$W, fx("cls_logistic_W"), tolerance = 1e-8)
  wm <- winner_margin(predict(fit_classifier(X, y, "knn", k = 5), Xt, type = "prob"))
  g <- fx("cls_margin")
  expect_identical(wm$winner, as.integer(g[1, ]) + 1L)
  expect_equal(wm$top, g[2, ], tolerance = 1e-6)
  expect_equal(wm$margin, g[3, ], tolerance = 1e-6)
})

test_that("probabilities sum to 1 and a nodata row stays NaN", {
  set.seed(0)
  X <- normalise_rows(matrix(stats::rnorm(60 * 64), 60))
  y <- (0:59) %% 3
  for (kind in c("knn", "prototype", "logistic")) {
    P <- predict(fit_classifier(X, y, kind, k = 5), rbind(X, NaN), type = "prob")
    expect_equal(unname(rowSums(P[1:60, ])), rep(1, 60))
    expect_true(all(is.nan(P[61, ])))
  }
  expect_identical(predict(fit_classifier(X, y, "knn"), rbind(X[1, ], NaN))[2], NA_real_)
})

test_that("the logistic fit reaches the penalised optimum", {
  set.seed(7)
  Xo <- matrix(stats::rnorm(1500), 300)
  yo <- as.integer(Xo[, 1] + stats::rnorm(300) > 0) + as.integer(Xo[, 2] > 0.5)
  lam <- 1e-2
  m <- fit_classifier(Xo, yo, "logistic", lambda = lam, max_iter = 20000, tol = 1e-12)
  Xa <- cbind(Xo, 1)
  P <- predict(m, Xo, type = "prob")
  Y <- diag(3)[yo + 1, ]
  G <- crossprod(Xa, P - Y) / 300 + lam * c(rep(1, 5), 0) * m$W
  expect_lt(max(abs(G)), 1e-6)
})

test_that("class labels keep their type", {
  set.seed(8)
  X <- normalise_rows(matrix(stats::rnorm(90 * 8), 90))
  y <- rep(c("water", "forest", "urban"), 30)
  fit <- fit_classifier(X, y, "prototype")
  expect_identical(fit$classes, c("forest", "urban", "water"))
  expect_type(predict(fit, X), "character")
})
