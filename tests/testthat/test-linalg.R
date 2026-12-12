test_that("PCA equals the plugin's NumPy result, signs included", {
  X <- fx("pca_X")
  p <- pca_embeddings(X)
  expect_equal(p$mean, fxv("pca_mean"), tolerance = 1e-12)
  expect_equal(p$components, fx("pca_components"), tolerance = 1e-10)
  expect_equal(p$explained_ratio, fxv("pca_ratio"), tolerance = 1e-12)
  expect_equal(pca_scores(p, X, 3), fx("pca_scores"), tolerance = 1e-10)
  expect_equal(sum(p$explained_ratio), 1)
})

test_that("PCA recovers planted variances and is deterministic", {
  set.seed(2)
  Z <- matrix(stats::rnorm(1200), ncol = 3) %*% diag(c(5, 2, 0.5))
  p <- pca_embeddings(Z)
  expect_identical(which.max(abs(p$components[1, ])), 1L)
  expect_identical(which.max(abs(p$components[2, ])), 2L)
  expect_identical(pca_embeddings(Z)$components, p$components)
  expect_error(pca_embeddings(matrix(1, 1, 3)), "two valid rows")
})

test_that("chordal distance and cosine are tied by 2 - 2c", {
  set.seed(3)
  X <- normalise_rows(matrix(stats::rnorm(50), 10))
  D <- pairwise_chordal(X)
  expect_equal(D, as.matrix(stats::dist(X)), tolerance = 1e-7, ignore_attr = TRUE)
  mc <- max_cosine(X[1:3, ], X)
  expect_identical(mc$index, 1:3)
  expect_equal(mc$cos, rep(1, 3))
})
