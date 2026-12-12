test_that("folds are identical to the plugin family kit (smoke_analytics.py)", {
  # gxy = default_rng(3).uniform(0, 5000, (60, 2)) + [512000, 4251000]
  gxy <- matrix(np_rng(3)$uniform(120, 0, 5000), ncol = 2, byrow = TRUE)
  gxy <- sweep(gxy, 2, c(512000, 4251000), "+")
  kit_blocks <- c(3, 1, 2, 0, 4, 2, 3, 4, 2, 3, 2, 3, 0, 1, 0, 4, 4, 2, 1, 4, 4, 4, 1, 0, 2, 0, 3,
                  2, 2, 4, 0, 1, 0, 0, 0, 4, 4, 2, 3, 1, 2, 1, 4, 2, 4, 3, 1, 1, 0, 0, 3, 3, 3, 1,
                  3, 2, 3, 0, 1, 1)
  kit_random <- c(2, 2, 4, 3, 3, 1, 4, 4, 4, 4, 1, 1, 0, 3, 2, 0, 2, 0, 2, 0, 2, 1, 4, 2, 3, 3, 4,
                  1, 0, 4, 0, 0, 1, 1, 4, 1, 0, 1, 0, 4, 3, 3, 0, 1, 0, 4, 2, 3, 2, 4, 2, 2, 3, 3,
                  1, 1, 0, 2, 3, 3)
  expect_identical(block_folds(gxy, 1000, 5, 42), as.integer(kit_blocks) + 1L)
  expect_identical(random_folds(60, 5, 42), as.integer(kit_random) + 1L)
})

test_that("block ids and folds equal the plugin on a second layout", {
  xy <- fx("val_xy")
  expect_identical(block_ids(xy, 1000), as.integer(fxv("val_blockids")) + 1L)
  expect_identical(block_folds(xy, 1000, 4, 42), as.integer(fxv("val_blockfolds")) + 1L)
  expect_identical(random_folds(75, 4, 9), as.integer(fxv("val_randomfolds")) + 1L)
})

test_that("block folds: one fold per block, deterministic, translation invariant, balanced", {
  set.seed(9)
  xy <- cbind(stats::runif(500, 0, 5000) + 5e5, stats::runif(500, 0, 5000) + 4.25e6)
  f <- block_folds(xy, 1000, 5, 42)
  bid <- block_ids(xy, 1000)
  expect_true(all(tapply(f, bid, function(v) length(unique(v))) == 1))
  expect_identical(block_folds(xy, 1000, 5, 42), f)
  expect_identical(block_folds(sweep(xy, 2, c(1e5, 2e5), "+"), 1000, 5, 42), f)
  loads <- tabulate(f, 5)
  expect_lte(max(loads) - min(loads), max(tabulate(bid)))
  expect_lte(diff(range(tabulate(random_folds(103, 5, 1), 5))), 1)
  expect_error(block_ids(xy, 0), "positive")
})

test_that("Pontius and Millones hand example", {
  yt <- c(rep(0, 50), rep(1, 30), rep(2, 20))
  yp <- yt
  yp[1:10] <- 1
  yp[51:55] <- 2
  yp[81:90] <- 0
  r <- confusion_metrics(yt, yp, 0:2)
  expect_equal(r$oa, 0.75)
  expect_equal(r$quantity + r$allocation, 1 - r$oa)
  expect_equal(r$quantity, 0.05)
  expect_equal(unname(r$users["1"]), 25 / 35)
})

test_that("cross-validation equals the plugin", {
  X <- fx("cls_X")
  y <- fxv("cls_y")
  folds <- block_folds(fx("val_xy"), 1000, 4, 42)
  cv <- cross_validate(X, y, folds, "knn", k = 5)
  g <- fxv("val_cv")
  expect_equal(c(cv$oa, cv$quantity, cv$allocation, cv$macro_f1), g, tolerance = 1e-12)
  expect_equal(unname(cv$confusion), fx("val_cv_conf"), ignore_attr = TRUE)
  expect_equal(cv$fold_oa, fxv("val_cv_foldoa"), tolerance = 1e-12)
})

test_that("block CV is translation invariant on spatially patchy samples", {
  s <- simulate_embeddings(60, 4, d = 16, noise = 3, patches = 2, seed = 11)
  oab <- cross_validate(s$X, s$y, block_folds(s$xy, 500, 5, 42), "knn", k = 5)$oa
  oar <- cross_validate(s$X, s$y, random_folds(nrow(s$X), 5, 42), "knn", k = 5)$oa
  expect_true(oab < 1 && oar < 1)
  expect_identical(cross_validate(s$X, s$y, block_folds(s$xy + 1e5, 500, 5, 42), "knn", k = 5)$oa,
                   oab)
})
