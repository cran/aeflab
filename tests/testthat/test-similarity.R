test_that("similarity scores equal the reference in all three modes", {
  X <- fx("sim_X")
  y <- fxv("sim_y")
  pos <- X[y == 0, , drop = FALSE][1:5, ]
  neg <- X[y == 1, , drop = FALSE][1:4, ]
  expect_equal(prototype_vector(pos), fxv("sim_prototype"), tolerance = 1e-6)
  expect_equal(similarity_score(X, pos, mode = "mean"), fxv("sim_mean"), tolerance = 1e-6)
  expect_equal(similarity_score(X, pos, mode = "max"), fxv("sim_max"), tolerance = 1e-6)
  expect_equal(similarity_score(X, pos, neg, mode = "contrast"), fxv("sim_contrast"),
               tolerance = 1e-6)
})

test_that("an example scores 1 in max mode and a nodata row stays NaN", {
  set.seed(4)
  pos <- normalise_rows(matrix(stats::rnorm(256), 4))
  s <- similarity_score(rbind(pos, rep(NaN, 64)), pos, mode = "max")
  expect_equal(s[1:4], rep(1, 4))
  expect_true(is.nan(s[5]))
  expect_equal(sqrt(sum(prototype_vector(pos)^2)), 1)
  expect_error(similarity_score(pos, pos, mode = "contrast"), "negative")
  expect_error(prototype_vector(rbind(c(1, 0), c(-1, 0))), "cancel")
})
