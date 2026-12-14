test_that("thresholds equal the NumPy reference values", {
  v <- fxv("thr_values")
  g <- fxv("thr_out")
  expect_equal(otsu_threshold(v), g[1], tolerance = 1e-12)
  expect_equal(otsu_threshold(v, bins = 64), g[2], tolerance = 1e-12)
  expect_equal(mad_threshold(v, 3), g[3], tolerance = 1e-12)
  expect_equal(mad_threshold(v, 2), g[4], tolerance = 1e-12)
  expect_equal(percentile_threshold(v, 1), g[5], tolerance = 1e-12)
  expect_equal(percentile_threshold(v, 12.5), g[6], tolerance = 1e-12)
})

test_that("Otsu resolves a plateau to the middle of the gap", {
  expect_equal(otsu_threshold(c(rep(0, 50), rep(1, 50))), fxv("thr_gap"), tolerance = 1e-12)
  expect_equal(otsu_threshold(c(rep(0, 50), rep(1, 50))), 0.5, tolerance = 1e-12)
})

test_that("threshold hand values of smoke_analytics.py", {
  set.seed(1)
  v <- c(stats::rnorm(5000, 0.2, 0.05), stats::rnorm(5000, 0.8, 0.05))
  t <- otsu_threshold(v)
  expect_true(t >= 0.45 && t <= 0.55)
  expect_identical(otsu_threshold(c(v, rep(NaN, 10))), t)
  expect_true(is.nan(otsu_threshold(rep(1, 10))))
  expect_equal(mad_threshold(c(1, 2, 3, 4, 100), 3), 3 + 3 * 1.4826, tolerance = 1e-15)
  expect_equal(percentile_threshold(0:100, 10), 90)
  expect_true(is.nan(mad_threshold(numeric(0))))
})
