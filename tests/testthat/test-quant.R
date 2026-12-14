# Bucket readme values, plus golden values from the NumPy reference.
test_that("de-quantisation follows the bucket readme", {
  expect_equal(dequantise(127L), (127 / 127.5)^2, tolerance = 1e-15)
  expect_equal(dequantise(-127L), -(127 / 127.5)^2, tolerance = 1e-15)
  expect_equal(dequantise(64L), (64 / 127.5)^2, tolerance = 1e-15)
  expect_identical(dequantise(0L), 0)
  expect_true(is.nan(dequantise(-128L)))
  gold <- fxv("quant_dequant")
  got <- dequantise(-128:127)
  expect_true(is.nan(got[1]))
  # the reference stores float32, so agreement is to single precision
  expect_equal(got[-1], gold[-1], tolerance = 1e-7)
})

test_that("quantise inverts dequantise for every stored value", {
  expect_identical(quantise(dequantise(-127:127)), -127:127)
  expect_identical(quantise(NaN), -128L)
  expect_identical(quantise(c(2, -2)), c(127L, -127L))
  expect_identical(quantise(fxv("quant_x")), as.integer(fxv("quant_q")))
})

test_that("normalise_rows gives unit rows and NaN for zero rows", {
  set.seed(0)
  U <- normalise_rows(matrix(stats::rnorm(64000), 1000))
  expect_lt(max(abs(sqrt(rowSums(U^2)) - 1)), 1e-12)
  expect_true(all(is.nan(normalise_rows(matrix(0, 1, 64)))))
  expect_equal(normalise_rows(c(3, 4)), c(0.6, 0.8))
})

test_that("quantised unit vectors keep a norm close to 1 and -128 marks nodata", {
  set.seed(1)
  u <- normalise_rows(matrix(stats::rnorm(500 * 64), 500))
  back <- dequantise(quantise(u))
  expect_true(all(abs(sqrt(rowSums(back^2)) - 1) < 0.02))
  raw <- quantise(u)
  raw[4, 6] <- -128L
  vm <- valid_rows(raw)
  expect_false(vm[4])
  expect_identical(sum(vm), 499L)
  tu <- to_unit(raw)
  expect_true(all(is.nan(tu$x[4, ])))
  expect_identical(tu$valid, vm)
})
