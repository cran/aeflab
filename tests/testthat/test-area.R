# Hand values of smoke_area.py (Olofsson et al. 2014).
test_that("two-class hand example", {
  r <- area_estimate(matrix(c(45, 5, 5, 45), 2, byrow = TRUE), c(200, 800), c("a", "b"))
  expect_equal(r$p, matrix(c(0.18, 0.08, 0.02, 0.72), 2), tolerance = 1e-12)
  expect_equal(r$area, c(260, 740), tolerance = 1e-12)
  expect_lt(abs(r$se[1] - 0.035341), 1e-6)
  expect_lt(abs(r$area_ci95[1] - 69.27), 0.01)
  expect_equal(r$oa, 0.9)
  expect_equal(r$users[1], 0.9)
  expect_equal(r$producers[1], 0.18 / 0.26)
  expect_equal(r$oa_ci95, 1.96 * sqrt(0.68 * 0.09 / 49))
  expect_equal(r$users_ci95[1], 1.96 * sqrt(0.09 / 49))
  P1 <- 0.18 / 0.26
  U1 <- 0.9
  v <- (200^2 * (1 - P1)^2 * U1 * (1 - U1) / 49 + P1^2 * 800^2 * 0.1 * 0.9 / 49) / 260^2
  expect_equal(r$producers_ci95[1], 1.96 * sqrt(v))
  expect_equal(sum(r$area), 1000)
})

test_that("Olofsson et al. (2014) worked example, section 5", {
  n <- matrix(c(66, 0, 5, 4, 0, 55, 8, 12, 1, 0, 153, 11, 2, 1, 9, 313), 4, byrow = TRUE)
  N <- c(200000, 150000, 3200000, 6450000) * 0.09
  ex <- area_estimate(n, N, c("df", "gf", "f", "nf"))
  expect_lt(abs(ex$area[1] - 21158), 30)
  expect_lt(abs(ex$area_ci95[1] - 6158), 30)
  expect_lt(abs(ex$oa - 0.95), 0.005)
  expect_equal(ex$users[1], 0.88)
})

test_that("allocation and sample size equal the reference", {
  al <- allocate_sample(c(a = 0.05, b = 0.95), 200, 50)
  expect_true(al[["a"]] >= 50 && sum(al) == 200)
  expect_identical(allocate_sample(c(x = 1, y = 2, z = 97), 300, 50), c(x = 50L, y = 50L, z = 200L))
  expect_identical(allocate_sample(c(x = 1, y = 1), 60, 50), c(x = 30L, y = 30L))
  expect_identical(unname(allocate_sample(c(a = 3, b = 11, c = 86), 400, 60)),
                   as.integer(fxv("area_alloc")))
  g <- fxv("area_ss")
  expect_identical(sample_size(c(0.1, 0.3, 0.6), c(0.7, 0.8, 0.9), 0.01), as.integer(g[1]))
  expect_identical(sample_size(c(2, 3, 5), 0.85, 0.015), as.integer(g[2]))
  expect_error(sample_size(c(1, 1), 1, 0.01), "strictly")
  expect_error(sample_size(c(1, 1), 0.8, 0), "positive")
})

test_that("unsampled and single-sample map classes give warnings", {
  n0 <- matrix(c(50, 5, 0, 0, 0, 0, 3, 3, 40), 3, byrow = TRUE)
  expect_warning(r <- area_estimate(n0, c(100, 100, 100), c("a", "b", "c")),
                 "b have mapped area but no reference samples")
  expect_lt(sum(r$area), 300)
  expect_true(is.nan(r$users[2]))
  n1 <- matrix(c(45, 5, 0, 1), 2, byrow = TRUE)
  expect_warning(area_estimate(n1, c(200, 800), c("a", "b")), "b have a single reference sample")
  expect_no_warning(area_estimate(matrix(c(45, 5, 5, 45), 2, byrow = TRUE), c(200, 800)))
  # an unsampled class with no mapped area is harmless
  expect_no_warning(area_estimate(matrix(c(45, 5, 0, 0), 2, byrow = TRUE), c(200, 0)))
})
