test_that("the method registry numbers equations 1 to 21 once each", {
  m <- aef_methods()
  expect_identical(sort(m$number), 1:21)
  # a spacing command glued to a symbol ("\quadS") is an undefined control sequence in KaTeX
  expect_false(any(grepl("\\\\q?quad[A-Za-z]", m$latex)))
  expect_true(all(nzchar(m$reference)))
})

test_that("embedding_matrix de-quantises raw values and keeps nodata", {
  q <- matrix(c(10L, -20L, 30L, -128L, 5L, 5L), nrow = 2, byrow = TRUE)
  E <- embedding_matrix(q)
  expect_equal(E[1, ], to_unit(q)$x[1, ])
  expect_true(all(is.nan(E[2, ])))
  expect_equal(embedding_matrix(matrix(c(0.6, 0.8), 1), raw = FALSE), matrix(c(0.6, 0.8), 1))
})

test_that("terra rasters round-trip", {
  skip_if_not_installed("terra")
  r <- terra::rast(nrows = 2, ncols = 3, nlyrs = 4, vals = rep(c(10, -20, 30, 5, -128, 7), 4))
  E <- embedding_matrix(r)
  expect_identical(dim(E), c(6L, 4L))
  expect_true(all(is.nan(E[5, ])))
  s <- to_raster(similarity_score(E, E[1, , drop = FALSE]), r, "score")
  expect_identical(names(s), "score")
  expect_equal(as.vector(terra::values(s))[1], 1)
})

test_that("the registry flags eq. 14 as not implemented", {
  m <- aef_methods()
  expect_type(m$implemented, "logical")
  expect_identical(m$number[!m$implemented], 14L)
})

test_that("embedding_matrix: raw detection and the explicit override", {
  r01 <- matrix(c(0, 1, 1, 0, 1, 1), 2, byrow = TRUE)
  expect_equal(embedding_matrix(r01), normalise_rows(r01))
  expect_equal(embedding_matrix(r01, raw = TRUE), to_unit(matrix(as.integer(r01), 2))$x)
})
