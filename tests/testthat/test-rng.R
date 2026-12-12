# Reference draws recorded from numpy 2.4 (numpy.random.default_rng).
test_that("raw PCG64 output equals NumPy for seed 42", {
  # numpy: default_rng(42).bit_generator.random_raw() = 14276969152011380360
  #      = 3324115917 * 2^32 + 383329928
  expect_identical(np_rng(42)$next_uint64(), c(383329928, 3324115917))
})

test_that("doubles equal numpy default_rng(42).random(3)", {
  expect_identical(np_rng(42)$random(3),
                   c(0.7739560485559633, 0.4388784397520523, 0.8585979199113825))
})

test_that("a seed above 2^32 is split into words like NumPy", {
  expect_identical(np_rng(2^40 + 5)$random(), 0.004739459374490829)
})

test_that("permutation, bounded integers and weighted choice equal NumPy", {
  expect_identical(np_rng(c(42, 1))$permutation(10), c(0, 8, 7, 4, 3, 1, 2, 9, 6, 5))
  expect_identical(np_rng(7)$integers(13, 8), c(12, 8, 8, 11, 7, 10, 10, 2))
  g <- np_rng(7)
  expect_identical(vapply(1:8, function(i) g$choice_p(c(.1, .2, .3, .2, .2)), numeric(1)),
                   c(3, 4, 3, 1, 2, 4, 0, 4))
})

test_that("sampling without replacement follows NumPy (Floyd and tail shuffle)", {
  g <- np_rng(3)
  expect_identical(g$choice_noreplace(50, 10), c(36, 27, 40, 7, 33, 3, 1, 8, 4, 10))
  expect_identical(g$random(), 0.39122819049566204)
  g <- np_rng(3)
  expect_identical(g$choice_noreplace(10001, 300)[1:5], c(2184, 2702, 3296, 3551, 2716))
  expect_identical(g$random(), 0.536316451063914)
  g <- np_rng(3)
  expect_identical(sort(g$choice_noreplace(4500, 4000))[1:5], c(0, 1, 2, 3, 4))
  expect_identical(g$random(), 0.9947214303541855)
})

test_that("invalid seeds are rejected", {
  expect_error(np_rng(-1), "non-negative")
  expect_error(np_rng(1.5), "whole")
})
