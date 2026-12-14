# Reference draws recorded from numpy 2.4 (numpy.random.default_rng). Doubles are written as
# hex literals: they parse to the same bits on every platform (decimal literals can be
# off by one ulp where R has no long double, e.g. macOS arm64).
test_that("raw PCG64 output equals NumPy for seed 42", {
  # numpy: default_rng(42).bit_generator.random_raw() = 14276969152011380360
  #      = 3324115917 * 2^32 + 383329928
  expect_identical(np_rng(42)$next_uint64(), c(383329928, 3324115917))
})

test_that("doubles equal numpy default_rng(42).random(3)", {
  expect_identical(np_rng(42)$random(3),
                   c(0x1.8c43f79a2db24p-1, 0x1.c16959869e47ep-2, 0x1.b79a2584ddb42p-1))
})

test_that("a seed above 2^32 is split into words like NumPy", {
  expect_identical(np_rng(2^40 + 5)$random(), 0x1.369aef039fe8p-8)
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
  expect_identical(g$random(), 0x1.909e1f6dcefa4p-2)
  g <- np_rng(3)
  expect_identical(g$choice_noreplace(10001, 300)[1:5], c(2184, 2702, 3296, 3551, 2716))
  expect_identical(g$random(), 0x1.129811e340a9cp-1)
  g <- np_rng(3)
  expect_identical(sort(g$choice_noreplace(4500, 4000))[1:5], c(0, 1, 2, 3, 4))
  expect_identical(g$random(), 0x1.fd4c209800cd9p-1)
})

test_that("invalid seeds are rejected", {
  expect_error(np_rng(-1), "non-negative")
  expect_error(np_rng(1.5), "whole")
})
