# Golden values written by data-raw/make_golden.py from the reference NumPy implementation.
fx <- function(name) {
  m <- as.matrix(utils::read.table(testthat::test_path("fixtures", paste0(name, ".txt"))))
  dimnames(m) <- NULL
  m
}

fxv <- function(name) as.vector(fx(name))
