testthat::test_that("optimized compact current backend preserves exact legacy behavior", {
  dim3 <- c(10L, 9L, 8L)
  mask <- array(FALSE, dim3); mask[2:9, 2:8, 2:7] <- TRUE
  B0 <- rbfunc(dim3, 4, mask = mask)
  B1 <- rbfunc(dim3, 4, mask = mask, basis = "current", storage = "compact")
  set.seed(17); X <- matrix(rnorm(3 * sum(mask)), nrow = 3); q <- rnorm(length(B0))
  testthat::expect_equal(basisprod(X, B0), basisprod(X, B1), tolerance = 1e-12)
  testthat::expect_equal(rec(q, dim3, B0, mask), rec(q, dim3, B1, mask), tolerance = 1e-12)
  testthat::expect_identical(B1$format_version, 2L)
})

testthat::test_that("optimized B-spline uses at most eight weights per voxel", {
  B <- rbfunc(c(9L, 8L, 7L), 4, basis = "bspline_linear", storage = "compact")
  row_counts <- tabulate(B$voxel, nbins = B$nvoxel)
  testthat::expect_true(all(row_counts >= 1L & row_counts <= 8L))
  row_sum <- numeric(B$nvoxel)
  for (j in seq_len(B$nbasis)) {
    a <- B$pointer[j]; b <- B$pointer[j + 1L] - 1L
    if (a <= b) row_sum[B$voxel[a:b]] <- row_sum[B$voxel[a:b]] + B$value[a:b]
  }
  testthat::expect_equal(row_sum, rep(1, B$nvoxel), tolerance = 1e-12)
})
