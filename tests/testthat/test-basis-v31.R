testthat::test_that("compact current basis reproduces legacy projection and reconstruction", {
  dim3 <- c(7L,6L,5L); mask <- array(TRUE,dim3)
  legacy <- rbfunc(dim3,3,mask=mask)
  compact <- rbfunc(dim3,3,mask=mask,basis="current",storage="compact")
  X <- matrix(seq_len(2*prod(dim3))/100,nrow=2)
  testthat::expect_equal(basisprod(X,legacy),basisprod(X,compact),tolerance=1e-12)
  q <- seq_along(legacy)/10
  testthat::expect_equal(rec(q,dim3,legacy,mask),rec(q,dim3,compact,mask),tolerance=1e-12)
})

testthat::test_that("wendland compact basis is local and reconstructable", {
  B <- rbfunc(c(8L,7L,6L),3,basis="wendland_c2",storage="compact")
  testthat::expect_s3_class(B,"mand_basis")
  testthat::expect_true(all(B$value >= 0 & B$value <= 1))
  img <- rec(rep(1,B$nbasis),B$imagedim,B)
  testthat::expect_equal(dim(img),B$imagedim)
})

testthat::test_that("linear B-spline weights form a partition of unity", {
  B <- rbfunc(c(6L,5L,4L),3,basis="bspline_linear",storage="compact")
  row_sum <- numeric(B$nvoxel)
  for (j in seq_len(B$nbasis)) {
    from <- B$pointer[j]; to <- B$pointer[j+1L]-1L
    if (from <= to) row_sum[B$voxel[from:to]] <- row_sum[B$voxel[from:to]] + B$value[from:to]
  }
  testthat::expect_equal(row_sum,rep(1,B$nvoxel),tolerance=1e-12)
})
