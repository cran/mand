# Optimized direct constructors for mand 3.1 basis backends.
# Loaded after zzz-basis-v31.R to replace prototype constructors.

.mand_basis_compact_direct <- function(voxel, value, counts, imagedim,
                                       mask_index, centers, basis,
                                       seppix, support, storage = "compact") {
  stopifnot(length(voxel) == length(value), sum(counts) == length(voxel))
  out <- structure(list(
    voxel = as.integer(voxel),
    value = as.numeric(value),
    pointer = as.integer(c(1L, 1L + cumsum(as.integer(counts)))),
    nbasis = as.integer(length(counts)),
    nvoxel = as.integer(length(mask_index)),
    imagedim = as.integer(imagedim),
    mask_index = as.integer(mask_index),
    centers = centers,
    basis = basis,
    storage = storage,
    seppix = seppix,
    support = support,
    format_version = 2L
  ), class = c("mand_basis_compact", "mand_basis"))
  if (identical(storage, "operator")) out$operator_materialized <- TRUE
  out
}

.mand_basis_mask_map <- function(imagedim, mask = NULL, brainpos = NULL) {
  nfull <- prod(imagedim)
  keep <- if (!is.null(mask)) {
    as.logical(mask)
  } else if (!is.null(brainpos)) {
    as.logical(brainpos)
  } else {
    rep.int(TRUE, nfull)
  }
  if (length(keep) != nfull) stop("mask or brainpos has incompatible dimensions.")
  map <- integer(nfull)
  map[keep] <- seq_len(sum(keep))
  list(keep = keep, map = map, mask_index = which(keep))
}

.mand_local_full_index <- function(center, radius, imagedim) {
  ranges <- lapply(seq_along(imagedim), function(ax) {
    seq.int(max(1L, ceiling(center[ax] - radius)),
            min(imagedim[ax], floor(center[ax] + radius)))
  })
  grid <- as.matrix(expand.grid(ranges))
  mult <- c(1, cumprod(imagedim)[seq_len(length(imagedim) - 1L)])
  full <- as.integer(1 + (grid - 1) %*% mult)
  list(grid = grid, full = full)
}

.mand_radial_entries <- function(center, radius, support, basis,
                                 imagedim, mask_map) {
  local <- .mand_local_full_index(center, radius, imagedim)
  pos <- mask_map$map[local$full]
  keep <- pos > 0L
  if (!any(keep)) return(list(voxel = integer(), value = numeric()))
  grid <- local$grid[keep, , drop = FALSE]
  pos <- pos[keep]
  delta <- sweep(grid, 2L, center, "-")
  r <- sqrt(rowSums(delta * delta))
  val <- .mand_basis_kernel(r, support, basis)
  nz <- which(val != 0)
  list(voxel = as.integer(pos[nz]), value = as.numeric(val[nz]))
}

.mand_radial_basis <- function(imagedim, seppix, mask, brainpos,
                               basis, storage) {
  d <- length(imagedim)
  support <- sqrt(sum(rep(seppix, d)^2))
  radius <- if (identical(basis, "current")) 2 * support else support
  centers0 <- as.matrix(expand.grid(lapply(imagedim, function(n) seq(1, n, by = seppix))))
  mm <- .mand_basis_mask_map(imagedim, mask, brainpos)
  center_full <- as.integer(1 + (centers0 - 1) %*%
    c(1, cumprod(imagedim)[seq_len(d - 1L)]))
  centers <- centers0[mm$map[center_full] > 0L, , drop = FALSE]

  entries <- lapply(seq_len(nrow(centers)), function(j) {
    .mand_radial_entries(centers[j, ], radius, support, basis,
                         imagedim, mm)
  })
  counts <- vapply(entries, function(x) length(x$voxel), integer(1L))
  voxel <- unlist(lapply(entries, `[[`, "voxel"), use.names = FALSE)
  value <- unlist(lapply(entries, `[[`, "value"), use.names = FALSE)
  compact <- .mand_basis_compact_direct(
    voxel, value, counts, imagedim, mm$mask_index, centers,
    basis, seppix, support, storage
  )
  if (storage %in% c("compact", "operator")) return(compact)
  if (storage == "legacy") return(.mand_compact_to_legacy(compact))
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("storage='sparse' requires package 'Matrix'.")
  M <- Matrix::sparseMatrix(
    i = compact$voxel,
    j = rep.int(seq_len(compact$nbasis), counts),
    x = compact$value,
    dims = c(compact$nvoxel, compact$nbasis)
  )
  attr(M, "mand_basis_meta") <- compact[c(
    "imagedim", "mask_index", "centers", "basis", "seppix", "support"
  )]
  M
}

.mand_axis_linear_weights <- function(x, grid) {
  hi <- which(grid >= x)[1L]
  lo <- max(1L, hi - 1L)
  if (lo == hi || grid[lo] == grid[hi])
    return(list(index = as.integer(lo), weight = 1))
  wh <- (x - grid[lo]) / (grid[hi] - grid[lo])
  list(index = as.integer(c(lo, hi)), weight = c(1 - wh, wh))
}

.mand_bspline_linear <- function(imagedim, seppix, mask, brainpos, storage) {
  if (length(imagedim) != 3L)
    stop("basis='bspline_linear' currently requires a three-dimensional image.")
  grids <- lapply(imagedim, function(n) unique(c(seq(1, n, by = seppix), n)))
  centers <- as.matrix(expand.grid(grids))
  nk <- vapply(grids, length, integer(1L))
  mm <- .mand_basis_mask_map(imagedim, mask, brainpos)
  coords <- arrayInd(mm$mask_index, .dim = imagedim)
  max_nnz <- 8L * nrow(coords)
  voxel <- integer(max_nnz)
  value <- numeric(max_nnz)
  bid <- integer(max_nnz)
  cursor <- 0L

  for (row in seq_len(nrow(coords))) {
    wx <- .mand_axis_linear_weights(coords[row, 1L], grids[[1L]])
    wy <- .mand_axis_linear_weights(coords[row, 2L], grids[[2L]])
    wz <- .mand_axis_linear_weights(coords[row, 3L], grids[[3L]])
    for (iz in seq_along(wz$index))
      for (iy in seq_along(wy$index))
        for (ix in seq_along(wx$index)) {
          w <- wx$weight[ix] * wy$weight[iy] * wz$weight[iz]
          if (w == 0) next
          cursor <- cursor + 1L
          voxel[cursor] <- row
          value[cursor] <- w
          bid[cursor] <- 1L + (wx$index[ix] - 1L) +
            (wy$index[iy] - 1L) * nk[1L] +
            (wz$index[iz] - 1L) * nk[1L] * nk[2L]
        }
  }
  if (cursor == 0L) stop("No nonzero B-spline weights were generated.")
  keep <- seq_len(cursor)
  voxel <- voxel[keep]; value <- value[keep]; bid <- bid[keep]
  ord <- order(bid, voxel)
  voxel <- voxel[ord]; value <- value[ord]; bid <- bid[ord]
  counts <- tabulate(bid, nbins = nrow(centers))
  compact <- .mand_basis_compact_direct(
    voxel, value, counts, imagedim, mm$mask_index, centers,
    "bspline_linear", seppix, seppix, storage
  )
  if (storage %in% c("compact", "operator")) return(compact)
  if (storage == "legacy") return(.mand_compact_to_legacy(compact))
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("storage='sparse' requires package 'Matrix'.")
  M <- Matrix::sparseMatrix(
    i = compact$voxel,
    j = rep.int(seq_len(compact$nbasis), counts),
    x = compact$value,
    dims = c(compact$nvoxel, compact$nbasis)
  )
  attr(M, "mand_basis_meta") <- compact[c(
    "imagedim", "mask_index", "centers", "basis", "seppix", "support"
  )]
  M
}
