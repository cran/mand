# mand 3.1 basis backends
# This file is intended to load after public-api-legacy.R.

.mand_basis_kernel <- function(r, support, basis) {
  u <- r / support
  if (basis == "current") {
    h <- support
    return(ifelse(r <= h,
      (h^3 + 3*h^2*(h-r) + 3*h*(h-r)^2 - 3*(h-r)^3)/(4*h^2),
      ifelse(r <= 2*h, (2*h-r)^3/(4*h^2), 0)))
  }
  if (basis == "wendland_c2") {
    return(ifelse(u < 1, (1-u)^4 * (4*u+1), 0))
  }
  stop("Unsupported radial basis: ", basis)
}

.mand_basis_compact <- function(voxel, value, basis_index, nbasis,
                                imagedim, mask_index, centers,
                                basis, seppix, support) {
  ord <- order(basis_index, voxel)
  basis_index <- as.integer(basis_index[ord])
  voxel <- as.integer(voxel[ord])
  value <- as.numeric(value[ord])
  counts <- tabulate(basis_index, nbins = nbasis)
  structure(list(
    voxel = voxel,
    value = value,
    pointer = as.integer(c(1L, 1L + cumsum(counts))),
    nbasis = as.integer(nbasis),
    nvoxel = as.integer(length(mask_index)),
    imagedim = as.integer(imagedim),
    mask_index = as.integer(mask_index),
    centers = centers,
    basis = basis,
    storage = "compact",
    seppix = seppix,
    support = support,
    format_version = 1L
  ), class = c("mand_basis_compact", "mand_basis"))
}

.mand_legacy_to_compact <- function(B, imagedim, mask_index, centers,
                                    basis, seppix, support) {
  counts <- lengths(B)
  counts <- counts %/% 2L
  basis_index <- rep.int(seq_along(B), counts)
  voxel <- unlist(lapply(B, function(x) as.integer(x[,1L])), use.names = FALSE)
  value <- unlist(lapply(B, function(x) as.numeric(x[,2L])), use.names = FALSE)
  .mand_basis_compact(voxel, value, basis_index, length(B), imagedim,
                      mask_index, centers, basis, seppix, support)
}

.mand_compact_to_legacy <- function(B) {
  lapply(seq_len(B$nbasis), function(j) {
    from <- B$pointer[j]; to <- B$pointer[j+1L]-1L
    if (from > to) return(matrix(numeric(), ncol = 2L))
    cbind(B$voxel[from:to], B$value[from:to])
  })
}

.mand_radial_basis <- function(imagedim, seppix, mask, brainpos,
                               basis, storage) {
  d <- length(imagedim)
  current <- identical(basis, "current")
  support <- sqrt(sum(rep(seppix, d)^2))
  radius <- if (current) 2 * support else support
  k0 <- as.matrix(expand.grid(lapply(imagedim, function(n) seq(1, n, by=seppix))))
  v0 <- as.matrix(expand.grid(lapply(imagedim, seq_len)))
  keep_v <- if (!is.null(mask)) mask[v0] != 0 else if (!is.null(brainpos)) brainpos[v0] else rep(TRUE,nrow(v0))
  keep_k <- if (!is.null(mask)) mask[k0] != 0 else if (!is.null(brainpos)) brainpos[k0] else rep(TRUE,nrow(k0))
  v <- v0[keep_v,,drop=FALSE]; k <- k0[keep_k,,drop=FALSE]
  mask_index <- which(array(keep_v, dim=imagedim))
  vc <- apply(v,1L,paste,collapse="_")
  h2 <- ceiling(radius)
  B <- lapply(seq_len(nrow(k)), function(ki) {
    center <- k[ki,]
    local <- as.matrix(expand.grid(lapply(seq_along(center), function(ax)
      max(1,center[ax]-h2):min(imagedim[ax],center[ax]+h2))))
    if (!is.null(mask)) local <- local[mask[local] != 0,,drop=FALSE]
    if (!is.null(brainpos)) local <- local[brainpos[local],,drop=FALSE]
    if (!nrow(local)) return(matrix(numeric(),ncol=2L))
    val <- apply(local,1L,function(x) .mand_basis_kernel(sqrt(sum((x-center)^2)), support, basis))
    nz <- which(val != 0)
    if (!length(nz)) return(matrix(numeric(),ncol=2L))
    pos <- match(apply(local[nz,,drop=FALSE],1L,paste,collapse="_"),vc)
    cbind(as.integer(pos), as.numeric(val[nz]))
  })
  if (storage == "legacy") return(B)
  compact <- .mand_legacy_to_compact(B, imagedim, mask_index, k, basis, seppix, support)
  if (storage == "compact" || storage == "operator") {
    compact$storage <- storage
    compact$operator_materialized <- identical(storage, "operator")
    return(compact)
  }
  if (storage == "sparse") {
    if (!requireNamespace("Matrix", quietly=TRUE)) stop("storage='sparse' requires package 'Matrix'.")
    j <- rep.int(seq_len(compact$nbasis), diff(compact$pointer))
    M <- Matrix::sparseMatrix(i=compact$voxel, j=j, x=compact$value,
                              dims=c(compact$nvoxel,compact$nbasis))
    attr(M,"mand_basis_meta") <- compact[c("imagedim","mask_index","centers","basis","seppix","support")]
    return(M)
  }
}

.mand_bspline_linear <- function(imagedim, seppix, mask, brainpos, storage) {
  grids <- lapply(imagedim, function(n) unique(c(seq(1,n,by=seppix),n)))
  centers <- as.matrix(expand.grid(grids))
  dims_k <- vapply(grids,length,integer(1L))
  v0 <- as.matrix(expand.grid(lapply(imagedim,seq_len)))
  keep <- if (!is.null(mask)) mask[v0] != 0 else if (!is.null(brainpos)) brainpos[v0] else rep(TRUE,nrow(v0))
  v <- v0[keep,,drop=FALSE]; mask_index <- which(array(keep,dim=imagedim))
  vox <- integer(); val <- numeric(); bid <- integer()
  for (row in seq_len(nrow(v))) {
    opts <- lapply(seq_along(imagedim), function(ax) {
      g <- grids[[ax]]; x <- v[row,ax]
      hi <- which(g >= x)[1L]; lo <- max(1L,hi-1L)
      if (g[hi] == g[lo]) list(index=lo,weight=1) else {
        w_hi <- (x-g[lo])/(g[hi]-g[lo])
        list(index=c(lo,hi),weight=c(1-w_hi,w_hi))
      }
    })
    cmb <- expand.grid(lapply(opts, `[[`, "index"))
    wc <- expand.grid(lapply(opts, `[[`, "weight"))
    w <- apply(wc,1L,prod)
    b <- as.integer(1L + (cmb[[1L]]-1L) + (cmb[[2L]]-1L)*dims_k[1L] +
                    (cmb[[3L]]-1L)*dims_k[1L]*dims_k[2L])
    nz <- w != 0
    vox <- c(vox,rep.int(row,sum(nz))); val <- c(val,w[nz]); bid <- c(bid,b[nz])
  }
  compact <- .mand_basis_compact(vox,val,bid,nrow(centers),imagedim,mask_index,
                                  centers,"bspline_linear",seppix,seppix)
  if (storage %in% c("compact","operator")) {
    compact$storage <- storage
    compact$operator_materialized <- identical(storage, "operator")
    return(compact)
  }
  if (storage == "legacy") return(.mand_compact_to_legacy(compact))
  if (!requireNamespace("Matrix",quietly=TRUE)) stop("storage='sparse' requires package 'Matrix'.")
  M <- Matrix::sparseMatrix(i=compact$voxel,j=rep.int(seq_len(compact$nbasis),diff(compact$pointer)),
                            x=compact$value,dims=c(compact$nvoxel,compact$nbasis))
  attr(M,"mand_basis_meta") <- compact[c("imagedim","mask_index","centers","basis","seppix","support")]
  M
}

# rbfunc() keeps the five legacy formal arguments and adds ... for 3.1 controls.
rbfunc <- function(imagedim, seppix, hispec=FALSE, mask=NULL, brainpos=NULL, ...) {
  dots <- list(...)
  basis <- match.arg(dots$basis %||% "current", c("current","wendland_c2","bspline_linear"))
  storage <- match.arg(dots$storage %||% "legacy", c("legacy","compact","sparse","operator"))
  if (isTRUE(hispec) && (basis != "current" || storage != "legacy"))
    stop("hispec=TRUE is available only for basis='current', storage='legacy'.")
  if (isTRUE(hispec)) {
    h <- sqrt(sum(rep(seppix,length(imagedim))^2)); g <- function(r) .mand_basis_kernel(r,h,"current")
    k0 <- as.matrix(expand.grid(lapply(imagedim,function(x) seq(1,x,by=seppix))))
    v0 <- as.matrix(expand.grid(lapply(imagedim,seq_len)))
    v <- if (!is.null(mask)) v0[mask[v0]!=0,,drop=FALSE] else if (!is.null(brainpos)) v0[brainpos[v0],,drop=FALSE] else v0
    k <- if (!is.null(mask)) k0[mask[k0]!=0,,drop=FALSE] else if (!is.null(brainpos)) k0[brainpos[k0],,drop=FALSE] else k0
    return(apply(k,1L,function(y) apply(v,1L,function(x) g(sqrt(sum((x-y)^2))))))
  }
  if (basis == "bspline_linear") return(.mand_bspline_linear(imagedim,seppix,mask,brainpos,storage))
  .mand_radial_basis(imagedim,seppix,mask,brainpos,basis,storage)
}

`%||%` <- function(x,y) if (is.null(x)) y else x

.mand_basis_reconstruct <- function(B,Q) {
  if (is.vector(Q)) Q <- matrix(Q,ncol=1L)
  out <- matrix(0,nrow=B$nvoxel,ncol=ncol(Q))
  active <- which(rowSums(abs(Q)) != 0)
  for (j in active) {
    from <- B$pointer[j]; to <- B$pointer[j+1L]-1L
    if (from <= to) {
      idx <- B$voxel[from:to]; value <- B$value[from:to]
      out[idx,] <- out[idx,,drop=FALSE] + tcrossprod(value,Q[j,])
    }
  }
  out
}

basisprod <- function(A,B) {
  if (inherits(B,"mand_basis_compact")) {
    if (is.vector(A)) A <- matrix(A,nrow=1L)
    out <- matrix(0,nrow=nrow(A),ncol=B$nbasis)
    for (j in seq_len(B$nbasis)) {
      from <- B$pointer[j]; to <- B$pointer[j+1L]-1L
      if (from <= to) out[,j] <- A[,B$voxel[from:to],drop=FALSE] %*% B$value[from:to]
    }
    return(out)
  }
  if (inherits(B,"sparseMatrix")) return(A %*% B)
  if (inherits(B,"list")) return(do.call(cbind,lapply(B,function(b2) A[,b2[,1]] %*% b2[,2])))
  if (inherits(A,"list")) return(do.call(cbind,lapply(A,function(b2) B[,b2[,1]] %*% b2[,2])))
  stop("Either A or B should be output of rbfunc")
}

rec <- function(Q,imagedim,B=NULL,mask=NULL) {
  if (inherits(B,"mand_basis_compact")) {
    vals <- .mand_basis_reconstruct(B,c(Q))[,1L]
    out <- array(0,B$imagedim); out[B$mask_index] <- vals; return(out)
  }
  if (inherits(B,"sparseMatrix")) {
    vals <- as.numeric(B %*% c(Q)); meta <- attr(B,"mand_basis_meta")
    out <- array(0,meta$imagedim); out[meta$mask_index] <- vals; return(out)
  }
  Q <- c(Q)
  if (!is.null(B)) {
    outstat0 <- numeric(if (is.null(mask)) prod(imagedim) else sum(mask))
    active <- which(Q != 0)
    for (b in active) outstat0[B[[b]][,1L]] <- outstat0[B[[b]][,1L]] + B[[b]][,2L]*Q[b]
  } else outstat0 <- Q
  out <- array(0,imagedim); if (!is.null(mask)) out[mask] <- outstat0 else out[] <- outstat0; out
}

multirec <- function(object,imagedim,B=NULL,mask=NULL,midx=1,comps=NULL,
                     XY=c("X","Y","XY")[1],signflip=FALSE) {
  if (is.null(comps)) comps <- seq_len(object$comp[1])
  Q <- object[[paste0("wb",XY)]][[midx]][,comps,drop=FALSE]
  if (signflip) Q <- -Q
  if (inherits(B,"mand_basis_compact")) {
    vals <- .mand_basis_reconstruct(B,Q)
    imgs <- lapply(seq_len(ncol(vals)),function(j) {z<-array(0,B$imagedim);z[B$mask_index]<-vals[,j];z})
  } else {
    imgs <- lapply(seq_along(comps),function(j) rec(Q[,j],imagedim,B,mask))
  }
  list(outstat=imgs,comps=comps)
}
