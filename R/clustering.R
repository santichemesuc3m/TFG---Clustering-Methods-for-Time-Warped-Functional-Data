# Clustering wrappers for Pipeline A (depth feature space) and Pipeline B (raw curves).

# --- Pipeline A: feature-space methods ----------------------------------------

# HDBSCAN with nearest-neighbour reassignment for noise points.
# min_pts defaults to max(5, floor(0.08 * n)).
cluster_hdbscan <- function(Z, min_pts = NULL) {
  Z <- as.matrix(Z)
  n <- nrow(Z)
  if (is.null(min_pts)) min_pts <- max(5L, floor(n * 0.08))

  res    <- dbscan::hdbscan(Z, minPts = min_pts)
  labels <- as.integer(res$cluster)
  n_noise <- sum(labels == 0L)

  # Reassign noise points to the nearest non-noise cluster centroid.
  noise_idx     <- which(labels == 0L)
  non_noise_idx <- which(labels > 0L)
  if (length(noise_idx) > 0L && length(non_noise_idx) > 0L) {
    for (i in noise_idx) {
      diffs      <- sweep(Z[non_noise_idx, , drop = FALSE], 2, Z[i, ], "-")
      labels[i]  <- labels[non_noise_idx[which.min(rowSums(diffs^2))]]
    }
  }
  if (all(labels == 0L)) labels <- rep(1L, n)

  list(labels     = labels,
       K          = length(unique(labels)),
       noise_n    = n_noise,
       noise_prop = n_noise / n,
       min_pts    = as.integer(min_pts))
}

# Ward hierarchical clustering with silhouette-based K selection.
cluster_ward_hclust <- function(Z, K_max = 6L) {
  Z    <- as.matrix(Z)
  dmat <- dist(Z)
  hc   <- hclust(dmat, method = "ward.D2")
  K_max <- min(as.integer(K_max), nrow(Z) - 1L)
  Ks   <- 2L:K_max

  sil <- sapply(Ks, function(k) {
    mean(cluster::silhouette(cutree(hc, k), dmat)[, "sil_width"])
  })

  K_best <- Ks[which.max(sil)]
  list(labels = as.integer(cutree(hc, K_best)), K = K_best)
}

# k-means with silhouette-based K selection.
cluster_kmeans <- function(Z, K_max = 6L, nstart = 50L) {
  Z    <- as.matrix(Z)
  dmat <- dist(Z)
  K_max <- min(as.integer(K_max), nrow(Z) - 1L)
  Ks   <- 2L:K_max

  sil   <- rep(NA_real_, length(Ks))
  labls <- vector("list", length(Ks))
  n_unique <- nrow(unique(as.data.frame(Z)))

  for (ii in seq_along(Ks)) {
    k  <- Ks[ii]
    if (n_unique < k) next
    km <- tryCatch(kmeans(Z, centers = k, nstart = nstart), error = function(e) NULL)
    if (is.null(km) || length(unique(km$cluster)) < 2L) next
    s  <- tryCatch(cluster::silhouette(as.integer(km$cluster), dmat), error = function(e) NULL)
    if (is.null(s)) next
    labls[[ii]] <- as.integer(km$cluster)
    sil[ii]     <- mean(s[, "sil_width"])
  }

  if (all(is.na(sil))) return(list(labels = rep(1L, nrow(Z)), K = 1L))
  best <- which.max(sil)
  list(labels = labls[[best]], K = Ks[best])
}

# --- Pipeline B: raw-curve methods --------------------------------------------

# Fit B-spline fd object to a curve matrix.
.to_fd <- function(curves, t, nbasis = 25L, norder = 4L) {
  nbasis <- as.integer(min(nbasis, length(t) - 2L))
  norder <- as.integer(min(norder, nbasis))
  basis  <- fda::create.bspline.basis(range(t), nbasis = nbasis, norder = norder)
  fda::smooth.basis(t, t(as.matrix(curves)), basis)$fd
}

.extract_labels <- function(obj) {
  for (nm in c("labels", "cluster", "cls", "class")) {
    if (!is.null(obj[[nm]])) return(as.integer(factor(obj[[nm]])))
  }
  stop("Cannot extract cluster labels from returned object.")
}

# Elastic k-means alignment (fdasrvf), oracle K.
cluster_fdasrvf_kmeans_align <- function(curves, t, K) {
  res  <- fdasrvf::kmeans_align(t(as.matrix(curves)), time = t, K = as.integer(K),
                                alignment = TRUE, parallel = FALSE, showplot = FALSE)
  labs <- .extract_labels(res)
  list(labels = labs, K = length(unique(labs)))
}

# Model-based functional clustering (funFEM), automatic K via BIC.
cluster_funFEM <- function(curves, t, K_range = 2L:6L, nbasis = 25L, norder = 4L) {
  fd  <- .to_fd(curves, t, nbasis = nbasis, norder = norder)
  res <- funFEM::funFEM(fd, K = as.integer(K_range), model = "AkjBk", crit = "bic",
                        init = "kmeans", maxit = 50L, disp = FALSE, graph = FALSE)
  labs <- .extract_labels(res)
  list(labels = labs, K = length(unique(labs)))
}
