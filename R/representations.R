# Depth-based feature representations for functional clustering.
#
# Three representations are implemented:
#   "orig_meimbd"  -- MEI and MBD of the original curves (2 features)
#   "curv_meimbd"  -- MEI and MBD of the curvature curves (2 features)
#   "orig_curv_4d" -- all four depth features concatenated (4 features)
#
# Returns a list with $features (column-standardized) and $features_raw.

.depth_features <- function(X, t) {
  fd  <- roahd::fData(t, as.matrix(X))
  cbind(MEI = roahd::MEI(fd), MBD = roahd::MBD(fd))
}

.standardize <- function(Z) {
  Z  <- as.matrix(Z)
  mu <- colMeans(Z)
  s  <- apply(Z, 2, sd)
  s[!is.finite(s) | s < 1e-12] <- 1
  sweep(sweep(Z, 2, mu, "-"), 2, s, "/")
}

compute_representation <- function(X, t,
                                   type = c("orig_meimbd", "curv_meimbd", "orig_curv_4d")) {
  type <- match.arg(type)
  X    <- as.matrix(X)

  Z_raw <- switch(type,
    orig_meimbd  = .depth_features(X, t),
    curv_meimbd  = .depth_features(curvature(X, t), t),
    orig_curv_4d = cbind(.depth_features(X, t), .depth_features(curvature(X, t), t))
  )

  list(features = .standardize(Z_raw), features_raw = Z_raw)
}
