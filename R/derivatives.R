# Finite-difference derivatives and geometric curvature for functional data.
# Curves are stored as n x m matrices (rows = observations, columns = grid points).

first_deriv <- function(X, t) {
  X <- as.matrix(X)
  n <- nrow(X)
  m <- ncol(X)
  D <- matrix(0, n, m)
  for (i in seq_len(n)) {
    for (j in seq_len(m - 1)) {
      D[i, j] <- (X[i, j + 1] - X[i, j]) / (t[j + 1] - t[j])
    }
    D[i, m] <- D[i, m - 1]
  }
  D
}

second_deriv <- function(X, t) {
  X  <- as.matrix(X)
  n  <- nrow(X)
  m  <- ncol(X)
  D2 <- matrix(0, n, m)
  dt <- t[2] - t[1]
  for (i in seq_len(n)) {
    for (j in 2:(m - 1)) {
      D2[i, j] <- (X[i, j + 1] - 2 * X[i, j] + X[i, j - 1]) / dt^2
    }
    D2[i, 1] <- D2[i, 2]
    D2[i, m] <- D2[i, m - 1]
  }
  D2
}

# Geometric curvature: |X''(t)| / (1 + X'(t)^2)^(3/2)
curvature <- function(X, t) {
  D1 <- first_deriv(X, t)
  D2 <- second_deriv(X, t)
  abs(D2) / (1 + D1^2)^(3/2)
}
