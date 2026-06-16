# Synthetic curve generators G1-G4 for the Monte Carlo study.
#
# Each generator applies exponential time warping (Arribas-Gil & Romo, 2012)
# to a set of template functions, producing n x m curve matrices.
#
# Arguments shared by all generators:
#   n           -- total sample size
#   proportions -- class proportion vector (must sum to 1)
#   m           -- number of grid points on [0, 1]
#   sigma_warp  -- warping variability (scale of exponential model)
#
# Return value: list with $y (n x m curve matrix), $true (integer labels),
#               $t (grid), $K (number of groups), $id (generator label).

.generate_warpings <- function(n, t, sigma_warp) {
  m       <- length(t)
  hinvmat <- matrix(0, n, m)
  hmat    <- matrix(0, n, m)
  z       <- rnorm(n, 0, sigma_warp)

  for (i in seq_len(n)) {
    denom <- exp(z[i]) - 1
    if (abs(denom) < 1e-8) {
      hinvmat[i, ] <- t
    } else {
      hinvmat[i, ] <- (exp(t * z[i]) - 1) / denom
    }
    hmat[i, ] <- approx(hinvmat[i, ], t, t, rule = 2)$y
  }
  hmat
}

.normalise_template <- function(f, t) {
  vals <- f(t)
  den  <- max(vals - vals[1])
  if (!is.finite(den) || abs(den) < 1e-12) return(vals)
  (vals - vals[1]) / den
}

.apply_warpings <- function(templates, labels, hmat, t) {
  n    <- length(labels)
  norm <- lapply(templates, .normalise_template, t = t)
  Y    <- matrix(0, n, length(t))
  for (i in seq_len(n)) {
    hd      <- approx(t, hmat[i, ], xout = t, rule = 2)$y
    Y[i, ]  <- approx(t, norm[[labels[i]]], xout = hd, rule = 2)$y
  }
  Y
}

# G1: two groups, one narrow Gaussian vs two-peak Gaussian template.
generate_G1 <- function(n, proportions = c(0.5, 0.5), m = 100, sigma_warp = 1.5) {
  stopifnot(length(proportions) == 2L, abs(sum(proportions) - 1) < 1e-9)
  t  <- seq(0, 1, length.out = m)
  f1 <- function(t) exp(-(t - 0.5)^2 / 0.05)
  f2 <- function(t) exp(-(t - 0.2)^2 / 0.1) + exp(-(t - 0.8)^2 / 0.1)
  n1 <- round(n * proportions[1])
  n2 <- n - n1
  g  <- c(rep(1L, n1), rep(2L, n2))
  Y  <- .apply_warpings(list(f1, f2), g, .generate_warpings(n, t, sigma_warp), t)
  list(y = Y, true = g, t = t, K = 2L, id = "G1")
}

# G2: three groups — narrow Gaussian, two-peak Gaussian, sine template.
generate_G2 <- function(n, proportions = c(1/3, 1/3, 1/3), m = 100, sigma_warp = 1.5) {
  stopifnot(length(proportions) == 3L, abs(sum(proportions) - 1) < 1e-9)
  t  <- seq(0, 1, length.out = m)
  f1 <- function(t) exp(-(t - 0.5)^2 / 0.05)
  f2 <- function(t) exp(-(t - 0.2)^2 / 0.1) + exp(-(t - 0.8)^2 / 0.1)
  f3 <- function(t) sin(2 * pi * t)
  n1 <- round(n * proportions[1])
  n2 <- round(n * proportions[2])
  n3 <- n - n1 - n2
  g  <- c(rep(1L, n1), rep(2L, n2), rep(3L, n3))
  Y  <- .apply_warpings(list(f1, f2, f3), g, .generate_warpings(n, t, sigma_warp), t)
  list(y = Y, true = g, t = t, K = 3L, id = "G2")
}

# G3: two groups with similar shape but different curvature profiles.
generate_G3 <- function(n, proportions = c(0.5, 0.5), m = 100, sigma_warp = 1.5) {
  stopifnot(length(proportions) == 2L, abs(sum(proportions) - 1) < 1e-9)
  t  <- seq(0, 1, length.out = m)
  f1 <- function(t) 20 - 5 * cos(4 * pi * t) + 3 * sin(pi * t^2) + 15 * t^2
  f2 <- function(t) exp(-25 * (t - 0.5)^2) + t
  n1 <- round(n * proportions[1])
  n2 <- n - n1
  g  <- c(rep(1L, n1), rep(2L, n2))
  Y  <- .apply_warpings(list(f1, f2), g, .generate_warpings(n, t, sigma_warp), t)
  list(y = Y, true = g, t = t, K = 2L, id = "G3")
}

# G4: two groups differing by a high-frequency oscillation component.
generate_G4 <- function(n, proportions = c(0.5, 0.5), m = 100, sigma_warp = 1.5) {
  stopifnot(length(proportions) == 2L, abs(sum(proportions) - 1) < 1e-9)
  t  <- seq(0, 1, length.out = m)
  f1 <- function(t) 0.2 + 0.8 * exp(-(t - 0.6)^2 / 0.08) + 0.2 * t
  f2 <- function(t) 0.2 + 0.8 * exp(-(t - 0.6)^2 / 0.08) + 0.2 * t +
                          0.15 * sin(10 * pi * t)
  n1 <- round(n * proportions[1])
  n2 <- n - n1
  g  <- c(rep(1L, n1), rep(2L, n2))
  Y  <- .apply_warpings(list(f1, f2), g, .generate_warpings(n, t, sigma_warp), t)
  list(y = Y, true = g, t = t, K = 2L, id = "G4")
}
