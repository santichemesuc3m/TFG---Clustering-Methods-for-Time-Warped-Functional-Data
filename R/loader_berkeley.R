# Berkeley Growth Study data loader.
#
# Loads height data from fda::growth, fits penalised B-spline curves,
# and returns first-derivative (velocity) curves evaluated on a uniform grid.
#
# Reference: Ramsay & Silverman (2005), fda package.

load_berkeley_velocity <- function(m       = 450L,
                                   n_basis = 21L,
                                   norder  = 6L,
                                   lambda  = 1e-2) {
  data("growth", package = "fda", envir = environment())
  age  <- as.numeric(growth$age)
  hgtm <- as.matrix(growth$hgtm)
  hgtf <- as.matrix(growth$hgtf)

  n_boys  <- ncol(hgtm)
  n_girls <- ncol(hgtf)
  true    <- c(rep(1L, n_boys), rep(2L, n_girls))

  # Uniform [0, 1] grid mapped to the original age range.
  t01      <- seq(0, 1, length.out = m)
  age_eval <- min(age) + t01 * diff(range(age))

  basis  <- fda::create.bspline.basis(range(age), nbasis = n_basis, norder = norder)
  fdpar  <- fda::fdPar(basis, Lfdobj = 2, lambda = lambda)
  sm     <- fda::smooth.basis(age, cbind(hgtm, hgtf), fdpar)

  # First derivative of smoothed heights = growth velocity.
  Y <- t(fda::eval.fd(age_eval, sm$fd, Lfdobj = 1))

  list(y       = Y,
       t       = t01,
       true    = true,
       K       = 2L,
       n_boys  = n_boys,
       n_girls = n_girls,
       dataset = "berkeley_growth")
}
