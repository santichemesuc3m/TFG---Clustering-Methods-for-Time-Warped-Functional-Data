# Real-data study: Berkeley Growth Study velocity curves.
#
# Evaluates all Pipeline A and B methods on n=93 smoothed velocity curves
# against sex labels (boys vs girls, K_true = 2). Single run, no replication.
#
# Usage: set the working directory to the repository root, then source this file
#        or run: Rscript run_berkeley.R

# ---- Source helpers ---------------------------------------------------------

source("R/derivatives.R")
source("R/loader_berkeley.R")
source("R/representations.R")
source("R/clustering.R")
source("R/evaluation.R")

library(roahd)
library(dbscan)
library(cluster)
library(mclust)
library(fda)
library(funFEM)
library(fdasrvf)

# ---- Parameters -------------------------------------------------------------

M       <- 450L
N_BASIS <- 21L
NORDER  <- 6L
LAMBDA  <- 1e-2

REPRESENTATIONS <- c("orig_meimbd", "curv_meimbd", "orig_curv_4d")
FEATURE_METHODS <- c("hdbscan", "ward_hclust", "kmeans")
RAW_METHODS     <- c("funFEM", "fdasrvf_kmeans_align")

HCLUST_K_MAX  <- 8L
KMEANS_K_MAX  <- 8L
KMEANS_NSTART <- 100L

RAW_K_RANGE   <- 2L:3L
RAW_NBASIS    <- 25L
RAW_NORDER    <- 4L

# Allow ARI evaluation even when only one cluster is found.
ALLOW_SINGLE  <- TRUE

MASTER_SEED   <- 24680L

# ---- Output directory -------------------------------------------------------

dir.create("results/berkeley", recursive = TRUE, showWarnings = FALSE)

# ---- Load data --------------------------------------------------------------

cat("Loading Berkeley Growth Study velocity curves ...\n")
dat <- load_berkeley_velocity(m = M, n_basis = N_BASIS, norder = NORDER, lambda = LAMBDA)
cat(sprintf("n = %d (%d boys, %d girls)\n", nrow(dat$y), dat$n_boys, dat$n_girls))

# ---- Run methods ------------------------------------------------------------

rows <- list()
idx  <- 1L

make_row <- function(representation, method, ev = NULL,
                     eval_ok = TRUE, error_msg = NA_character_) {
  data.frame(
    dataset        = dat$dataset,
    n              = as.integer(nrow(dat$y)),
    m              = as.integer(length(dat$t)),
    representation = representation,
    method         = method,
    eval_ok        = as.logical(eval_ok),
    error_message  = as.character(error_msg),
    ARI            = if (is.null(ev)) NA_real_  else as.numeric(ev$ARI),
    K_true         = if (is.null(ev)) NA_integer_ else as.integer(ev$K_true),
    K_chosen       = if (is.null(ev)) NA_integer_ else as.integer(ev$K_chosen),
    K_correct      = if (is.null(ev)) NA_integer_ else as.integer(ev$K_correct),
    time_sec       = if (is.null(ev)) NA_real_  else as.numeric(ev$time_sec),
    noise_prop     = if (is.null(ev)) NA_real_  else as.numeric(ev$noise_prop),
    stringsAsFactors = FALSE
  )
}

# Pipeline A.
for (repr in REPRESENTATIONS) {
  cat(sprintf("  representation: %s\n", repr))

  feat <- tryCatch(
    compute_representation(dat$y, dat$t, type = repr),
    error = function(e) e
  )

  if (inherits(feat, "error")) {
    for (meth in FEATURE_METHODS) {
      rows[[idx]] <- make_row(repr, meth, eval_ok = FALSE,
                              error_msg = conditionMessage(feat))
      idx <- idx + 1L
    }
    next
  }

  for (meth in FEATURE_METHODS) {
    set.seed(MASTER_SEED)
    ev <- tryCatch(
      eval_feature_method(meth, feat$features, dat$true, dat$K,
                          K_max = if (meth == "ward_hclust") HCLUST_K_MAX else KMEANS_K_MAX,
                          nstart = KMEANS_NSTART,
                          allow_single = ALLOW_SINGLE),
      error = function(e) e
    )
    if (inherits(ev, "error")) {
      rows[[idx]] <- make_row(repr, meth, eval_ok = FALSE,
                              error_msg = conditionMessage(ev))
    } else {
      rows[[idx]] <- make_row(repr, meth, ev = ev)
    }
    idx <- idx + 1L
  }
}

# Pipeline B.
for (meth in RAW_METHODS) {
  cat(sprintf("  raw method: %s\n", meth))
  set.seed(MASTER_SEED)
  ev <- tryCatch(
    eval_raw_method(meth, dat$y, dat$t, dat$true, dat$K,
                    K_range = RAW_K_RANGE, nbasis = RAW_NBASIS, norder = RAW_NORDER,
                    allow_single = ALLOW_SINGLE),
    error = function(e) e
  )
  if (inherits(ev, "error")) {
    rows[[idx]] <- make_row("raw_curves", meth, eval_ok = FALSE,
                            error_msg = conditionMessage(ev))
  } else {
    rows[[idx]] <- make_row("raw_curves", meth, ev = ev)
  }
  idx <- idx + 1L
}

# ---- Save results -----------------------------------------------------------

results <- do.call(rbind, rows)
write.csv(results, "results/berkeley/results.csv", row.names = FALSE)

cat("\n=== Berkeley results ===\n")
print(results[, c("representation", "method", "eval_ok", "ARI",
                  "K_chosen", "K_correct", "time_sec", "noise_prop")],
      row.names = FALSE)
cat("\nSaved to results/berkeley/results.csv\n")
