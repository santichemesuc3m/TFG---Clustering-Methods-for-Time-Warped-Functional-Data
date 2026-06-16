# Method evaluation: ARI computation, timing, and result summarization.

# Adjusted Rand Index, returning NA on error or (optionally) for single-cluster results.
safe_ari <- function(true, est, allow_single = FALSE) {
  if (!allow_single && length(unique(est)) < 2L) return(NA_real_)
  tryCatch(
    as.numeric(mclust::adjustedRandIndex(true, est)),
    error   = function(e) NA_real_,
    warning = function(w) suppressWarnings(
      as.numeric(mclust::adjustedRandIndex(true, est))
    )
  )
}

.timed <- function(fn) {
  t0  <- proc.time()["elapsed"]
  res <- fn()
  list(result = res, time = as.numeric(proc.time()["elapsed"] - t0))
}

# Run a Pipeline A method and return a named evaluation list.
eval_feature_method <- function(method, Z, true, K_true,
                                K_max = 6L, nstart = 50L, allow_single = FALSE) {
  method <- match.arg(method, c("hdbscan", "ward_hclust", "kmeans"))

  out <- switch(method,
    hdbscan    = .timed(function() cluster_hdbscan(Z)),
    ward_hclust = .timed(function() cluster_ward_hclust(Z, K_max = K_max)),
    kmeans     = .timed(function() cluster_kmeans(Z, K_max = K_max, nstart = nstart))
  )

  res <- out$result

  list(
    method      = method,
    pipeline    = "feature",
    labels      = res$labels,
    ARI         = safe_ari(true, res$labels, allow_single = allow_single),
    K_true      = as.integer(K_true),
    K_chosen    = as.integer(res$K),
    K_correct   = as.integer(res$K == K_true),
    time_sec    = out$time,
    noise_prop  = if (method == "hdbscan") res$noise_prop else NA_real_
  )
}

# Run a Pipeline B method and return a named evaluation list.
eval_raw_method <- function(method, curves, t, true, K_true,
                            K_range = 2L:6L, nbasis = 25L, norder = 4L,
                            allow_single = FALSE) {
  method <- match.arg(method, c("fdasrvf_kmeans_align", "funFEM"))

  out <- switch(method,
    fdasrvf_kmeans_align = .timed(function()
      cluster_fdasrvf_kmeans_align(curves, t, K = K_true)),
    funFEM = .timed(function()
      cluster_funFEM(curves, t, K_range = K_range, nbasis = nbasis, norder = norder))
  )

  res <- out$result

  list(
    method      = method,
    pipeline    = "raw",
    labels      = res$labels,
    ARI         = safe_ari(true, res$labels, allow_single = allow_single),
    K_true      = as.integer(K_true),
    K_chosen    = as.integer(res$K),
    K_correct   = as.integer(res$K == K_true),
    time_sec    = out$time,
    noise_prop  = NA_real_
  )
}

# Aggregate a long results data frame by grouping variables.
# Returns mean ARI, sd ARI, K-recovery rate, and mean runtime per group.
summarise_results <- function(df, group_vars) {
  keys   <- interaction(df[group_vars], drop = TRUE, sep = "||")
  groups <- split(df, keys)

  out <- lapply(groups, function(g) {
    base <- as.data.frame(g[1, group_vars, drop = FALSE], stringsAsFactors = FALSE)
    ari  <- g$ARI[!is.na(g$ARI)]
    cbind(base, data.frame(
      n_reps     = nrow(g),
      n_ok       = sum(g$eval_ok, na.rm = TRUE),
      ARI_mean   = if (length(ari) > 0) mean(ari) else NA_real_,
      ARI_sd     = if (length(ari) > 1) sd(ari) else NA_real_,
      K_recovery = mean(g$K_correct, na.rm = TRUE),
      time_mean  = mean(g$time_sec, na.rm = TRUE),
      stringsAsFactors = FALSE
    ))
  })

  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}
