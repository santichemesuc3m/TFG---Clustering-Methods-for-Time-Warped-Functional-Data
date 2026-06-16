# Monte Carlo simulation study: synthetic generators G1-G4.
#
# Pipeline A: curves -> depth features (orig_meimbd / curv_meimbd / orig_curv_4d)
#             -> HDBSCAN / Ward / k-means (automatic K via silhouette)
# Pipeline B: raw curves -> funFEM (automatic K via BIC)
#             raw curves -> fdasrvf::kmeans_align (oracle K, balanced only)
#
# Results are saved per replicate as checkpoints and collated at the end.
# Rerunning the script resumes from existing checkpoints automatically.
#
# Usage: set the working directory to the repository root, then source this file
#        or run: Rscript run_synthetic.R

# ---- Source helpers ---------------------------------------------------------

source("R/derivatives.R")
source("R/generators_synthetic.R")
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

# ---- Study parameters -------------------------------------------------------

N_REPS        <- 100L
N             <- 100L       # curves per replicate
M             <- 100L       # grid points
SIGMA_WARP    <- 1.5
MASTER_SEED   <- 12345L

REPRESENTATIONS   <- c("orig_meimbd", "curv_meimbd", "orig_curv_4d")
FEATURE_METHODS   <- c("hdbscan", "ward_hclust", "kmeans")
RAW_METHODS       <- c("funFEM")

# fdasrvf is restricted to the balanced scenario (high per-replicate cost).
RUN_FDASRVF            <- TRUE
FDASRVF_CONDITIONS     <- c("G1", "G2", "G3", "G4")
FDASRVF_PROPORTIONS    <- c("balanced")

HCLUST_K_MAX  <- 6L
KMEANS_K_MAX  <- 6L
KMEANS_NSTART <- 50L

RAW_K_RANGE   <- 2L:6L
RAW_NBASIS    <- 25L
RAW_NORDER    <- 4L

RESUME        <- TRUE   # set FALSE to recompute all replicates

# ---- Design -----------------------------------------------------------------

GENERATORS <- list(
  list(fn = generate_G1, K = 2L, id = "G1"),
  list(fn = generate_G2, K = 3L, id = "G2"),
  list(fn = generate_G3, K = 2L, id = "G3"),
  list(fn = generate_G4, K = 2L, id = "G4")
)

PROPORTION_SCENARIOS <- c("balanced", "mild_imbalance", "strong_imbalance")

PROPS_2G <- list(
  balanced         = c(0.50, 0.50),
  mild_imbalance   = c(0.70, 0.30),
  strong_imbalance = c(0.85, 0.15)
)
PROPS_3G <- list(
  balanced         = c(1/3, 1/3, 1/3),
  mild_imbalance   = c(0.50, 0.30, 0.20),
  strong_imbalance = c(0.70, 0.20, 0.10)
)

get_proportions <- function(K, label) {
  if (K == 2L) PROPS_2G[[label]] else PROPS_3G[[label]]
}

# ---- Output directories -----------------------------------------------------

dir.create("results/synthetic",    recursive = TRUE, showWarnings = FALSE)
dir.create("checkpoints/synthetic", recursive = TRUE, showWarnings = FALSE)

# ---- Helpers ----------------------------------------------------------------

checkpoint_path <- function(gen_id, prop_label, rep) {
  file.path("checkpoints/synthetic",
            sprintf("%s__%s__rep%03d.rds", gen_id, prop_label, as.integer(rep)))
}

# Build a single result row from one method evaluation.
make_row <- function(gen_id, prop_label, rep, rep_seed, representation,
                     method, ev = NULL, eval_ok = TRUE, error_msg = NA_character_) {
  data.frame(
    condition        = gen_id,
    proportion_label = prop_label,
    rep              = as.integer(rep),
    rep_seed         = as.integer(rep_seed),
    n                = as.integer(N),
    m                = as.integer(M),
    representation   = representation,
    method           = method,
    eval_ok          = as.logical(eval_ok),
    error_message    = as.character(error_msg),
    ARI              = if (is.null(ev)) NA_real_  else as.numeric(ev$ARI),
    K_true           = if (is.null(ev)) NA_integer_ else as.integer(ev$K_true),
    K_chosen         = if (is.null(ev)) NA_integer_ else as.integer(ev$K_chosen),
    K_correct        = if (is.null(ev)) NA_integer_ else as.integer(ev$K_correct),
    time_sec         = if (is.null(ev)) NA_real_  else as.numeric(ev$time_sec),
    noise_prop       = if (is.null(ev)) NA_real_  else as.numeric(ev$noise_prop),
    stringsAsFactors = FALSE
  )
}

# Collect all checkpoint row data frames into one table.
collect_results <- function() {
  files <- list.files("checkpoints/synthetic", pattern = "\\.rds$", full.names = TRUE)
  if (length(files) == 0L) return(data.frame())
  rows <- lapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL))
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(data.frame())
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$condition, out$proportion_label, out$rep,
            out$representation, out$method), ]
}

# ---- One replicate ----------------------------------------------------------

run_rep <- function(gen, prop_label, prop_values, rep, rep_seed) {
  set.seed(rep_seed)
  smp <- gen$fn(n = N, proportions = prop_values, m = M, sigma_warp = SIGMA_WARP)

  rows <- list()
  idx  <- 1L

  # Pipeline A: depth feature methods.
  for (repr in REPRESENTATIONS) {
    feat <- tryCatch(
      compute_representation(smp$y, smp$t, type = repr),
      error = function(e) e
    )

    if (inherits(feat, "error")) {
      for (meth in FEATURE_METHODS) {
        rows[[idx]] <- make_row(gen$id, prop_label, rep, rep_seed, repr, meth,
                                eval_ok = FALSE,
                                error_msg = conditionMessage(feat))
        idx <- idx + 1L
      }
      next
    }

    for (meth in FEATURE_METHODS) {
      ev <- tryCatch(
        eval_feature_method(meth, feat$features, smp$true, smp$K,
                            K_max = if (meth == "ward_hclust") HCLUST_K_MAX else KMEANS_K_MAX,
                            nstart = KMEANS_NSTART,
                            allow_single = FALSE),
        error = function(e) e
      )
      if (inherits(ev, "error")) {
        rows[[idx]] <- make_row(gen$id, prop_label, rep, rep_seed, repr, meth,
                                eval_ok = FALSE, error_msg = conditionMessage(ev))
      } else {
        rows[[idx]] <- make_row(gen$id, prop_label, rep, rep_seed, repr, meth, ev = ev)
      }
      idx <- idx + 1L
    }
  }

  # Pipeline B: raw curve methods.
  raw_run <- RAW_METHODS
  if (isTRUE(RUN_FDASRVF) &&
      gen$id %in% FDASRVF_CONDITIONS &&
      prop_label %in% FDASRVF_PROPORTIONS) {
    raw_run <- c(raw_run, "fdasrvf_kmeans_align")
  }

  for (meth in raw_run) {
    ev <- tryCatch(
      eval_raw_method(meth, smp$y, smp$t, smp$true, smp$K,
                      K_range = RAW_K_RANGE, nbasis = RAW_NBASIS, norder = RAW_NORDER,
                      allow_single = FALSE),
      error = function(e) e
    )
    if (inherits(ev, "error")) {
      rows[[idx]] <- make_row(gen$id, prop_label, rep, rep_seed, "raw_curves", meth,
                              eval_ok = FALSE, error_msg = conditionMessage(ev))
    } else {
      rows[[idx]] <- make_row(gen$id, prop_label, rep, rep_seed, "raw_curves", meth, ev = ev)
    }
    idx <- idx + 1L
  }

  do.call(rbind, rows)
}

# ---- Main loop --------------------------------------------------------------

gen_ids <- sapply(GENERATORS, `[[`, "id")
t0      <- proc.time()["elapsed"]
n_done  <- 0L
n_skip  <- 0L

for (gen in GENERATORS) {
  for (prop_label in PROPORTION_SCENARIOS) {
    prop_values <- get_proportions(gen$K, prop_label)
    cat(sprintf("%s | %s\n", gen$id, prop_label))

    for (rep in seq_len(N_REPS)) {
      cp <- checkpoint_path(gen$id, prop_label, rep)

      if (isTRUE(RESUME) && file.exists(cp)) {
        n_skip <- n_skip + 1L
        next
      }

      # Seed formula preserves per-(generator, proportion, rep) independence.
      g_idx    <- match(gen$id, gen_ids)
      p_idx    <- match(prop_label, PROPORTION_SCENARIOS)
      rep_seed <- MASTER_SEED + 100000L * g_idx + 1000L * p_idx + rep

      rows_df <- run_rep(gen, prop_label, prop_values, rep, rep_seed)

      # Atomic checkpoint write.
      tmp <- paste0(cp, ".tmp")
      saveRDS(rows_df, tmp)
      if (file.exists(cp)) unlink(cp)
      file.rename(tmp, cp)
      n_done <- n_done + 1L

      if (rep %% 25L == 0L) cat(sprintf("  rep %d/%d\n", rep, N_REPS))
    }
  }
}

# ---- Collate and save -------------------------------------------------------

results <- collect_results()
summary <- summarise_results(results,
             c("condition", "proportion_label", "representation", "method"))
summary <- summary[order(summary$condition, summary$proportion_label,
                         -summary$ARI_mean, summary$representation, summary$method), ]

write.csv(results, "results/synthetic/results_long.csv",    row.names = FALSE)
write.csv(summary, "results/synthetic/results_summary.csv", row.names = FALSE)

cat(sprintf("\nDone. Elapsed: %.1f s | new: %d | skipped: %d | rows: %d\n",
            as.numeric(proc.time()["elapsed"] - t0), n_done, n_skip, nrow(results)))
cat("Results saved to results/synthetic/\n")
