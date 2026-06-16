# Real-data study: Phoneme dataset, classes 2 vs 3.
#
# Repeated balanced subsampling (100 replicates, 75 curves per class).
# Evaluates all Pipeline A and B methods against phoneme class labels.
#
# Results are saved per replicate as checkpoints and collated at the end.
# Rerunning the script resumes from existing checkpoints automatically.
#
# Usage: set the working directory to the repository root, then source this file
#        or run: Rscript run_phoneme.R

# ---- Source helpers ---------------------------------------------------------

source("R/derivatives.R")
source("R/loader_phoneme.R")
source("R/representations.R")
source("R/clustering.R")
source("R/evaluation.R")

library(roahd)
library(dbscan)
library(cluster)
library(mclust)
library(fda)
library(fda.usc)
library(funFEM)
library(fdasrvf)

# ---- Parameters -------------------------------------------------------------

PHONEME_CLASSES  <- c(2, 3)
N_REPS           <- 100L
N_PER_CLASS      <- 75L
MASTER_SEED      <- 97531L

REPRESENTATIONS  <- c("orig_meimbd", "curv_meimbd", "orig_curv_4d")
FEATURE_METHODS  <- c("hdbscan", "ward_hclust", "kmeans")
RAW_METHODS      <- c("funFEM", "fdasrvf_kmeans_align")

HCLUST_K_MAX     <- 8L
KMEANS_K_MAX     <- 8L
KMEANS_NSTART    <- 100L

RAW_K_RANGE      <- 2L:3L
RAW_NBASIS       <- 25L
RAW_NORDER       <- 4L

ALLOW_SINGLE     <- TRUE
RESUME           <- TRUE

# ---- Output directories -----------------------------------------------------

dir.create("results/phoneme",     recursive = TRUE, showWarnings = FALSE)
dir.create("checkpoints/phoneme", recursive = TRUE, showWarnings = FALSE)

# ---- Load data --------------------------------------------------------------

cat("Loading Phoneme data (classes", paste(PHONEME_CLASSES, collapse = " vs "), ")...\n")
full <- load_phoneme(classes = PHONEME_CLASSES, include_test = TRUE)
cat("Available per class:", paste(names(full$n_by_class), as.integer(full$n_by_class),
                                  sep = "=", collapse = ", "), "\n\n")

# Draw rep seeds from a single master seed for reproducibility.
set.seed(MASTER_SEED)
rep_seeds <- sample.int(.Machine$integer.max, N_REPS)

# ---- Helpers ----------------------------------------------------------------

checkpoint_path <- function(rep) {
  file.path("checkpoints/phoneme", sprintf("phoneme_2v3__rep%03d.rds", as.integer(rep)))
}

make_row <- function(smp, representation, method, rep, rep_seed,
                     ev = NULL, eval_ok = TRUE, error_msg = NA_character_) {
  data.frame(
    dataset          = smp$dataset,
    classes          = paste(smp$classes, collapse = "_vs_"),
    rep              = as.integer(rep),
    rep_seed         = as.integer(rep_seed),
    n_per_class      = as.integer(smp$n_per_class),
    n                = as.integer(nrow(smp$y)),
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

collect_results <- function() {
  files <- list.files("checkpoints/phoneme", pattern = "\\.rds$", full.names = TRUE)
  if (length(files) == 0L) return(data.frame())
  rows <- lapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL))
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(data.frame())
  out  <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$rep, out$representation, out$method), ]
}

# ---- One replicate ----------------------------------------------------------

run_rep <- function(rep, rep_seed) {
  smp  <- subsample_balanced(full, N_PER_CLASS, seed = rep_seed)
  rows <- list()
  idx  <- 1L

  for (repr in REPRESENTATIONS) {
    feat <- tryCatch(
      compute_representation(smp$y, smp$t, type = repr),
      error = function(e) e
    )

    if (inherits(feat, "error")) {
      for (meth in FEATURE_METHODS) {
        rows[[idx]] <- make_row(smp, repr, meth, rep, rep_seed,
                                eval_ok = FALSE, error_msg = conditionMessage(feat))
        idx <- idx + 1L
      }
      next
    }

    for (meth in FEATURE_METHODS) {
      ev <- tryCatch(
        eval_feature_method(meth, feat$features, smp$true, smp$K,
                            K_max = if (meth == "ward_hclust") HCLUST_K_MAX else KMEANS_K_MAX,
                            nstart = KMEANS_NSTART,
                            allow_single = ALLOW_SINGLE),
        error = function(e) e
      )
      if (inherits(ev, "error")) {
        rows[[idx]] <- make_row(smp, repr, meth, rep, rep_seed,
                                eval_ok = FALSE, error_msg = conditionMessage(ev))
      } else {
        rows[[idx]] <- make_row(smp, repr, meth, rep, rep_seed, ev = ev)
      }
      idx <- idx + 1L
    }
  }

  for (meth in RAW_METHODS) {
    ev <- tryCatch(
      eval_raw_method(meth, smp$y, smp$t, smp$true, smp$K,
                      K_range = RAW_K_RANGE, nbasis = RAW_NBASIS, norder = RAW_NORDER,
                      allow_single = ALLOW_SINGLE),
      error = function(e) e
    )
    if (inherits(ev, "error")) {
      rows[[idx]] <- make_row(smp, "raw_curves", meth, rep, rep_seed,
                              eval_ok = FALSE, error_msg = conditionMessage(ev))
    } else {
      rows[[idx]] <- make_row(smp, "raw_curves", meth, rep, rep_seed, ev = ev)
    }
    idx <- idx + 1L
  }

  do.call(rbind, rows)
}

# ---- Main loop --------------------------------------------------------------

t0     <- proc.time()["elapsed"]
n_done <- 0L
n_skip <- 0L

for (rep in seq_len(N_REPS)) {
  cp <- checkpoint_path(rep)

  if (isTRUE(RESUME) && file.exists(cp)) {
    n_skip <- n_skip + 1L
    next
  }

  rows_df <- run_rep(rep, rep_seeds[rep])

  tmp <- paste0(cp, ".tmp")
  saveRDS(rows_df, tmp)
  if (file.exists(cp)) unlink(cp)
  file.rename(tmp, cp)
  n_done <- n_done + 1L

  if (rep %% 10L == 0L) cat(sprintf("  rep %d/%d\n", rep, N_REPS))
}

# ---- Collate and save -------------------------------------------------------

results <- collect_results()
summary <- summarise_results(results, c("representation", "method"))
summary <- summary[order(-summary$ARI_mean, summary$representation, summary$method), ]

write.csv(results, "results/phoneme/results_long.csv",    row.names = FALSE)
write.csv(summary, "results/phoneme/results_summary.csv", row.names = FALSE)

cat(sprintf("\nDone. Elapsed: %.1f s | new: %d | skipped: %d | rows: %d\n",
            as.numeric(proc.time()["elapsed"] - t0), n_done, n_skip, nrow(results)))
cat("Results saved to results/phoneme/\n")

cat("\n=== Phoneme 2 vs 3 summary ===\n")
print(summary[, c("representation", "method", "n_reps", "n_ok",
                  "ARI_mean", "ARI_sd", "K_recovery", "time_mean")],
      row.names = FALSE)
