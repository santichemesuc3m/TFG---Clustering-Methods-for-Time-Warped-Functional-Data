# Phoneme dataset loader and balanced subsampling utility.
#
# Data source: fda.usc::phoneme (log-periodogram curves, 5 phoneme classes).
# The thesis uses classes 2 vs 3 with balanced subsamples of 75 curves per class.

.load_phoneme_raw <- function(include_test = TRUE) {
  env <- new.env(parent = emptyenv())
  utils::data("phoneme", package = "fda.usc", envir = env)
  ph <- env$phoneme

  X_learn <- as.matrix(ph$learn$data)
  t_learn <- as.numeric(ph$learn$argvals)
  y_learn <- as.character(ph$classlearn)

  if (!isTRUE(include_test) || is.null(ph$test)) {
    return(list(X = X_learn, t = t_learn, labels = y_learn))
  }

  X_test <- as.matrix(ph$test$data)
  y_test <- as.character(ph$classtest)
  list(X      = rbind(X_learn, X_test),
       t      = t_learn,
       labels = c(y_learn, y_test))
}

# Load all observations for the requested phoneme classes.
load_phoneme <- function(classes = c(2, 3), include_test = TRUE) {
  raw  <- .load_phoneme_raw(include_test)
  keep <- raw$labels %in% as.character(classes)
  X    <- raw$X[keep, , drop = FALSE]
  y    <- factor(raw$labels[keep], levels = as.character(classes))

  list(y          = X,
       t          = raw$t,
       true       = as.integer(y),
       true_factor = y,
       K          = length(classes),
       classes    = classes,
       n_by_class = table(y),
       dataset    = "phoneme")
}

# Draw a balanced subsample of n_per_class observations from each class.
subsample_balanced <- function(full, n_per_class, seed) {
  set.seed(seed)
  classes  <- levels(full$true_factor)
  idx_list <- split(seq_along(full$true_factor), full$true_factor)

  idx <- sort(unlist(lapply(idx_list[classes], function(ii) {
    sample(ii, size = n_per_class, replace = FALSE)
  }), use.names = FALSE))

  y_sub <- factor(as.character(full$true_factor[idx]), levels = classes)
  list(y          = full$y[idx, , drop = FALSE],
       t          = full$t,
       true       = as.integer(y_sub),
       true_factor = y_sub,
       K          = full$K,
       classes    = full$classes,
       n_per_class = as.integer(n_per_class),
       n_by_class  = table(y_sub),
       dataset    = full$dataset)
}
