# Internal helpers. None of these are exported.

# Convert responses to a numeric persons x items matrix, keeping item names.
check_responses <- function(data, binary = FALSE) {
  data <- as.matrix(data)
  if (is.logical(data)) storage.mode(data) <- "double"
  if (!is.numeric(data)) {
    stop("`data` must contain only numeric item responses.", call. = FALSE)
  }
  if (ncol(data) < 2L) stop("`data` must have at least two items.", call. = FALSE)
  if (nrow(data) < 2L) stop("`data` must have at least two persons.", call. = FALSE)
  x <- data[!is.na(data)]
  if (any(x < 0 | x != round(x))) {
    stop("Item responses must be whole numbers starting at 0.", call. = FALSE)
  }
  if (binary && any(x > 1)) {
    stop("This function requires dichotomous responses coded 0/1.", call. = FALSE)
  }
  colnames(data) <- item_names(data)
  data
}

# Column names, or Item1, Item2, ... if they are absent, blank or duplicated.
item_names <- function(x) {
  nm <- colnames(x)
  if (is.null(nm) || anyNA(nm) || any(nm == "") || anyDuplicated(nm)) {
    nm <- paste0("Item", seq_len(ncol(x)))
  }
  nm
}

# Validate item parameters; returns b as an items x thresholds matrix.
check_items <- function(data, a, b, c) {
  J <- ncol(data)
  b <- as.matrix(b)
  if (length(a) != J || nrow(b) != J || length(c) != J) {
    stop(sprintf(
      "`a`, `b` and `c` must describe the same %d items as `data`.", J
    ), call. = FALSE)
  }
  if (!is.numeric(a) || !is.numeric(b) || !is.numeric(c) ||
      anyNA(a) || anyNA(c) || anyNA(b[, 1L])) {
    stop("Item parameters must be numeric and not missing.", call. = FALSE)
  }
  if (any(c < 0 | c >= 1)) stop("`c` must be in [0, 1).", call. = FALSE)
  n_thr <- as.integer(rowSums(!is.na(b)))
  for (j in which(n_thr > 1L)) {
    thr <- b[j, seq_len(n_thr[j])]
    if (anyNA(thr) || is.unsorted(thr)) {
      stop(sprintf("Thresholds of item %d must be increasing, with any NA last.", j),
           call. = FALSE)
    }
  }
  if (any(c[n_thr > 1L] != 0)) {
    stop("`c` must be 0 for polytomous (graded response) items.", call. = FALSE)
  }
  for (j in seq_len(J)) {
    if (any(data[, j] > n_thr[j], na.rm = TRUE)) {
      stop(sprintf(paste(
        "Item %d has responses above %d, its number of thresholds in `b`.",
        "Code responses 0, 1, ..., with 0 as the lowest category."
      ), j, n_thr[j]), call. = FALSE)
    }
  }
  list(a = as.numeric(a), b = b, c = as.numeric(c), n_thr = n_thr)
}

# P(X >= k | theta) for k = 1, ..., K: one column per threshold.
boundary_probs <- function(theta, a, b, c = 0) {
  b <- b[!is.na(b)]
  c + (1 - c) * plogis(outer(theta, b, function(t, d) a * (t - d)))
}

# P(X = k | theta) for k = 0, ..., K: one column per category.
category_probs <- function(theta, a, b, c = 0) {
  P <- boundary_probs(theta, a, b, c)
  cbind(1, P) - cbind(P, 0)
}

# Stratum for each person: total score unless supplied by the user.
check_strata <- function(data, strata) {
  if (is.null(strata)) return(rowSums(data))
  if (length(strata) != nrow(data)) {
    stop("`strata` must have one value per row of `data`.", call. = FALSE)
  }
  strata
}

# 2 x 2 x S table for an item pair, keeping only informative strata
# (those in which neither item is constant).
pair_table <- function(x, y, strata) {
  ok <- !is.na(x) & !is.na(y) & !is.na(strata)
  s <- match(strata[ok], unique(strata[ok]))
  S <- max(0L, s)
  tab <- array(tabulate(1 + x[ok] + 2 * y[ok] + 4 * (s - 1), 4L * S), c(2L, 2L, S))
  storage.mode(tab) <- "double"
  x1 <- tab[2L, 1L, ] + tab[2L, 2L, ]
  y1 <- tab[1L, 2L, ] + tab[2L, 2L, ]
  n <- colSums(tab, dims = 2L)
  tab[, , x1 > 0 & x1 < n & y1 > 0 & y1 < n, drop = FALSE]
}

# Symmetric items x items matrix filled by fun(i, j); NA diagonal.
pairwise <- function(items, fun) {
  J <- length(items)
  out <- matrix(NA_real_, J, J, dimnames = list(items, items))
  for (j in 2:J) {
    for (i in seq_len(j - 1L)) {
      out[i, j] <- out[j, i] <- fun(i, j)
    }
  }
  out
}
