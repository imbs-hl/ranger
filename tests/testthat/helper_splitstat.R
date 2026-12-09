## Brute-force reference implementations of the split statistics based on the event table of a node
## (competing risks), used to check the C++ implementation.

## ID of the first timepoint >= time, as in ranger. One more than the number of timepoints if observed longer.
ref_timepoint_id <- function(time, grid) {
  findInterval(time, grid, left.open = TRUE) + 1
}

## Sum of the squared log-rank statistics of the causes (cause-specific hazards)
ref_logrank_cr <- function(time, status, left, grid, num.causes) {
  id <- ref_timepoint_id(time, grid)
  num <- rep(0, num.causes)
  den <- rep(0, num.causes)
  for (k in seq_len(num.causes)) {
    for (g in seq_along(grid)) {
      d <- sum(id == g & status == k)
      if (d == 0) next
      d.left <- sum(id == g & status == k & left)
      y <- sum(id >= g)
      y.left <- sum(id >= g & left)
      num[k] <- num[k] + d.left - d * y.left / y
      if (y >= 2) {
        den[k] <- den[k] + d * (y.left / y) * (1 - y.left / y) * (y - d) / (y - 1)
      }
    }
  }
  if (all(den <= 0)) {
    -1 
  } else {
    sum((num^2 / den)[den > 0])
  }
}

## Best split of the root node over all variables and split points
ref_best_split <- function(x, time, status, splitrule = "logrank", min.bucket = 3, 
                           grid = sort(unique(time[status > 0]))) {
  num.causes <- max(status)
  best <- list(stat = -1)
  for (j in seq_len(ncol(x))) {
    values <- sort(unique(x[, j]))
    for (i in seq_len(length(values) - 1)) {
      left <- x[, j] <= values[i]
      if (sum(left) < min.bucket || sum(!left) < min.bucket) next
      stat <- ref_logrank_cr(time, status, left, grid, num.causes)
      if (stat > 0 && stat > best$stat * (1 + 1e-12)) {
        best <- list(stat = stat, varID = j, value = (values[i] + values[i + 1]) / 2)
      }
    }
  }
  best
}

## Root split of ranger
root_split <- function(x, time, status, splitrule, ...) {
  rf <- ranger(x = x, y = cbind(time, status), num.trees = 1, mtry = ncol(x), replace = FALSE, 
               sample.fraction = 1, max.depth = 1, splitrule = splitrule, node.stats = TRUE, 
               num.threads = 1, ...)
  list(stat = rf$forest$split.stats[[1]][1], varID = rf$forest$split.varIDs[[1]][1] + 1, 
       value = rf$forest$split.values[[1]][1])
}

## Simulated data with ties in covariates and (optionally) in time
sim_split_data <- function(n, num.causes, censoring.rate, ties = FALSE) {
  x <- matrix(rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("x", 1:4)))
  x[, 2] <- round(x[, 2])
  t.event <- rexp(n, exp(0.7 * x[, 1]))
  t.cens <- rexp(n, censoring.rate)
  if (ties) {
    t.event <- ceiling(t.event * 5) / 5
    t.cens <- ceiling(t.cens * 5) / 5
  }
  cause <- sample(seq_len(num.causes), n, replace = TRUE, prob = seq_len(num.causes))
  list(x = x, time = pmin(t.event, t.cens), status = ifelse(t.event <= t.cens, cause, 0))
}
