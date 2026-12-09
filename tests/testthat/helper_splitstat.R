## Brute-force reference implementations of the split statistics based on the event table of a node
## (Brier score and competing risks), used to check the C++ implementation.

## ID of the first timepoint >= time, as in ranger. One more than the number of timepoints if observed longer.
ref_timepoint_id <- function(time, grid) {
  findInterval(time, grid, left.open = TRUE) + 1
}

## Aalen-Johansen estimates of the cumulative incidence functions and effective sample size at all timepoints
ref_cif <- function(time, status, grid, num.causes) {
  id <- ref_timepoint_id(time, grid)
  surv <- 1
  cur <- rep(0, num.causes)
  cif <- matrix(0, length(grid), num.causes)
  ess <- rep(length(time), length(grid))
  for (g in seq_along(grid)) {
    at.risk <- sum(id >= g)
    if (at.risk > 0) {
      events <- sapply(seq_len(num.causes), function(k) sum(id == g & status == k))
      cur <- cur + surv * events / at.risk
      surv <- if (sum(events) == at.risk) 0 else surv * (1 - sum(events) / at.risk)
    }
    cif[g, ] <- cur
    ## Number under observation after the timepoint divided by event-free survival, last value if survival is zero
    ess[g] <- if (surv > 0) sum(id > g) / surv else if (g > 1) ess[g - 1] else length(time)
  }
  list(cif = cif, ess = ess)
}

## Decrease of the Brier score, summed over the causes and timepoints
ref_brier <- function(time, status, left, grid, num.causes) {
  a <- ref_cif(time[left], status[left], grid, num.causes)
  b <- ref_cif(time[!left], status[!left], grid, num.causes)
  weight <- ifelse(a$ess + b$ess > 0, a$ess * b$ess / (a$ess + b$ess), 0)
  ## No contribution after one child is not under observation anymore
  weight <- weight * (cumsum(weight == 0) == 0)
  sum(weight * rowSums((a$cif - b$cif)^2)) / length(grid)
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
      stat <- switch(splitrule,
                     brier = ref_brier(time, status, left, grid, num.causes),
                     logrank = ref_logrank_cr(time, status, left, grid, num.causes))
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
