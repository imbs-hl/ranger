library(ranger)
library(survival)
context("ranger_brier")

test_that("brier splitting works for survival", {
  rf <- ranger(Surv(time, status) ~ ., veteran, num.trees = 10, splitrule = "brier")
  expect_is(rf, "ranger")
  expect_equal(rf$splitrule, "brier")
  expect_equal(dim(rf$chf), c(nrow(veteran), length(timepoints(rf))))
  expect_null(rf$cif)
  expect_lt(rf$prediction.error, 0.4)
  
  pred <- predict(rf, veteran)
  expect_equal(dim(pred$survival), c(nrow(veteran), length(timepoints(rf))))
})

test_that("brier split of root node is the best split, survival", {
  set.seed(10)
  for (i in 1:12) {
    dat <- sim_split_data(n = c(20, 50, 100)[i %% 3 + 1], num.causes = 1, 
                          censoring.rate = c(0.01, 0.5, 2)[i %% 3 + 1], ties = i > 6)
    expect_equal(root_split(dat$x, dat$time, dat$status, "brier"), 
                 ref_best_split(dat$x, dat$time, dat$status, "brier"))
  }
})

test_that("brier split of root node is the best split with time.interest", {
  set.seed(11)
  dat <- sim_split_data(n = 80, num.causes = 1, censoring.rate = 0.3)
  
  ## Grid of timepoints
  grid <- quantile(dat$time, c(0.2, 0.4, 0.6, 0.8), names = FALSE)
  expect_equal(root_split(dat$x, dat$time, dat$status, "brier", time.interest = grid), 
               ref_best_split(dat$x, dat$time, dat$status, "brier", grid = grid))
  
  ## Single timepoint
  grid <- median(dat$time)
  expect_equal(root_split(dat$x, dat$time, dat$status, "brier", time.interest = c(grid, grid)), 
               ref_best_split(dat$x, dat$time, dat$status, "brier", grid = grid))
})

test_that("brier splitting without censoring equals variance splitting of the survival status", {
  set.seed(12)
  n <- 60
  x <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  time <- rexp(n, exp(x[, 1]))
  
  ## Single timepoint: Survival status is a binary outcome
  horizon <- median(time)
  split.brier <- root_split(x, time, rep(1, n), "brier", time.interest = c(horizon, horizon))
  rf <- ranger(x = x, y = as.numeric(time <= horizon), num.trees = 1, mtry = 3, replace = FALSE, 
               sample.fraction = 1, max.depth = 1, min.bucket = 3, num.threads = 1)
  expect_equal(split.brier$varID, rf$forest$split.varIDs[[1]][1] + 1)
  expect_equal(split.brier$value, rf$forest$split.values[[1]][1])
})

test_that("brier splitting is invariant to monotone transformations of time", {
  rf1 <- ranger(Surv(time, status) ~ ., veteran, num.trees = 5, splitrule = "brier", seed = 1)
  rf2 <- ranger(Surv(log(time), status) ~ ., veteran, num.trees = 5, splitrule = "brier", seed = 1)
  expect_equal(rf1$forest$split.values, rf2$forest$split.values)
  expect_equal(rf1$chf, rf2$chf)
})

test_that("brier splitting works with unordered factors", {
  for (ruf in c("ignore", "order", "partition")) {
    rf <- ranger(Surv(time, status) ~ ., veteran, num.trees = 5, splitrule = "brier", 
                 respect.unordered.factors = ruf)
    expect_is(rf, "ranger")
  }
})

test_that("brier splitting works with importance and regularization", {
  rf <- ranger(Surv(time, status) ~ ., veteran, num.trees = 10, splitrule = "brier", importance = "impurity")
  expect_true(all(rf$variable.importance >= 0))
  rf <- ranger(Surv(time, status) ~ ., veteran, num.trees = 10, splitrule = "brier", importance = "permutation")
  expect_length(rf$variable.importance, ncol(veteran) - 2)
  rf <- ranger(Surv(time, status) ~ ., veteran, num.trees = 5, splitrule = "brier", 
               regularization.factor = 0.5, num.threads = 1)
  expect_is(rf, "ranger")
})

test_that("brier splitting does not split without events", {
  dat <- data.frame(time = runif(30), status = 0, x = rnorm(30))
  dat$status[1] <- 1
  dat$time[1] <- 2
  rf <- ranger(Surv(time, status) ~ ., dat, num.trees = 1, splitrule = "brier", replace = FALSE, 
               sample.fraction = 1, min.bucket = 1, min.node.size = 1)
  expect_is(rf, "ranger")
})

test_that("brier splitting only for survival", {
  expect_error(ranger(Sepal.Length ~ ., iris, splitrule = "brier"), 
               "Error: brier splitrule applicable to survival data only\\.")
  expect_error(ranger(Species ~ ., iris, splitrule = "brier"), 
               "Error: brier splitrule applicable to survival data only\\.")
})
