library(ranger)
library(survival)
context("ranger_competingrisks")

## Competing risks data: Monoclonal gammopathy, progression to plasma cell malignancy or death
dat <- na.omit(mgus2[, c("age", "sex", "hgb", "creat", "mspike", "ptime", "pstat", "futime", "death")])
dat <- dat[1:400, ]
dat$time <- ifelse(dat$pstat == 1, dat$ptime, dat$futime)
dat$status <- ifelse(dat$pstat == 1, 1, 2 * dat$death)
dat$event <- factor(dat$status, 0:2, c("censored", "pcm", "death"))
covariates <- c("age", "sex", "hgb", "creat", "mspike")
form <- Surv(time, event) ~ age + sex + hgb + creat + mspike

test_that("competing risks forest returns cumulative incidence functions", {
  rf <- ranger(form, dat, num.trees = 20)
  expect_is(rf, "ranger")
  expect_equal(rf$treetype, "Survival")
  expect_equal(rf$causes, c("pcm", "death"))
  expect_null(rf$chf)
  expect_equal(dim(rf$cif), c(nrow(dat), length(timepoints(rf)), 2))
  expect_equal(dimnames(rf$cif)[[3]], c("pcm", "death"))
  expect_equal(rf$survival, 1 - rf$cif[, , 1] - rf$cif[, , 2])
  expect_equal(timepoints(rf), sort(unique(dat$time[dat$status > 0])))
  expect_gt(rf$prediction.error, 0)
  expect_lt(rf$prediction.error, 0.5)
  expect_output(print(rf), "Competing risks, causes: +pcm, death")
})

test_that("cumulative incidence functions are valid", {
  rf <- ranger(form, dat, num.trees = 20)
  pred <- predict(rf, dat)
  expect_true(all(pred$cif >= 0 & pred$cif <= 1))
  expect_true(all(apply(pred$cif, c(1, 3), diff) >= -1e-12))
  expect_true(all(pred$survival >= -1e-12))
})

test_that("terminal nodes are Aalen-Johansen estimates", {
  ## Discrete times, such that all censoring times are event times
  set.seed(20)
  n <- 200
  dd <- data.frame(time = sample(1:10, n, replace = TRUE), status = sample(0:3, n, replace = TRUE), x = rnorm(n))
  rf <- ranger(Surv(time, factor(status)) ~ x, dd, num.trees = 1, replace = FALSE, sample.fraction = 1, 
               min.node.size = n)
  pred <- predict(rf, dd[1:2, ])
  aj <- summary(survfit(Surv(time, factor(status)) ~ 1, dd), times = timepoints(rf))$pstate
  expect_equal(unname(pred$cif[1, , ]), unname(aj[, -1]))
  expect_equal(pred$survival[1, ], aj[, 1])
})

test_that("all interfaces give the same competing risks forest", {
  rf1 <- ranger(form, dat, num.trees = 5, seed = 1)
  rf2 <- ranger(dependent.variable.name = "time", status.variable.name = "status", 
                data = dat[, c(covariates, "time", "status")], num.trees = 5, seed = 1)
  rf3 <- ranger(x = dat[, covariates], y = cbind(dat$time, dat$status), num.trees = 5, seed = 1)
  rf4 <- ranger(x = dat[, covariates], y = Surv(dat$time, dat$event), num.trees = 5, seed = 1)
  expect_equal(rf2$causes, c("1", "2"))
  expect_equal(unname(rf1$cif), unname(rf2$cif))
  expect_equal(unname(rf1$cif), unname(rf3$cif))
  expect_equal(rf1$cif, rf4$cif)
})

test_that("prediction works for competing risks", {
  rf <- ranger(form, dat, num.trees = 7)
  num.timepoints <- length(timepoints(rf))
  
  pred <- predict(rf, dat[1:10, ])
  expect_equal(dim(pred$cif), c(10, num.timepoints, 2))
  expect_equal(dim(pred$survival), c(10, num.timepoints))
  expect_equal(pred$causes, c("pcm", "death"))
  
  ## Single observation
  pred1 <- predict(rf, dat[1, ])
  expect_equal(dim(pred1$cif), c(1, num.timepoints, 2))
  expect_equal(pred1$cif[1, , ], pred$cif[1, , ])
  
  ## All trees
  pred.all <- predict(rf, dat[1:10, ], predict.all = TRUE)
  expect_equal(dim(pred.all$cif), c(10, num.timepoints, 2, 7))
  expect_equal(dim(pred.all$survival), c(10, num.timepoints, 7))
  expect_equal(apply(pred.all$cif, 1:3, mean), pred$cif)
  
  ## Terminal nodes
  nodes <- predict(rf, dat[1:10, ], type = "terminalNodes")
  expect_equal(dim(nodes$predictions), c(10, 7))
})

test_that("split of root node is the best split, competing risks", {
  set.seed(21)
  for (i in 1:12) {
    dat.split <- sim_split_data(n = c(20, 50, 100)[i %% 3 + 1], num.causes = 2 + i %% 2, 
                                censoring.rate = c(0.01, 0.5, 2)[i %% 3 + 1], ties = i > 6)
    if (max(dat.split$status) < 2) next
    for (splitrule in c("logrank", "brier")) {
      expect_equal(root_split(dat.split$x, dat.split$time, dat.split$status, splitrule), 
                   ref_best_split(dat.split$x, dat.split$time, dat.split$status, splitrule), 
                   info = paste(splitrule, i))
    }
  }
})

test_that("competing risks forest works with unordered factors and importance", {
  for (splitrule in c("logrank", "brier")) {
    for (ruf in c("ignore", "order", "partition")) {
      rf <- ranger(form, dat, num.trees = 5, splitrule = splitrule, respect.unordered.factors = ruf)
      expect_is(rf, "ranger")
    }
    rf <- ranger(form, dat, num.trees = 5, splitrule = splitrule, importance = "permutation")
    expect_length(rf$variable.importance, length(covariates))
    rf <- ranger(form, dat, num.trees = 5, splitrule = splitrule, importance = "impurity")
    expect_length(rf$variable.importance, length(covariates))
  }
})

test_that("brier splitting works for competing risks", {
  rf <- ranger(form, dat, num.trees = 20, splitrule = "brier")
  expect_equal(rf$splitrule, "brier")
  expect_equal(dim(rf$cif), c(nrow(dat), length(timepoints(rf)), 2))
  expect_true(all(rf$cif >= 0 & rf$cif <= 1, na.rm = TRUE))
  expect_lt(rf$prediction.error, 0.5)
  
  rf <- ranger(form, dat, num.trees = 5, splitrule = "brier", time.interest = 10)
  expect_equal(dim(rf$cif), c(nrow(dat), 10, 2))
})

test_that("competing risks forest works with time.interest", {
  rf <- ranger(form, dat, num.trees = 5, time.interest = 10)
  expect_equal(dim(rf$cif), c(nrow(dat), 10, 2))
})

test_that("log-rank splitting for competing risks depends on the causes", {
  ## Without ties in the event times. Same event times, other causes.
  dat1 <- dat
  dat1$time <- dat$time + seq(0, 0.5, length.out = nrow(dat))
  dat2 <- dat1
  dat2$event <- factor(ifelse(dat$status > 0, rep(1:2, length.out = nrow(dat)), 0), 0:2, levels(dat$event))
  
  ## A composite log-rank statistic of all causes would give the same trees
  rf1 <- ranger(form, dat1, num.trees = 5, seed = 5)
  rf2 <- ranger(form, dat2, num.trees = 5, seed = 5)
  expect_false(isTRUE(all.equal(rf1$forest$split.values, rf2$forest$split.values)))
})

test_that("log-rank splitting for competing risks finds opposite effects", {
  ## x1 increases the hazard of cause 1 and decreases the hazard of cause 2, no effect on the time to the first event
  set.seed(22)
  n <- 300
  x <- matrix(rbinom(n * 3, 1, 0.5), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  t.event <- rexp(n, 1)
  cause <- 1 + rbinom(n, 1, ifelse(x[, 1] == 1, 0.2, 0.8))
  t.cens <- rexp(n, 0.3)
  split <- root_split(x, pmin(t.event, t.cens), ifelse(t.event <= t.cens, cause, 0), "logrank")
  expect_equal(split$varID, 1)
  
  ## Not found if the causes are ignored
  split <- root_split(x, pmin(t.event, t.cens), as.numeric(t.event <= t.cens), "logrank")
  expect_lt(split$stat, 3)
  
  ## Brier splitting
  split <- root_split(x, pmin(t.event, t.cens), ifelse(t.event <= t.cens, cause, 0), "brier")
  expect_equal(split$varID, 1)
})

test_that("competing risks forest can be deforested", {
  rf <- ranger(form, dat, num.trees = 10)
  rf2 <- suppressWarnings(deforest(rf, which.trees = 1:5))
  expect_equal(rf2$num.trees, 5)
  expect_true(all(is.na(rf2$cif)))
  expect_equal(dim(predict(rf2, dat[1:3, ])$cif), c(3, length(timepoints(rf)), 2))
})

test_that("cause without events has zero cumulative incidence", {
  dd <- dat
  dd$status[dd$status == 2] <- 3
  rf <- ranger(x = dd[, covariates], y = cbind(dd$time, dd$status), num.trees = 5)
  expect_equal(rf$causes, c("1", "2", "3"))
  expect_true(all(rf$cif[, , 2] == 0))
  
  ## Factor status with levels without events
  dd$event <- factor(dd$status, 0:4, c("censored", "a", "b", "c", "d"))
  rf <- ranger(x = dd[, covariates], y = Surv(dd$time, dd$event), num.trees = 5)
  expect_equal(rf$causes, c("a", "b", "c"))
  expect_equal(dim(rf$cif), c(nrow(dd), length(timepoints(rf)), 3))
  expect_true(all(rf$cif[, , "b"] == 0))
})

test_that("errors for unsupported settings with competing risks", {
  for (splitrule in c("maxstat", "extratrees", "C")) {
    expect_error(ranger(form, dat, num.trees = 5, splitrule = splitrule), 
                 "Error: For competing risks only the 'logrank' and 'brier' splitrules are available\\.")
  }
  expect_error(ranger(form, dat, num.trees = 5, importance = "permutation", local.importance = TRUE), 
               "Error: Local \\(casewise\\) importance not available for competing risks\\.")
})
