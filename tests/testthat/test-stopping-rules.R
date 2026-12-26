# When a job may stop, and what it returns when its time runs out:
# #601, #666, #667, #626, #647, #589.
skip_under_memcheck()

.StopMcmc <- function(...) {
  args <- modifyList(
    list(nRuns = 1L, nCore = 1L, thin = 5L, minWarmup = 200L,
         maxWarmup = 200L, autoTune = FALSE, checkEvery = 100L, maxTime = 60),
    list(...)
  )
  do.call(MkPrimeMCMC, args)
}

.StopRun <- function(..., neomorphic = integer(0)) {
  allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), neomorphic = neomorphic,
               mcmc = .StopMcmc(...)),
    "maxWarmup"
  )
}

# --- #601 ---

test_that("checkEvery must be a whole interval or switch checks off (#601)", {
  for (bad in list(NA, NA_integer_, -1L, -1000, "1000", 0.5, Inf, c(10, 20))) {
    expect_error(MkPrimeMCMC(checkEvery = bad), "checkEvery")
  }
  expect_identical(MkPrimeMCMC(checkEvery = 1e3)$checkEvery, 1000L)
  expect_identical(MkPrimeMCMC(checkEvery = 0)$checkEvery, 0L)
  expect_null(MkPrimeMCMC(checkEvery = NULL)$checkEvery)
})

test_that("a stopping criterion needs convergence checks (#601)", {
  expect_error(MkPrimeMCMC(minEss = 100, checkEvery = 0), "minEss")
  expect_error(MkPrimeMCMC(maxRhat = 1.01, checkEvery = NULL), "maxRhat")
  expect_error(MkPrimeMCMC(minTreeEss = 100, checkEvery = 0L), "minTreeEss")

  # A criterion added after construction does not slip past.
  mcmc <- .StopMcmc(nIter = 300L, checkEvery = 0L)
  mcmc$minEss <- 2
  expect_error(
    allow_warning(RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = mcmc),
                  "maxWarmup"),
    "checkEvery"
  )
})

test_that("a run without criteria may switch checks off (#601)", {
  for (never in list(0L, NULL)) {
    mcmc <- .StopMcmc(nIter = 400L)
    mcmc["checkEvery"] <- list(never)
    res <- allow_warning(
      RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = mcmc), "maxWarmup"
    )
    expect_identical(res$stop_reason, "max_iter")
    expect_equal(nrow(res$samples), 40L)
  }
})

test_that("a resume that adds a criterion must also have checks (#601)", {
  ckp <- file.path(withr::local_tempdir(), "job.ckp")
  .StopRun(nIter = 400L, checkEvery = 0L, checkpointFile = ckp)
  expect_error(
    ResumeMkPrime(ckp, .mkp_test_pd(), mcmc = list(nIter = 5000L, minEss = 2)),
    "checkEvery"
  )
  res <- ResumeMkPrime(
    ckp, .mkp_test_pd(),
    mcmc = list(nIter = 5000L, minEss = 2, checkEvery = 100L)
  )
  expect_identical(res$stop_reason, "converged")
  expect_lt(res$actual_iter, 5000)
})

# --- #666 ---

test_that("a serial run does not count the same rows twice (#666)", {
  set.seed(666)
  # The check at the tenth row is the first that can be judged; the next ones
  # read the same ten.
  res <- .StopRun(nIter = 1e5, thin = 100L, checkEvery = 20L, minEss = 1)
  expect_identical(res$stop_reason, "converged")
  expect_gte(nrow(res$samples), 11L)
})

test_that("a resume does not count its last checked rows again (#666)", {
  ckp <- file.path(withr::local_tempdir(), "job.ckp")
  set.seed(6660)
  # Ends on the first check that can be judged.
  first <- .StopRun(nIter = 1200L, thin = 100L, checkEvery = 20L, minEss = 1,
                    checkpointFile = ckp)
  expect_equal(nrow(first$samples), 10L)
  expect_identical(readRDS(ckp)$runs[[1]]$convStreak, 1L)
  res <- ResumeMkPrime(ckp, .mkp_test_pd(), mcmc = list(nIter = 1e5))
  expect_identical(res$stop_reason, "converged")
  expect_gte(nrow(res$samples), 11L)
})

# `.RunSerialRuns()` from its cross-run phase, on runs that only count.
.CrossRunPhase <- function(mcmc, startIters, ...) {
  runs <- lapply(startIters, function(i) list(actual_iter = i - 1L))
  .RunSerialRuns(NULL, NULL, mcmc, runs, NULL, NULL, NULL, 0L, 0L,
                 logFilePaths = c("a", "b", "c")[seq_along(runs)],
                 convWindowSize = 0L, treeFilePaths = NULL,
                 startIters = startIters, startPhase = 2L, ...)
}

test_that("the cross-run phase does not count the same rows twice (#666)", {
  counter <- new.env()
  counter$checks <- 0L
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, initialState, ...,
                                    startIter) {
      initialState$actual_iter <- startIter + 999L
      initialState$stop_reason <- "max_iter"
      initialState
    },
    .CheckConvergenceFromLogs = function(...) {
      counter$checks <- counter$checks + 1L
      # Rows arrive every 3000 iterations, so on every third check.
      last <- 3000 * (1 + (counter$checks - 1L) %/% 3L)
      row <- matrix(0, 1L, 1L, dimnames = list(last, "tree_length"))
      list(converged = TRUE, maxRhat = 1, perRunSamples = list(row, row))
    }
  )
  out <- .CrossRunPhase(
    list(nRuns = 2L, nIter = Inf, checkEvery = 1000L, maxRhat = 1.01),
    c(3001L, 3001L)
  )
  expect_identical(out$stopReason, "converged")
  expect_identical(counter$checks, 4L)
})

# --- #667 ---

.WriteLog667 <- function(columns) {
  file <- tempfile(fileext = ".log")
  rows <- data.frame(Sample = seq_along(columns[[1]]), columns)
  write.table(rows, file, sep = "\t", quote = FALSE, row.names = FALSE)
  file
}

test_that("a parameter frozen in one run blocks minEss (#667)", {
  set.seed(667)
  n <- 400L
  Log <- function(rate) {
    .WriteLog667(list(log_posterior = rnorm(n), tree_length = rnorm(n),
                      rate_log_sd = rate))
  }
  moving <- Log(rnorm(n))
  frozen <- Log(rep(0.1, n))
  on.exit(unlink(c(moving, frozen)), add = TRUE)
  cols <- c("log_posterior", "tree_length", "rate_log_sd")
  mcmc <- list(minEss = 200)

  expect_true(
    .CheckConvergenceFromLogs(c(moving, moving), cols, mcmc)$converged
  )
  check <- .CheckConvergenceFromLogs(c(moving, frozen), cols, mcmc)
  expect_identical(check$minEss, NA_real_)
  expect_identical(names(which(is.na(check$ess))), "rate_log_sd")
  expect_false(check$converged)
  # A column that no move updates is constant by design.
  mcmc$fixedCols <- "rate_log_sd"
  expect_true(
    .CheckConvergenceFromLogs(c(moving, frozen), cols, mcmc)$converged
  )
})

test_that("a parameter the model holds constant does not block (#667)", {
  set.seed(6670)
  # `p` and `rate_neo` have nothing to act on without transformational
  # characters.
  res <- .StopRun(nRuns = 2L, nIter = 2e4, minEss = 5, maxRhat = 2,
                  neomorphic = 1:2)
  expect_true("p" %in% res$mcmc$fixedCols)
  expect_length(unique(res$samples[, "p"]), 1L)
  expect_identical(res$stop_reason, "converged")
})

# --- #626 ---

test_that("no further run is extended once maxTime is spent (#626)", {
  ran <- integer(0)
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, initialState, moves,
                                    tipLabels, runIdx, ..., startIter) {
      ran <<- c(ran, runIdx)
      # Spends the budget in the third epoch.
      if (length(ran) == 7L) Sys.sleep(1.1)
      initialState$actual_iter <- startIter + 999L
      initialState$stop_reason <- "max_iter"
      initialState
    },
    .CheckConvergenceFromLogs = function(...) NULL
  )
  out <- .CrossRunPhase(
    list(nRuns = 3L, nIter = Inf, checkEvery = 1000L, maxRhat = 1.01,
         maxTime = 1),
    c(1001L, 1001L, 1001L)
  )
  expect_identical(out$stopReason, "max_time")
  expect_identical(ran, c(1:3, 1:3, 1L))
  # Every run comes back, at the length it reached.
  expect_equal(vapply(out$runs, `[[`, 0, "actual_iter"), c(4000, 3000, 3000))
  expect_equal(out$actualIter, 4000)
})

test_that("the shortest run is extended first (#626)", {
  ran <- integer(0)
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, initialState, moves,
                                    tipLabels, runIdx, ..., startIter) {
      ran <<- c(ran, runIdx)
      Sys.sleep(0.2)
      initialState$actual_iter <- startIter + 999L
      initialState$stop_reason <- "max_time"
      initialState
    },
    .CheckConvergenceFromLogs = function(...) NULL
  )
  # Resumes that each have time for one run must not all go to run 1.
  .CrossRunPhase(
    list(nRuns = 3L, nIter = Inf, checkEvery = 1000L, maxRhat = 1.01,
         maxTime = 0.1),
    c(3001L, 2001L, 1001L)
  )
  expect_identical(ran, 3L)
})

# --- #589 ---

test_that("a resume out of time in run 1 keeps the other runs' samples (#589)", {
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "job.ckp")
  set.seed(589)
  first <- .StopRun(nRuns = 2L, nIter = 600L, maxRhat = 1 + 1e-12,
                    checkpointFile = ckp,
                    logFile = file.path(dir, "job.log"))
  run2 <- ReadMkLog(first$logFile[2])
  # As a parallel job leaves its checkpoint: no serial phase recorded.
  saved <- readRDS(ckp)
  saved$serialPhase <- NULL
  saveRDS(saved, ckp)

  expect_warning(
    res <- ResumeMkPrime(ckp, .mkp_test_pd(),
                         mcmc = list(nIter = 1e8, minEss = 1e6, maxTime = 0.3)),
    "during run 1 of 2"
  )
  expect_identical(res$stop_reason, "max_time")
  expect_equal(res$nRuns, 2L)
  expect_length(res$logFile, 2L)
  expect_equal(res$per_run[[2]]$saved_idx, nrow(run2))
  expect_length(res$per_run[[2]]$trees, nrow(run2))
  expect_identical(ReadMkLog(res$logFile[2]), run2)
  expect_equal(nrow(res$dropped_runs), 0L)
})

test_that("time that runs out between runs costs no samples either (#589)", {
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, initialState, ...) {
      Sys.sleep(0.2)
      initialState$actual_iter <- 1500L
      initialState$stop_reason <- "converged"
      initialState
    }
  )
  runs <- list(list(actual_iter = 500L), list(actual_iter = 2000L),
               list(saved_idx = NULL))
  expect_warning(
    out <- .RunSerialRuns(
      NULL, NULL, list(nRuns = 3L, nIter = Inf, maxRhat = 1.01, maxTime = 0.1),
      runs, NULL, NULL, NULL, 0L, 0L, logFilePaths = c("a", "b", "c"),
      convWindowSize = 0L, treeFilePaths = NULL
    ),
    "after 1 of 3 runs"
  )
  expect_identical(out$stopReason, "max_time")
  expect_length(out$runs, 3L)
  expect_identical(out$runs[[2]], runs[[2]])
  expect_equal(out$actualIter, 2000)
})

test_that("a maxRhat job records the runs its time did not reach (#589)", {
  set.seed(5890)
  expect_warning(
    expect_warning(
      res <- .StopRun(nRuns = 3L, nIter = 1e8, maxRhat = 1.01, minEss = 1e6,
                      maxTime = 0.5),
      "during run 1 of 3"
    ),
    "never started"
  )
  expect_identical(res$stop_reason, "max_time")
  expect_identical(res$dropped_runs$run, 2:3)
  expect_identical(res$dropped_runs$reason, rep("unstarted", 2))
  expect_gt(nrow(res$samples), 0L)
})

# --- #647 ---

test_that("a job verdict holds only for the same demands or fewer (#647)", {
  mcmc <- list(nIter = 5000L, minEss = 100, maxRhat = 1.05, minTreeEss = NULL,
               nRuns = 2L)
  verdict <- .JobVerdict("converged", list(1, 2), mcmc)
  Holds <- function(...) {
    .JobStillConverged(verdict, modifyList(mcmc, list(...)))
  }
  expect_true(Holds())
  expect_true(Holds(minEss = 50, maxRhat = 1.1, nIter = 4000L))
  expect_true(Holds(minEss = NULL))
  expect_false(Holds(minEss = 101))
  expect_false(Holds(maxRhat = 1.04))
  expect_false(Holds(minTreeEss = 10))
  expect_false(Holds(nIter = 5001L))
  expect_false(Holds(nIter = Inf))
  # Without criteria the job runs to nIter.
  expect_false(Holds(minEss = NULL, maxRhat = NULL))
  expect_false(.JobStillConverged(NULL, mcmc))

  expect_null(.JobVerdict("max_time", list(1, 2), mcmc))
  # A run that was lost is owed another launch.
  expect_null(.JobVerdict("converged", list(1), mcmc))
})
