# Parallel jobs that lose a run: the survivors keep their own logs (#690).

.ShortJob <- function(...) {
  settings <- list(
    nIter = 3000L, thin = 5L, treeThin = 5L, maxWarmup = 200L,
    minWarmup = 200L, autoTune = FALSE, checkEvery = 200L, plotEvery = 200L,
    pollInterval = 1L, maxTime = 25
  )
  given <- list(...)
  settings[names(given)] <- given
  do.call(MkPrimeMCMC, settings)
}

# Every draw's `tree_length` is the length of the tree sampled with it.
.ExpectPaired <- function(perRun, samples = perRun$samples) {
  expect_gt(nrow(samples), 0L)
  expect_equal(
    unname(samples[, "tree_length"]),
    vapply(perRun$trees, function(tr) sum(tr$edge.length), 0),
    tolerance = 1e-5
  )
}

test_that("runs that outlive the first keep their own logs (#690)", {
  skip_without_workers()
  local_time_limit(60)
  set.seed(690)
  res <- allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 3L, nCore = 3L, progressFn = .KillRuns(1L, 1000L)
    )),
    "Run 1 produced no result|maxWarmup"
  )
  expect_identical(res$dropped_runs$run, 1L)
  expect_length(res$per_run, 2L)
  for (r in res$per_run) .ExpectPaired(r)
  expect_equal(nrow(res$samples), length(res$trees))

  # A burn-in longer than the dead run leaves both survivors in the pool.
  nEach <- nrow(res$per_run[[2]]$samples)
  burnt <- .PostBurninData(SetBurnin(res, nEach - 50L))
  expect_equal(nrow(burnt$samples), 100L)
})

test_that("runs either side of a dropped one keep their own logs (#690)", {
  skip_without_workers()
  local_time_limit(60)
  dir <- withr::local_tempdir()
  logFile <- file.path(dir, "job.log")
  set.seed(6902)
  res <- allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 3L, nCore = 3L, logFile = logFile,
      progressFn = .KillRuns(2L, 1000L)
    )),
    "Run 2 produced no result|maxWarmup"
  )
  expect_identical(res$dropped_runs$run, 2L)
  expect_identical(basename(res$logFile), c("job_1.log", "job_3.log"))
  for (i in seq_along(res$per_run)) {
    .ExpectPaired(res$per_run[[i]], ReadMkLog(res$logFile[i]))
  }
})

test_that("a run that never started is reported by its own number (#690)", {
  run <- list(chain_accept = list(c(nni = 1)), chain_propose = list(c(nni = 2)))
  mcmc <- list(nChains = 1L, nRuns = 3L, warmup = 0L, thin = 1L, treeThin = 1L)
  # Run 1 was dropped before the result was built.
  expect_warning(
    res <- .BuildResult(
      list(c(run, run_index = 2L), c(run, run_index = 3L)), model = NULL,
      mkd = NULL, mcmc = mcmc, paramNames = "tree_length",
      logFilePaths = c("a", "b"), actualIter = 0L, stopReason = "cancelled"
    ),
    "never started sampling: 2 and 3"
  ) |>
    expect_warning("No runs produced output")
  expect_identical(res$dropped_runs$run, 2:3)
})
