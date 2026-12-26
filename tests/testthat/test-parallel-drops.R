# Parallel jobs that lose a run: the survivors keep their own logs (#690), are
# still judged for convergence (#587), and the loss outlasts a resume (#648).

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

test_that("surviving runs are judged once a worker dies (#587)", {
  skip_without_workers()
  local_time_limit(60)
  set.seed(587)
  # Run 2 dies in warmup, before it logs a sample.
  res <- allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 3L, nCore = 3L, nIter = Inf, minEss = 20, maxRhat = 2,
      maxTime = 15, progressFn = .KillRuns(2L)
    )),
    "Run 2 produced no result|maxWarmup"
  )
  expect_identical(res$stop_reason, "converged")
  expect_identical(res$dropped_runs$run, 2L)
  expect_length(res$per_run, 2L)
})

test_that("a lost run's iterations do not hold back the next check (#587)", {
  skip_without_workers()
  local_time_limit(60)
  realCheck <- .CheckConvergenceFromLogs
  realStreak <- .ConvergenceStreak
  nCompared <- 0L
  fresh <- logical(0)
  # The survivors, and only they, converge.
  local_mocked_bindings(
    .CheckConvergenceFromLogs = function(logFilePaths, ...) {
      nCompared <<- length(logFilePaths)
      check <- realCheck(logFilePaths, ...)
      if (!is.null(check)) check$converged <- nCompared == 2L
      check
    },
    .ConvergenceStreak = function(streak, met, isFresh) {
      if (nCompared == 2L) fresh <<- c(fresh, isFresh)
      realStreak(streak, met, isFresh)
    }
  )
  set.seed(5874)
  res <- allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 3L, nCore = 3L, nIter = Inf, maxRhat = 1.01,
      progressFn = .KillRuns(2L, 10000L)
    )),
    "Run 2 produced no result|maxWarmup|incomplete final row"
  )
  expect_true(fresh[1])
  expect_identical(res$stop_reason, "converged")
})

test_that("an unbounded job ends once R-hat can never be judged (#587)", {
  skip_without_workers()
  local_time_limit(60)
  cancelFile <- withr::local_tempfile()
  # Frees a job that would otherwise never end.
  guard <- callr::r_bg(function(file) {
    Sys.sleep(20)
    file.create(file)
  }, list(cancelFile))
  withr::defer(guard$kill())
  set.seed(5871)
  warns <- testthat::capture_warnings(
    res <- RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 2L, nCore = 2L, nIter = Inf, maxTime = NULL, maxRhat = 1.01,
      cancelFile = cancelFile, progressFn = .KillRuns(2L)
    ))
  )
  expect_false(file.exists(cancelFile))
  expect_match(warns, "maxRhat.+can no longer be", all = FALSE)
  expect_false(res$stop_reason %in% c("converged", "cancelled"))
  # The run that lived is returned.
  expect_gt(res$nSamples, 0L)
  expect_identical(res$dropped_runs$run, 2L)
})

test_that("a lone survivor carries on to a limit that will end it (#587)", {
  skip_without_workers()
  local_time_limit(60)
  set.seed(5873)
  warns <- testthat::capture_warnings(
    res <- RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 2L, nCore = 2L, nIter = Inf, maxTime = 10, maxRhat = 1.01,
      progressFn = .KillRuns(2L)
    ))
  )
  expect_match(warns, "The job will stop only at", all = FALSE)
  expect_identical(res$stop_reason, "max_time")
})

test_that("a lone survivor stuck on one topology ends the job (#587)", {
  skip_without_workers()
  skip_if_not_installed("TreeDist")
  local_time_limit(60)
  # Every character is congruent with one tree, on which each run settles.
  tree <- BalancedTree(6)
  splits <- as.logical(as.Splits(tree))
  mat <- t(splits[rep_len(seq_len(nrow(splits)), 160L), ]) * 1L
  rownames(mat) <- TipLabels(tree)
  set.seed(5872)
  warns <- testthat::capture_warnings(
    res <- RunMkPrime(MatrixToPhyDat(mat), mcmc = .ShortJob(
      nRuns = 2L, nCore = 2L, nIter = Inf, minTreeEss = 50,
      progressFn = .KillRuns(2L)
    ))
  )
  expect_identical(res$stop_reason, "single_topology")
  expect_match(warns, "only run to survive", all = FALSE)
})

test_that("a resume records the runs it drops (#648)", {
  skip_without_workers()
  local_time_limit(60)
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "job.ckp")
  allowed <- "Run 3 produced no result|maxWarmup"
  set.seed(648)
  allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 3L, nCore = 3L, nIter = 1000L, checkpointFile = ckp
    )),
    allowed
  )
  res <- allow_warning(
    ResumeMkPrime(ckp, .mkp_test_pd(), mcmc = list(
      nIter = 3000L, progressFn = .KillRuns(3L, 2000L)
    )),
    allowed
  )
  expect_length(res$per_run, 2L)
  expect_identical(res$dropped_runs$run, 3L)
  expect_identical(res$dropped_runs$reason, "errored")
  capture.output(shown <- testthat::capture_messages(print(res)))
  expect_match(shown, "run 3 \\(errored\\)", all = FALSE)

  # Launched again and left alone, it is no longer dropped.
  res <- allow_warning(
    ResumeMkPrime(ckp, .mkp_test_pd(),
                  mcmc = list(nIter = 3500L, progressFn = NULL)),
    allowed
  )
  expect_equal(nrow(res$dropped_runs), 0L)
  expect_length(res$per_run, 3L)
})

test_that("a run dropped before the checkpoint stays on record (#648)", {
  skip_without_workers()
  local_time_limit(60)
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "job.ckp")
  allowed <- paste0("Run 3 produced no result|maxWarmup|maxTime|",
                    "never be met|never started")
  set.seed(6481)
  # Run 3 dies before its first checkpoint, so it has no samples to return.
  allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 3L, nCore = 3L, nIter = 2000L, checkpointFile = ckp,
      maxRhat = 1.0001, plotEvery = 50L, progressFn = .KillRuns(3L)
    )),
    allowed
  )
  # The time runs out during run 1, so a serial resume never reaches run 3.
  res <- allow_warning(
    ResumeMkPrime(ckp, .mkp_test_pd(), mcmc = list(
      nIter = 1e7, minEss = 1e6, maxTime = 3, nCore = 1L, progressFn = NULL
    )),
    allowed
  )
  expect_identical(res$stop_reason, "max_time")
  expect_identical(
    res$dropped_runs$reason[res$dropped_runs$run == 3L], "errored"
  )
  expect_length(res$per_run, 2L)
})

test_that("a lost run that a resume does not reach keeps its samples (#589)", {
  skip_without_workers()
  local_time_limit(60)
  ckp <- file.path(withr::local_tempdir(), "job.ckp")
  allowed <- "Run 3 produced no result|maxWarmup|maxTime|never be met"
  set.seed(5891)
  allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = .ShortJob(
      nRuns = 3L, nCore = 3L, nIter = 2000L, checkpointFile = ckp,
      maxRhat = 1.0001, progressFn = .KillRuns(3L, 1000L)
    )),
    allowed
  )
  held <- readRDS(ckp)$runs[[3]]$saved_idx
  expect_gt(held, 0L)
  res <- allow_warning(
    ResumeMkPrime(ckp, .mkp_test_pd(), mcmc = list(
      nIter = 1e7, minEss = 1e6, maxTime = 1, nCore = 1L, progressFn = NULL
    )),
    allowed
  )
  expect_length(res$per_run, 3L)
  expect_identical(res$per_run[[3]]$saved_idx, held)
  .ExpectPaired(res$per_run[[3]])
  expect_equal(nrow(res$dropped_runs), 0L)
  expect_length(list.files(dirname(ckp), "[.]lock$"), 0L)
})
