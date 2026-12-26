# Calling a converged parallel job again (#647).
skip_under_memcheck()

.Rerun647 <- function(dir, ...) {
  args <- modifyList(
    list(nRuns = 2L, nCore = 2L, nIter = 1e7, thin = 5L, minWarmup = 200L,
         maxWarmup = 200L, autoTune = FALSE, checkEvery = 100L, minEss = 20,
         maxRhat = 1.5, pollInterval = 1L, maxTime = 60,
         logFile = file.path(dir, "job.log")),
    list(...)
  )
  allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(),
               mcmc = do.call(MkPrimeMCMC, args)),
    "maxWarmup"
  )
}

test_that("a converged parallel job is returned as it was (#647)", {
  skip_without_workers()
  local_time_limit(120)
  dir <- withr::local_tempdir()
  set.seed(647)
  first <- .Rerun647(dir)
  expect_identical(first$stop_reason, "converged")
  logs <- tools::md5sum(first$logFile)
  RunReasons <- function(res) vapply(res$per_run, `[[`, "", "stop_reason")
  # Why the runs' own records cannot say that the job converged.
  expect_true("cancelled" %in% RunReasons(first))

  for (nCore in 2:1) {
    again <- .Rerun647(dir, nCore = nCore)
    expect_identical(again$stop_reason, "converged")
    expect_identical(tools::md5sum(again$logFile), logs)
    expect_identical(again$nSamples, first$nSamples)
    expect_equal(again$actual_iter, first$actual_iter)
    expect_true(isTRUE(all.equal(again$trees, first$trees)))
    expect_identical(RunReasons(again), RunReasons(first))
  }
  expect_length(list.files(dir, "[.]lock$"), 0L)

  # With its samples lost, the job must draw more.
  unlink(first$logFile)
  expect_warning(lost <- .Rerun647(dir), "previous samples unavailable")
  expect_gt(nrow(lost$samples), 0L)
})

test_that("a converged parallel job continues if asked for more (#647)", {
  skip_without_workers()
  local_time_limit(180)
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "job.ckp")
  set.seed(6470)
  first <- .Rerun647(dir)
  expect_identical(first$stop_reason, "converged")

  stricter <- .Rerun647(dir, minEss = 21)
  expect_identical(stricter$stop_reason, "converged")
  expect_gt(stricter$nSamples, first$nSamples)
  expect_identical(readRDS(ckp)$verdict$minEss, 21)

  longer <- .Rerun647(dir, minEss = 21, nIter = 2e7)
  expect_gt(longer$nSamples, stricter$nSamples)

  # A checkpoint from before verdicts were saved resumes.
  saved <- readRDS(ckp)
  saved$verdict <- NULL
  saveRDS(saved, ckp)
  unrecorded <- .Rerun647(dir, minEss = 21, nIter = 2e7)
  expect_gt(unrecorded$nSamples, longer$nSamples)
})
