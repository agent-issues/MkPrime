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
