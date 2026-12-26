# Parallel jobs with more runs than cores (#644), and the random streams that
# launches draw on (#581).

.QueueJob <- function(...) {
  set.seed(644)
  mat <- matrix(sample(0:1, 7 * 20, TRUE), 7, 20,
                dimnames = list(paste0("t", 1:7), NULL))
  allow_warning(
    RunMkPrime(MatrixToPhyDat(mat), mcmc = MkPrimeMCMC(
      nRuns = 3L, nCore = 2L, nIter = Inf, thin = 5L, treeThin = 5L,
      maxWarmup = 500L, minWarmup = 500L, autoTune = FALSE, checkEvery = 500L,
      pollInterval = 1L, ...
    )),
    "maxWarmup|never launched"
  )
}

test_that("queued runs launch, and the job converges, under maxRhat (#644)", {
  skip_without_workers()
  local_time_limit(60)
  # Lax criteria: what is tested is that every run gets to be compared.
  res <- .QueueJob(minEss = 4, maxRhat = 3, maxTime = 28)
  expect_identical(res$stop_reason, "converged")
  expect_equal(nrow(res$dropped_runs), 0L)
  expect_length(res$per_run, 3L)
  for (r in res$per_run) expect_gte(nrow(r$samples), 10L)
})

test_that("a run that yields its core carries on from where it was (#644)", {
  skip_without_workers()
  local_time_limit(60)
  ckp <- file.path(withr::local_tempdir(), "job.ckp")
  local_mocked_bindings(.TurnOver = function(now, turnStarts, ...) {
    !is.na(turnStarts)
  })
  res <- .QueueJob(maxRhat = 1 + 1e-9, maxTime = 20, checkpointFile = ckp)
  expect_identical(res$stop_reason, "max_time")
  expect_length(res$per_run, 3L)
  expect_gt(max(vapply(readRDS(ckp)$runs, `[[`, 0L, "n_launches")), 1L)
  for (r in res$per_run) {
    expect_identical(unique(diff(as.integer(rownames(r$samples)))), 5L)
    expect_equal(unname(r$samples[, "tree_length"]),
                 vapply(r$trees, function(tr) sum(tr$edge.length), 0),
                 tolerance = 1e-5)
  }
})

test_that("a turn lengthens with the time a run has sampled (#644)", {
  # Three runs: not yet sampling; on its first turn; on a later one.
  Over <- function(now) .TurnOver(now, c(NA, 10, 210), c(NA, 10, 10), 2)
  expect_identical(Over(19), c(FALSE, FALSE, FALSE))
  expect_identical(Over(20), c(FALSE, TRUE, FALSE))
  expect_identical(Over(310), c(FALSE, TRUE, TRUE))
})

test_that("generating streams advances the generator it drew on (#581)", {
  withr::local_preserve_seed()
  oldKind <- RNGkind()
  set.seed(581)
  first <- .GenerateRNGStreams(3L)
  second <- .GenerateRNGStreams(3L)
  expect_length(unique(c(first, second)), 6L)
  expect_identical(RNGkind(), oldKind)

  # A session that has drawn nothing stays unseeded.
  rm(".Random.seed", envir = globalenv())
  .GenerateRNGStreams(1L)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  expect_identical(RNGkind(), oldKind)
})

test_that("a resubmitted script does not repeat a run's streams (#581)", {
  skip_without_workers()
  local_time_limit(60)
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "job.ckp")
  seeds <- list()
  realBg <- callr::r_bg
  local_mocked_bindings(r_bg = function(func, args = list(), ...) {
    seeds[[length(seeds) + 1L]] <<- args$seed
    realBg(func, args, ...)
  }, .package = "callr")

  allow_warning(
    RunMkPrime(.mkp_test_pd(), .mkp_test_tree(), mcmc = MkPrimeMCMC(
      nRuns = 2L, nCore = 2L, nIter = 400L, thin = 5L, maxWarmup = 200L,
      minWarmup = 200L, autoTune = FALSE, checkEvery = 100L, pollInterval = 1L,
      maxTime = 20, checkpointFile = ckp
    )),
    "maxWarmup"
  )
  # Each submission of the script sets the same seed.
  for (nIter in c(500L, 600L)) {
    set.seed(1)
    ResumeMkPrime(ckp, .mkp_test_pd(), mcmc = list(nIter = nIter))
  }
  expect_length(seeds, 6L)
  expect_length(unique(seeds), 6L)
})
