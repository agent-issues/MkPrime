# Job-level stop rules: a parallel run's tree ESS tier (#504), the serial
# cross-run phase and sequential stop reason (#505), and convergence
# housekeeping (#506).

.IidRun <- function(n, nTip, seed) {
  set.seed(seed)
  list(
    samples = matrix(rnorm(2L * n), n, 2L,
                     dimnames = list(NULL, c("tree_length", "rate_log_sd"))),
    saved_idx = n,
    tree_samples = lapply(seq_len(n), function(i) {
      ape::rtree(nTip, rooted = FALSE)
    }),
    tree_saved_idx = n
  )
}

# A two-run posterior whose `rate_log_sd` is constant in both runs.
.ConstantColumnPosterior <- function(fixedCols = character(0)) {
  set.seed(5060)
  n <- 300L
  PerRun <- function() {
    s <- matrix(c(rnorm(n), rnorm(n), rep(0.4, n)), n, 3L,
                dimnames = list(NULL, c("log_posterior", "tree_length",
                                        "rate_log_sd")))
    list(samples = s, trees = NULL)
  }
  perRun <- list(PerRun(), PerRun())
  structure(
    list(samples = rbind(perRun[[1]]$samples, perRun[[2]]$samples),
         per_run = perRun, nRuns = 2L, burnin = 0L,
         mcmc = list(fixedCols = fixedCols)),
    class = "MkPosterior"
  )
}

test_that("a parallel run reaches the fine tree ESS tier under maxRhat (#504)", {
  skip_if_not_installed("TreeDist")
  run <- .IidRun(2000L, 12L, 5040)
  verdictFile <- tempfile()
  on.exit(unlink(verdictFile), add = TRUE)
  # A worker sees the job's maxRhat but only its own run.
  mcmc <- list(minEss = 100, maxRhat = 1.01, minTreeEss = 700)
  check <- .CheckConvergence(list(run), colnames(run$samples), mcmc,
                             essRuns = 2L)
  expect_identical(check$treeEssPrecision, "fine")
  expect_gte(check$treeEss, 700)
  # maxRhat still stops the worker from stopping itself...
  expect_false(check$converged)
  # ...but its tree verdict lets the parent stop.
  .WriteTreeVerdict(verdictFile, check, mcmc, 1000L)
  expect_true(.ReadTreeVerdicts(verdictFile))
})

test_that("parallel runs under maxRhat stop once their tree ESS is met (#504)", {
  skip_slow_tests()
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if_not_installed("TreeDist")
  skip_if(requireNamespace("pkgload", quietly = TRUE) &&
            isTRUE(pkgload::is_dev_package("MkPrime")),
          "callr workers need the installed package")
  set.seed(504)
  mat <- matrix(sample(0:1, 6 * 2, TRUE), 6, 2,
                dimnames = list(paste0("t", 1:6), NULL))
  setTimeLimit(elapsed = 300, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf, transient = TRUE), add = TRUE)
  res <- RunMkPrime(MatrixToPhyDat(mat),
    mcmc = MkPrimeMCMC(nRuns = 2L, nCore = 2L, nIter = 1e7, minEss = 5,
                       maxRhat = 5, minTreeEss = 700, pollInterval = 1L,
                       maxTime = 150))
  expect_identical(res$stop_reason, "converged")
})

test_that("serial runs reach the cross-run check with their tree ESS (#505)", {
  skip_if_not_installed("TreeDist")
  runs <- list(.IidRun(60L, 8L, 1), .IidRun(60L, 8L, 2))
  expect_true(.CrossRunTreesMet(runs, list(minTreeEss = NULL)))
  expect_true(.CrossRunTreesMet(runs, list(minTreeEss = 10)))
  expect_false(.CrossRunTreesMet(runs, list(minTreeEss = 5000)))
  # Runs stuck on one shared topology agree.
  tree <- ape::rtree(8L, rooted = FALSE)
  stuck <- lapply(runs, function(r) {
    r$tree_samples <- rep(list(tree), 60L)
    r
  })
  expect_true(.CrossRunTreesMet(stuck, list(minTreeEss = 5000)))
})

test_that("the serial cross-run phase does not stop short of minTreeEss (#505)", {
  skip_if_not_installed("TreeDist")
  realRun <- .RunMkPrimeSingleRun
  realTreesMet <- .CrossRunTreesMet
  treeChecks <- 0L
  # The first pass stops each run early, as a run that converges does, so the
  # cross-run phase extends them.
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, ...) {
      if (is.null(mcmc$maxRhat) && !is.null(mcmc$minEss)) {
        mcmc$nIter <- 500L
      }
      realRun(mkd, model, mcmc, ...)
    },
    .CrossRunTreesMet = function(...) {
      treeChecks <<- treeChecks + 1L
      realTreesMet(...)
    }
  )
  set.seed(5050)
  # Enough tips that no run settles on one topology.
  mat <- matrix(sample(0:1, 10 * 4, TRUE), 10, 4,
                dimnames = list(paste0("t", 1:10), NULL))
  setTimeLimit(elapsed = 120, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf, transient = TRUE), add = TRUE)
  res <- allow_warning(RunMkPrime(MatrixToPhyDat(mat),
    mcmc = MkPrimeMCMC(nRuns = 2L, nCore = 1L, nIter = 2000L, thin = 5L,
                       maxWarmup = 200L, minWarmup = 200L, autoTune = FALSE,
                       checkEvery = 200L, minEss = 2, maxRhat = 10,
                       minTreeEss = 5000, maxTime = 60)),
    "maxWarmup|single topology|can never be met")
  # The scalars passed, so only minTreeEss held the job back.
  expect_gt(treeChecks, 0L)
  expect_identical(res$stop_reason, "max_iter")
})

test_that("a sequential job's stop reason comes from every run (#505)", {
  realRun <- .RunMkPrimeSingleRun
  reasons <- c("max_iter", "converged")
  calls <- 0L
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(...) {
      calls <<- calls + 1L
      r <- realRun(...)
      r$stop_reason <- reasons[calls]
      r
    }
  )
  set.seed(5051)
  res <- allow_warning(RunMkPrime(.mkp_test_pd(), .mkp_test_tree(),
    mcmc = MkPrimeMCMC(nRuns = 2L, nCore = 1L, nIter = 400L, thin = 5L,
                       maxWarmup = 200L, minWarmup = 200L, autoTune = FALSE,
                       checkEvery = 100L, maxTime = 30)),
    "maxWarmup")
  expect_identical(res$stop_reason, "max_iter")
})

test_that("post-hoc diagnostics do not hide a constant gate column (#506)", {
  expect_warning(diag <- ConvergenceDiagnostics(.ConstantColumnPosterior()),
                 "rate_log_sd")
  expect_true(is.na(diag$minEss))
  expect_true(is.na(diag$maxRhat))
  # A column that no move updates is exempt.
  fixed <- ConvergenceDiagnostics(.ConstantColumnPosterior("rate_log_sd"))
  expect_true(is.finite(fixed$minEss))
  expect_true(is.finite(fixed$maxRhat))
})

test_that("post-hoc tree ESS does not hide a run stuck on one topology (#506)", {
  skip_if_not_installed("TreeDist")
  posterior <- .ConstantColumnPosterior("rate_log_sd")
  moving <- .IidRun(100L, 8L, 5061)$tree_samples
  stuck <- rep(list(moving[[1]]), 100L)
  posterior$per_run[[1]]$trees <- structure(moving, class = "multiPhylo")
  posterior$per_run[[2]]$trees <- structure(stuck, class = "multiPhylo")
  expect_warning(diag <- ConvergenceDiagnostics(posterior, trees = TRUE),
                 "run 2 has no pseudo-ESS.+single topology")
  expect_true(is.na(diag$treeEss[["medianPseudoESS"]]))
  # Runs that settled on one shared topology agree.
  posterior$per_run[[1]]$trees <- posterior$per_run[[2]]$trees
  expect_no_warning(diag <- ConvergenceDiagnostics(posterior, trees = TRUE))
})

test_that("parallel freshness is counted in iterations, not rows (#506)", {
  # Each run's log rows, named by iteration; thin has adapted from 5 to 50.
  Rows <- function(iters) {
    matrix(0, length(iters), 1L, dimnames = list(iters, "tree_length"))
  }
  logs <- list(Rows(seq(50, 1000, by = 50)), Rows(seq(50, 1000, by = 50)))
  expect_identical(.LogIterations(logs), 2000)
  expect_identical(.LogIterations(list(Rows(seq(50, 600, by = 50)), logs[[1]])),
                   1600)
})

test_that("a resume with new criteria earns its streak afresh (#506)", {
  mcmc <- list(minEss = 100, maxRhat = 1.01, minTreeEss = NULL)
  r <- list(convStreak = 1L, streak_criteria = .StreakCriteria(mcmc))
  expect_identical(.ResumedStreak(r, mcmc), 1L)
  expect_identical(.ResumedStreak(r, modifyList(mcmc, list(minEss = 500))), 0L)
  expect_identical(
    .ResumedStreak(r, modifyList(mcmc, list(minTreeEss = 200))), 0L
  )
  # A run from before criteria were recorded cannot show they still hold.
  expect_identical(.ResumedStreak(list(convStreak = 1L), mcmc), 0L)
  expect_identical(.ResumedStreak(list(), mcmc), 0L)
})

test_that("a run carries its sampling time for the ETA (#506)", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  set.seed(5062)
  res <- allow_warning(RunMkPrime(.mkp_test_pd(), .mkp_test_tree(),
    mcmc = MkPrimeMCMC(nRuns = 1L, nIter = 600L, thin = 5L,
                       maxWarmup = 200L, minWarmup = 200L, autoTune = FALSE,
                       checkEvery = 100L, minEss = 1e5, maxTime = 30,
                       checkpointFile = file.path(dir, "job.ckp"))),
    "maxWarmup|can never be met")
  ckp <- readRDS(file.path(dir, "job.ckp"))
  expect_gt(ckp$runs[[1]]$sample_sec, 0)
  expect_identical(ckp$runs[[1]]$streak_criteria,
                   .StreakCriteria(list(minEss = 1e5)))
})

test_that("criteria that finite nIter cannot reach warn (#506)", {
  mcmc <- list(nIter = 600, minWarmup = 200L, thin = 5L, treeThin = 5L,
               nRuns = 2L, nCore = 1L)
  expect_warning(.WarnUnreachableCriteria(c(mcmc, minEss = 5000)), "minEss")
  expect_warning(.WarnUnreachableCriteria(c(mcmc, minTreeEss = 5000)),
                 "minTreeEss")
  expect_no_warning(.WarnUnreachableCriteria(c(mcmc, minEss = 50)))
  expect_no_warning(.WarnUnreachableCriteria(c(mcmc, minTreeEss = 50)))
  # A parallel parent pools minEss across runs; serial runs meet it alone.
  expect_no_warning(.WarnUnreachableCriteria(
    modifyList(c(mcmc, minEss = 200), list(nCore = 2L))
  ))
  expect_warning(.WarnUnreachableCriteria(
    modifyList(c(mcmc, minEss = 200), list(maxRhat = 1.1))
  ), "minEss")
  expect_no_warning(.WarnUnreachableCriteria(
    modifyList(c(mcmc, minEss = 5000), list(nIter = Inf))
  ))
})

test_that("a verdict that cannot be renamed leaves no temporary file (#506)", {
  verdictFile <- tempfile()
  # A non-empty directory cannot be replaced by a file.
  dir.create(verdictFile)
  file.create(file.path(verdictFile, "x"))
  on.exit(unlink(verdictFile, recursive = TRUE), add = TRUE)
  .WriteTreeVerdict(verdictFile, list(treeEss = 150, treeEssStatus = "ok"),
                    list(minTreeEss = 100), 1000L)
  expect_false(file.exists(paste0(verdictFile, ".tmp")))
})
