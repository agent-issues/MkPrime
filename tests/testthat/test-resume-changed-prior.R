# #634: a resume may change the prior, so the checkpoint's log-prior was scored
# under another target. Left as the Metropolis-Hastings baseline, a higher one
# rejects every prior-dependent move.

.ChangedPriorData <- function() {
  set.seed(634L)
  mat <- vapply(1:15, function(i) {
    sample(rep_len(0:(1 + i %% 3), 10L))
  }, numeric(10))
  rownames(mat) <- paste0("t", 1:10)
  MatrixToPhyDat(mat)
}

.ChangedPriorModel <- function(expSteps) {
  MkPrimeModel(kPrimePrior = "geometric", likelihoodMode = "marginal_k",
               expSteps = expSteps)
}

test_that("fill_partition_cache() rescores a stale log-prior (#634)", {
  mkd <- MkPrimeData(.ChangedPriorData())
  tree <- TreeTools::Preorder(ape::rtree(10, tip.label = paste0("t", 1:10)))
  for (mode in c("marginal_k", "sampled_k")) {
    model <- MkPrime:::.FinalizeModel(
      MkPrimeModel(kPrimePrior = "geometric", likelihoodMode = mode),
      tree, mkd
    )
    state <- MkPrime:::.InitState(tree, mkd, model)
    state$log_prior <- state$log_prior + 80
    dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
    statePtr <- MkPrime:::.InitMcmcChain(state)
    fill_partition_cache(dataPtr, statePtr)
    expect_equal(get_mcmc_state(statePtr)$logPrior,
                 eval_log_prior_cpp(dataPtr, statePtr), tolerance = 1e-12,
                 label = mode)
  }
})

test_that("a resume under a lower-scoring prior keeps moving (#634)", {
  pd <- .ChangedPriorData()
  ckp <- withr::local_tempfile(fileext = ".ckp")
  setTimeLimit(elapsed = 120, transient = TRUE)
  withr::defer(setTimeLimit())
  set.seed(6341L)
  first <- allow_warning(RunMkPrime(
    pd, model = .ChangedPriorModel(2), verbosity = 0L,
    mcmc = MkPrimeMCMC(nRuns = 1L, nIter = 600L, thin = 10L, minWarmup = 200L,
                       maxWarmup = 200L, autoTune = FALSE, nCore = 1L,
                       checkpointFile = ckp, maxTime = 40)
  ), "maxWarmup|stabilis")

  resumed <- allow_warning(ResumeMkPrime(
    ckp, pd, model = .ChangedPriorModel(0.02),
    mcmc = list(nIter = 1600L), verbosity = 0L
  ), "maxWarmup|stabilis")
  added <- resumed$samples[-seq_len(nrow(first$samples)), , drop = FALSE]
  expect_gt(nrow(added), 50L)
  nDistinct <- vapply(c("tree_length", "p", "rate_log_sd"), function(par) {
    length(unique(added[, par]))
  }, 0L)
  expect_true(all(nDistinct > 5L),
              info = paste(names(nDistinct), nDistinct, collapse = ", "))
  expect_lt(mean(tail(added[, "tree_length"], 20)),
            mean(first$samples[, "tree_length"]))
})
