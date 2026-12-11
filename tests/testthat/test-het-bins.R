# The Q-heterogeneity bins, and the bounds on nBetaCat (#497, #515).

.HetFourTip <- function(mat, betaScale, nBetaCat = 4L, knownStates = NULL) {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mkd <- MkPrimeData(MatrixToPhyDat(mat), knownStates = knownStates)
  model <- MkPrimeModel(qHeterogeneity = TRUE, nBetaCat = nBetaCat,
                        nCat = 1L, coding = "none")
  model <- MkPrime:::.FinalizeModel(model, tree, mkd)
  state <- MkPrime:::.InitState(Preorder(tree), mkd, model)
  state$beta_scale <- betaScale
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  statePtr <- MkPrime:::.InitMcmcChain(state)
  fill_partition_cache(dataPtr, statePtr)
  # Return:
  eval_full_loglik_cpp(dataPtr, statePtr)
}

test_that("bins at a tiny beta_scale need no unresolvable quantile (#497)", {
  # Beta(3e-4, 49 * 3e-4) puts its lower quantiles far below DBL_MIN, where
  # qbeta warned with |pbeta(x) - p| = 0.70.
  mat <- matrix(c(0, 1, 2, 3), 4, 1, dimnames = list(paste0("t", 1:4), NULL))
  expect_no_warning(
    ll <- .HetFourTip(mat, 3e-4, nBetaCat = 8L,
                      knownStates = c("1" = 50L))
  )
  expect_true(is.finite(ll))
  expect_no_warning(
    constProb <- MkPrime:::lumped_const_probs(
      c(5L, 6L, 6L, 5L, 7L, 7L), c(6L, 1L, 2L, 7L, 3L, 4L),
      c(0.15, 0.1, 0.2, 0.2, 0.1, 0.3), 4L, 1, matrix(0L, 4L, 1L), 50,
      betaScale = 3e-4, nBetaCat = 8L)
  )
  expect_true(constProb > 0 && constProb < 1)
})

test_that("binary bins at a tiny beta_scale stay symmetric (#497)", {
  # Beta(a, a) is symmetric, so swapping the two states of a binary character
  # must not change its likelihood. At a = 1e-5 qbeta placed one lower bin's
  # mean at 1e-3 rather than 7e-6, and the two differed by 5 log units. The
  # upper bins' means are rounded near 1, hence the tolerance.
  ids <- list(paste0("t", 1:4), NULL)
  llA <- .HetFourTip(matrix(c(0, 0, 0, 1), 4, 1, dimnames = ids), 1e-5)
  llB <- .HetFourTip(matrix(c(1, 1, 1, 0), 4, 1, dimnames = ids), 1e-5)
  expect_equal(llA, llB, tolerance = 1e-9)
})

test_that("C++ entry points bound nBetaCat (#515)", {
  expect_error(
    MkPrime:::lumped_const_probs(
      c(5L, 6L, 6L, 5L, 7L, 7L), c(6L, 1L, 2L, 7L, 3L, 4L),
      c(0.15, 0.1, 0.2, 0.2, 0.1, 0.3), 4L, 1, matrix(0L, 4L, 1L), 3,
      betaScale = 1, nBetaCat = 0L),
    "nBetaCat"
  )
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 2, 2), 4, 1, dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(qHeterogeneity = TRUE, coding = "none"), tree, mkd
  )
  model$nBetaCat <- 17L
  expect_error(MkPrime:::.InitMcmcData(mkd, model), "nBetaCat")
})

test_that("nBetaCat is bounded whether or not qHeterogeneity is on (#515)", {
  for (bad in list(0L, 17L, 2.5, NA_integer_, c(2L, 3L), "4")) {
    expect_error(MkPrimeModel(nBetaCat = bad), "nBetaCat")
  }
  expect_identical(MkPrimeModel(nBetaCat = 16)$nBetaCat, 16L)
})

test_that("MkpLogLikelihood() refuses a qHeterogeneity model (#515)", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 2, 2), 4, 1, dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  expect_error(
    MkpLogLikelihood(tree, mkd, model = MkPrimeModel(qHeterogeneity = TRUE)),
    "qHeterogeneity"
  )
})
