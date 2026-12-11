# The Q-heterogeneity bins, and the bounds on nBetaCat (#497, #515).

.HetFourTip <- function(mat, betaScale, nBetaCat = 4L, knownStates = NULL) {
  tree <- ape::read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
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
  # Near-point masses: the cut at p = 2 / 3 splits them.
  expect_no_warning(
    MkPrime:::lumped_const_probs(
      c(5L, 6L, 6L, 5L, 7L, 7L), c(6L, 1L, 2L, 7L, 3L, 4L),
      c(0.15, 0.1, 0.2, 0.2, 0.1, 0.3), 4L, 1, matrix(0L, 4L, 1L), c(2, 3),
      betaScale = 1e-8, nBetaCat = 3L)
  )
})

test_that("binary bins at a tiny beta_scale stay symmetric (#497)", {
  # Beta(a, a) is symmetric, so swapping the two states of a binary character
  # must not change its likelihood. Upper cuts within 1e-16 of 1 rounded to 1,
  # and at a = 1e-5 qbeta misplaced a lower one: the two sides differed by up
  # to 5 log units. Upper bins' means are rounded near 1, hence the tolerance.
  ids <- list(paste0("t", 1:4), NULL)
  for (nBetaCat in c(4L, 16L)) {
    for (betaScale in c(1e-5, 1e-3, 3e-3, 1e-2)) {
      llA <- .HetFourTip(matrix(c(0, 0, 0, 1), 4, 1, dimnames = ids),
                         betaScale, nBetaCat)
      llB <- .HetFourTip(matrix(c(1, 1, 1, 0), 4, 1, dimnames = ids),
                         betaScale, nBetaCat)
      expect_equal(llA, llB, tolerance = 1e-9,
                   info = paste(nBetaCat, betaScale))
    }
  }
})

test_that("cached bins survive a cycle of beta_scale values (#515)", {
  ConstProb <- function(betaScale) {
    MkPrime:::lumped_const_probs(
      c(5L, 6L, 6L, 5L, 7L, 7L), c(6L, 1L, 2L, 7L, 3L, 4L),
      c(0.15, 0.1, 0.2, 0.2, 0.1, 0.3), 4L, 1, matrix(0L, 4L, 1L), c(3, 9),
      betaScale = betaScale, nBetaCat = 4L)
  }
  first <- ConstProb(0.5)
  # More values than the cache holds, so 0.5 is evicted and rebuilt.
  others <- lapply(c(0.7, 1.1, 2, 3.5, 0.5, 2), ConstProb)
  expect_identical(others[[5]], first)
  expect_identical(others[[6]], others[[3]])
  expect_false(isTRUE(all.equal(first, others[[1]])))
})

test_that("C++ entry points bound nBetaCat (#515)", {
  expect_error(
    MkPrime:::lumped_const_probs(
      c(5L, 6L, 6L, 5L, 7L, 7L), c(6L, 1L, 2L, 7L, 3L, 4L),
      c(0.15, 0.1, 0.2, 0.2, 0.1, 0.3), 4L, 1, matrix(0L, 4L, 1L), 3,
      betaScale = 1, nBetaCat = 0L),
    "nBetaCat"
  )
  tree <- ape::read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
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
  tree <- ape::read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 2, 2), 4, 1, dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  expect_error(
    MkpLogLikelihood(tree, mkd, model = MkPrimeModel(qHeterogeneity = TRUE)),
    "qHeterogeneity"
  )
})
