# #511: gibbs_p_marginal (case 35) used to skip whenever the charLL cache was
# cold, i.e. unless the last move other than 30/35 had been accepted. That
# acceptance depends on p, so the skip decided by it does not preserve the
# target; a case-35 draw must fire whatever the cache holds.

.ColdTree <- function() {
  Preorder(read.tree(text = paste0(
    "(((t1:0.08,t2:0.10):0.05,(t3:0.07,t4:0.09):0.04):0.06,",
    "((t5:0.06,t6:0.08):0.05,(t7:0.09,t8:0.05):0.07):0.05);"
  )))
}

.ColdData <- function() {
  set.seed(511L)
  tips <- paste0("t", 1:8)
  mat <- matrix(sample(0:2, 8 * 12, replace = TRUE), 8, 12,
                dimnames = list(tips, NULL))
  MkPrimeData(MatrixToPhyDat(mat))
}

.ColdFixture <- function() {
  tree <- .ColdTree()
  mkd <- .ColdData()
  model <- MkPrimeModel(kPrimePrior = "geometric", likelihoodMode = "marginal_k",
                        kprimeTruncK = 40L)
  model <- MkPrime:::.FinalizeModel(model, tree, mkd)
  state0 <- MkPrime:::.InitState(tree, mkd, model)
  state0$rate_log_sd <- 0
  state0$tree_length <- sum(tree$edge.length)
  state0$rel_br_lengths <- tree$edge.length / state0$tree_length
  list(dataPtr = MkPrime:::.InitMcmcData(mkd, model), state0 = state0)
}

# A pointer at p whose logLik and cache come from a cold evaluation.
.ColdPointer <- function(fx, p) {
  state <- fx$state0
  state$p <- p
  statePtr <- MkPrime:::.InitMcmcChain(state)
  fill_partition_cache(fx$dataPtr, statePtr)
  statePtr
}

.Move <- function(fx, statePtr, moveType, scaleTuning = 0.5) {
  do_move_cpp(fx$dataPtr, statePtr, moveType = moveType, charIdx = 0L,
              scaleTuning = scaleTuning, betaSimplexTuning = 0,
              intWalkWindow = 1L, beta = 1)
}

test_that("case 35 fires on a cold cache as on a warm one (#511)", {
  fx <- .ColdFixture()
  warm <- .ColdPointer(fx, 0.3)
  cold <- .ColdPointer(fx, 0.3)
  # Case 9 is refused on this arm, after the entry invalidation every move
  # other than 30 and 35 performs: the cache is left cold, as by a rejection.
  expect_false(.Move(fx, cold, 9L))
  expect_false(get_marginal_cache_state(cold)$charLLReady)
  expect_true(get_marginal_cache_state(warm)$charLLReady)

  # The cold refill draws no random numbers, so both pointers propose one p*.
  set.seed(3L)
  expect_true(.Move(fx, warm, 35L))
  set.seed(3L)
  expect_true(.Move(fx, cold, 35L))
  pStar <- get_mcmc_state(warm)$p
  expect_false(pStar == 0.3)
  expect_identical(get_mcmc_state(cold)$p, pStar)
  expect_equal(get_state_log_lik(cold),
               get_state_log_lik(.ColdPointer(fx, pStar)), tolerance = 1e-10)

  # A rejected case 35 on a cold cache leaves p and the likelihood untouched.
  expect_false(.Move(fx, cold, 9L))
  before <- get_mcmc_state(cold)
  rejected <- FALSE
  for (seed in seq_len(200L)) {
    set.seed(seed)
    if (!.Move(fx, cold, 35L)) {
      rejected <- TRUE
      break
    }
    expect_false(.Move(fx, cold, 9L))
    before <- get_mcmc_state(cold)
  }
  if (rejected) {
    after <- get_mcmc_state(cold)
    expect_identical(after$p, before$p)
    expect_identical(after$logLik, before$logLik)
  }
})

# The exact posterior of p on the fixed tree: cold log-likelihood plus log
# prior on a logit grid, with the Jacobian p (1 - p).
.GridMoments <- function(fx) {
  eta <- seq(-9, 6, length.out = 601L)
  p <- stats::plogis(eta)
  logPost <- vapply(p, function(pg) {
    ptr <- .ColdPointer(fx, pg)
    get_state_log_lik(ptr) + eval_log_prior_cpp(fx$dataPtr, ptr)
  }, numeric(1)) + log(p) + log1p(-p)
  w <- exp(logPost - max(logPost))
  w <- w / sum(w)
  mu <- sum(w * p)
  # Return:
  c(mean = mu, var = sum(w * (p - mu)^2))
}

# Batch-means z of mean(g) against zero.
.BatchZ <- function(g, nBatch = 40L) {
  g <- g[seq_len(nBatch * (length(g) %/% nBatch))]
  means <- colMeans(matrix(g, ncol = nBatch))
  # Return:
  mean(means) / (stats::sd(means) / sqrt(nBatch))
}

test_that("case 35 beside scale_p samples the exact p posterior (#511)", {
  skip_under_memcheck()
  fx <- .ColdFixture()
  target <- .GridMoments(fx)
  statePtr <- .ColdPointer(fx, target[["mean"]])

  # scale_p at a wide step accepts rarely, and more rarely where p is extreme:
  # the acceptance-gated skip then fired case 35 mostly in the bulk.
  set.seed(5110L)
  nIter <- 12000L
  types <- sample(c(8L, 35L), nIter, replace = TRUE)
  p <- vapply(types, function(type) {
    .Move(fx, statePtr, type, scaleTuning = 3)
    get_mcmc_state(statePtr)$p
  }, numeric(1))
  p <- p[-seq_len(nIter %/% 10L)]

  zMean <- .BatchZ(p - target[["mean"]])
  zVar <- .BatchZ((p - target[["mean"]])^2 - target[["var"]])
  expect_lt(abs(zMean), 4)
  expect_lt(abs(zVar), 4)
})
