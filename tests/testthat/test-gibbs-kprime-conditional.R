# The Gibbs k' sweep (moveType 25) must draw each k'_i from its full
# conditional.  With the tree and every other parameter held fixed, successive
# sweeps are independent exact draws from it, so a chi-squared test against
# the enumerated conditional is valid with no burn-in or mixing assumption.
#
# The conditional is enumerated over the candidates the sweep itself considers
# (kprime_sweep_candidates).  Under the default prior these stop where the
# weight falls below a negligible fraction of the maximum, far short of the cap
# on k'; the heavier beta-geometric tail runs to the cap, which the prior
# shares.
#
# Sampling from the square root of the conditional (a flattened draw) gives
# chi-squared ~ 14000 on ~60 df.

.ExpectConditionalDraws <- function(model, states) {
  nTip <- 8L
  tree <- Preorder(ape::rtree(nTip, rooted = FALSE))
  mat <- matrix(sample(states, nTip * 12L, replace = TRUE), nrow = nTip,
                dimnames = list(tree$tip.label, NULL))
  mkd <- suppressWarnings(MkPrimeData(MatrixToPhyDat(mat)))
  chain <- .PartitionedChain(tree, mkd, model)
  st <- get_mcmc_state(chain$statePtr)
  edgeLen <- st$treeLength * st$relBrLengths
  kObs <- mkd$kObs
  nCand <- kprime_sweep_candidates(chain$dataPtr, chain$statePtr)

  # The k' prior does not involve the class parameters, so a legacy state
  # supplies it.
  model <- MkPrime:::.FinalizeModel(model, tree, mkd)
  legacyData <- MkPrime:::.InitMcmcData(mkd, model)
  legacyState <- MkPrime:::.InitState(tree, mkd, model)
  Conditional <- function(i) {
    lw <- vapply(kObs[[i]] + seq_len(nCand[[i]]) - 1L, function(k) {
      kPrime <- st$kPrime
      kPrime[[i]] <- k
      priorState <- legacyState
      priorState$kPrime[[i]] <- k
      cpp_log_likelihood_partitioned_xptr(
        chain$dataPtr, st$edge[, 1], st$edge[, 2], edgeLen, kPrime,
        st$rateLoss, st$classRateLogSd, st$classRate, st$etaNeo, st$p,
        st$kprimeAlpha, st$kprimeBeta, st$betaScale) +
        eval_log_prior_cpp(legacyData, MkPrime:::.InitMcmcChain(priorState))
    }, double(1))
    w <- exp(lw - max(lw))
    # Return:
    w / sum(w)
  }

  nDraw <- 1000L
  draws <- vapply(seq_len(nDraw), function(j) {
    do_move_cpp(chain$dataPtr, chain$statePtr, 25L, 0L, 0.5, 0.5, 3L, 1.0)
    get_mcmc_state(chain$statePtr)$kPrime
  }, integer(mkd$nChar))

  chiSq <- 0
  df <- 0
  for (i in seq_len(mkd$nChar)) {
    expect_true(all(draws[i, ] >= kObs[[i]] &
                      draws[i, ] < kObs[[i]] + nCand[[i]]))
    observed <- tabulate(draws[i, ] - kObs[[i]] + 1L, nCand[[i]])
    expected <- Conditional(i) * nDraw
    # Pool every bin past the last of expectation >= 5, however long the tail,
    # into one that also reaches 5.
    tailSum <- rev(cumsum(rev(expected)))
    m <- min(max(which(tailSum >= 5)), max(which(expected >= 5)) + 1L)
    obsBins <- c(observed[seq_len(m - 1L)], sum(observed[m:nCand[[i]]]))
    expBins <- c(expected[seq_len(m - 1L)], tailSum[[m]])
    chiSq <- chiSq + sum((obsBins - expBins)^2 / expBins)
    df <- df + length(expBins) - 1L
  }
  expect_gt(pchisq(chiSq, df, lower.tail = FALSE), 1e-4,
            label = sprintf("chi-squared %.1f on %d df", chiSq, df))
  # Return:
  invisible(kObs)
}

test_that("gibbs_kprime_sweep draws from the k' full conditional", {
  set.seed(153L)
  .ExpectConditionalDraws(MkPrimeModel(), 0:2)
})

# The beta-geometric prior is tabulated from k' = 2 but the sweep counts up
# from kObs, so an offset error shows only where kObs > 2 (#635).
test_that("gibbs_kprime_sweep offsets the beta-geometric prior by kObs", {
  set.seed(635L)
  kObs <- .ExpectConditionalDraws(
    MkPrimeModel(kPrimePrior = "beta_geometric"), 0:4)
  expect_gt(max(kObs), 3L)
})
