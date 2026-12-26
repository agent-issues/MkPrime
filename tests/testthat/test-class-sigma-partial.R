# #618: a move on one class's sigma rescores that class's partitions alone, so
# the sums it keeps for the others must still be theirs. With classes of
# different rate and shape, a class skipped wrongly changes the log-likelihood.

.ClassSigmaChain <- function(hyperprior, seed, ...) {
  set.seed(seed)
  tips <- paste0("t", 1:8)
  tree <- Preorder(ape::rtree(8L, rooted = FALSE, tip.label = tips,
                              br = function(n) runif(n, 0.05, 0.4)))
  mat <- cbind(matrix(rbinom(8L * 6L, 1, 0.5), 8L),
               matrix(sample(0:2, 8L * 9L, replace = TRUE), 8L))
  mat[1:3, ] <- c(rep(c(0, 1, 1), 6L), rep(0:2, 9L))
  rownames(mat) <- tips
  .PartitionedChain(
    tree, MkPrimeData(MatrixToPhyDat(mat), neomorphic = 1:4),
    MkPrimeModel(kPrimePrior = "geometric", ...),
    classW = c(0.2, 0.3, 0.5), classRateLogSd = runif(3L, 0.2, 1.2),
    hyperprior = hyperprior, partition = rep(1:3, 5), rateNeo = 2
  )
}

.ExpectSigmaCoherent <- function(hyperprior, seed, nRound = 30L, ...) {
  chain <- .ClassSigmaChain(hyperprior, seed, ...)
  Fire <- function(type, idx, beta) {
    do_move_cpp(chain$dataPtr, chain$statePtr, type, idx, 0.8, 5, 3L, beta)
  }
  drift <- 0
  Check <- function() {
    drift <<- max(drift, abs(get_state_log_lik(chain$statePtr) -
                               .PartitionedLogLik(chain)))
  }
  accepted <- matrix(0L, 3L, 2L)
  for (i in seq_len(nRound)) {
    class <- (i - 1L) %% 3L + 1L
    # The per-partition sums the move reads are emptied by an accepted slice and
    # filled by a k' sweep.
    if (i %% 5L == 1L) {
      Fire(19L, 0L, 1)
      Fire(25L, 0L, 1)
      Check()
    }
    ok <- Fire(31L, class, c(0, 1, 50)[(i - 1L) %/% 3L %% 3L + 1L])
    accepted[class, 2L - ok] <- accepted[class, 2L - ok] + 1L
    Check()
    # rate_loss reads the sums the move leaves.
    Fire(1L, 0L, 0)
    Check()
  }
  expect_lt(drift, 1e-9)
  # Return:
  accepted
}

test_that("a class's sigma move keeps every partition's sum (#618)", {
  for (hyperprior in c(FALSE, TRUE)) {
    accepted <- Reduce(`+`, lapply(1:3, function(seed) {
      .ExpectSigmaCoherent(hyperprior, seed)
    }))
    # Every class is both accepted and rejected.
    expect_gt(min(accepted), 0)
  }
})

test_that("a class's sigma move is coherent under qHeterogeneity (#618)", {
  .ExpectSigmaCoherent(FALSE, 4L, nRound = 9L, qHeterogeneity = TRUE)
})
