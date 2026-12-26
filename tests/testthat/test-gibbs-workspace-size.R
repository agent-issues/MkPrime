# #571: the k' sweep's workspace holds the columns its kernels write, not the
# candidate cap. Not skipped under memcheck: a workspace that is too small is an
# out-of-bounds write.

.WorkspaceChain <- function(marginal = FALSE, p = 0.05, ...) {
  tips <- paste0("t", 1:12)
  set.seed(571L)
  tree <- Preorder(ape::rtree(12L, rooted = FALSE, tip.label = tips))
  # kObs = 2, 3 and 11. Two of the binary patterns repeat; the rare 1 and the
  # even split leave the sweep at different candidates, so that it also prunes
  # a subset of the patterns.
  mat <- cbind(rep(0:1, 6), rep(0:1, 6), c(1, rep(0, 10), 1),
               rep(0:1, each = 6), c(1, rep(0, 10), 1),
               rep(0:2, 4), rep(0:2, each = 4), c(0:10, 10), c(10:0, 0))
  rownames(mat) <- tips
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(kPrimePrior = "geometric", kprimeTruncK = 40L,
                 likelihoodMode = if (marginal) "marginal_k" else "sampled_k",
                 ...),
    tree, mkd
  )
  state <- MkPrime:::.InitState(tree, mkd, model)
  state$p <- p
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  statePtr <- MkPrime:::.InitMcmcChain(state)
  fill_partition_cache(dataPtr, statePtr)
  allocate_cl_workspace(dataPtr, statePtr)
  # Return:
  list(dataPtr = dataPtr, statePtr = statePtr, mkd = mkd,
       kObs = vapply(mkd$partitions, `[[`, 1L, "kObs"),
       nPattern = vapply(mkd$partitions, function(part) {
         ncol(unique(part$tip_states, MARGIN = 2L))
       }, 1L))
}

.Stride <- function(chain) get_mcmc_state(chain$statePtr)$gibbsWsStride

test_that("the sweep workspace is kObs + 1 columns per pattern (#571)", {
  for (marginal in c(FALSE, TRUE)) {
    chain <- .WorkspaceChain(marginal)
    nCand <- kprime_sweep_candidates(chain$dataPtr, chain$statePtr)
    # Candidates run far beyond the columns held, and end at different k' for
    # patterns of one partition.
    expect_gt(max(nCand), 20L)
    expect_gt(length(unique(nCand[chain$mkd$kObs == 2L])), 1L)
    expect_identical(.Stride(chain), max(chain$nPattern * (chain$kObs + 1L)))
  }
})

test_that("the sweep workspace grows for qHeterogeneity (#571)", {
  chain <- .WorkspaceChain(qHeterogeneity = TRUE)
  narrow <- .Stride(chain)
  nCand <- kprime_sweep_candidates(chain$dataPtr, chain$statePtr, 0)
  expect_identical(nCand, 40L - chain$mkd$kObs + 1L)
  # Every pattern stays live to K at beta = 0.
  expect_identical(.Stride(chain), max(chain$nPattern) * 40L)
  expect_lt(narrow, .Stride(chain))
})
