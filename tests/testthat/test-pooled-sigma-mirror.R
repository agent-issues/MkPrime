# Under the pooled hyperprior sigma_c = tau * z_c and the prior sits on tau and
# z, so the scalar rate_log_sd, which mirrors sigma_1, has no prior term of its
# own. A move on that scalar alone would set sigma_1 apart from tau * z_1 and
# sample it under a flat prior; the kernel refuses each such move (#521).

test_that("moves on the rate_log_sd mirror are refused under the pooled hyperprior", {
  set.seed(521L)
  tree <- Preorder(ape::rtree(8L, rooted = FALSE))
  mat <- matrix(sample(0:2, 8L * 12L, replace = TRUE), nrow = 8L,
                dimnames = list(tree$tip.label, NULL))
  mkd <- allow_warning(MkPrimeData(MatrixToPhyDat(mat)), "invariant")
  rateLogSdIdx <- MkPrime:::.ScalarParamIndex("rate_log_sd")
  moves <- list(scale_rate_log_sd = c(2L, 0L), joint_tl_rls = c(21L, 0L),
                slice = c(19L, rateLogSdIdx), scale_param = c(40L, rateLogSdIdx))

  for (move in names(moves)) {
    chain <- .PartitionedChain(tree, mkd, hyperprior = TRUE)
    start <- get_mcmc_state(chain$statePtr)
    set.seed(1L)
    accepted <- vapply(seq_len(40L), function(i) {
      do_move_cpp(chain$dataPtr, chain$statePtr, moves[[move]][[1]],
                  moves[[move]][[2]], 0.5, 0.5, 3L, 1.0)
    }, logical(1))
    end <- get_mcmc_state(chain$statePtr)
    expect_false(any(accepted), label = move)
    expect_identical(end$rateLogSd, start$rateLogSd, label = move)
    expect_identical(end$classRateLogSd, end$hyperTau * end$classZ,
                     label = move)
  }

  # Without the hyperprior the mirror carries sigma_1's Gamma prior: allowed.
  chain <- .PartitionedChain(tree, mkd)
  set.seed(1L)
  accepted <- vapply(seq_len(40L), function(i) {
    do_move_cpp(chain$dataPtr, chain$statePtr, 40L, rateLogSdIdx,
                0.5, 0.5, 3L, 1.0)
  }, logical(1))
  expect_true(any(accepted))
  end <- get_mcmc_state(chain$statePtr)
  expect_identical(end$classRateLogSd[[1]], end$rateLogSd)
})
