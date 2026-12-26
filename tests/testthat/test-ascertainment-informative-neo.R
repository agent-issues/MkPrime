# Under coding = "informative" a complete neomorphic character is conditioned
# on being neither constant nor a singleton, so the probabilities of the
# informative patterns sum to one (#675). Both engine paths are summed: the
# full evaluation, and the node CL cache that tree and branch moves commit.

test_that("informative neomorphic patterns have total probability one", {
  tips <- paste0("t", 1:6)
  patterns <- t(as.matrix(expand.grid(rep(list(0:1), 6L))))
  patterns <- patterns[, colSums(patterns) %in% 2:4]
  expect_identical(ncol(patterns), 50L)
  tree <- Preorder(read.tree(
    text = "((t1:0.3,t2:0.1):0.2,(t3:0.25,t4:0.4):0.1,(t5:0.15,t6:0.5):0.05);"
  ))
  Prob <- function(pattern, rateLoss) {
    mkd <- MkPrimeData(
      MatrixToPhyDat(matrix(pattern, dimnames = list(tips, NULL))),
      neomorphic = 1L
    )
    model <- MkPrime:::.FinalizeModel(
      MkPrimeModel(coding = "informative", treeLengthRate = 1), tree, mkd
    )
    state <- MkPrime:::.InitState(tree, mkd, model)
    state$rate_loss <- rateLoss
    state$tree_length <- sum(tree$edge.length)
    state$rel_br_lengths <- tree$edge.length / state$tree_length
    dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
    state$log_prior <- eval_log_prior_cpp(dataPtr,
                                          MkPrime:::.InitMcmcChain(state))
    statePtr <- MkPrime:::.InitMcmcChain(state)
    fill_partition_cache(dataPtr, statePtr)
    allocate_cl_workspace(dataPtr, statePtr)
    full <- get_state_log_lik(statePtr)

    # At beta = 0 the data do not influence acceptance, so one seed takes
    # every pattern to the same tree.
    set.seed(675L)
    for (type in rep(4:5, 5)) {
      do_move_cpp(dataPtr, statePtr, type, 0L, 0.5, 5, 1L, 0)
    }
    st <- get_mcmc_state(statePtr)
    # Return:
    c(full = exp(full), cached = exp(st$logLik),
      nCached = st$diagNniPartial + st$diagBsPartial,
      tree = compute_topo_hash(st$edge[, 1], st$edge[, 2], 6L) +
        sum(st$relBrLengths * seq_along(st$relBrLengths)))
  }
  for (rateLoss in c(0.4, 1, 3)) {
    prob <- apply(patterns, 2, Prob, rateLoss = rateLoss)
    expect_identical(length(unique(prob["tree", ])), 1L)
    expect_gt(min(prob["nCached", ]), 0)
    expect_gt(max(abs(prob["cached", ] - prob["full", ])), 1e-6)
    expect_equal(sum(prob["full", ]), 1, tolerance = 1e-10)
    expect_equal(sum(prob["cached", ]), 1, tolerance = 1e-10)
  }
})
