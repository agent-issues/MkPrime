# gibbs_p_marginal (case 35) must weigh the joint ascertainment term, which
# depends on p (#677). Four tips on long branches make that term strong: many
# binary patterns are constant, and more so the fewer states there are.
# No other move runs, since one that targets p correctly would mask an error.

test_that("gibbs_p_marginal alone samples the exact p posterior (#677)", {
  skip_under_memcheck()
  tree <- Preorder(read.tree(text = "((t1:1,t2:1):1,t3:1,t4:1);"))
  mat <- matrix(c(0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0), 4, 30,
                dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(kPrimePrior = "geometric", likelihoodMode = "marginal_k",
                 kprimeTruncK = 40L),
    tree, mkd
  )
  state <- MkPrime:::.InitState(tree, mkd, model)
  state$tree_length <- sum(tree$edge.length)
  state$rel_br_lengths <- tree$edge.length / state$tree_length
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  Pointer <- function(p) {
    state$p <- p
    state$log_prior <- eval_log_prior_cpp(dataPtr,
                                          MkPrime:::.InitMcmcChain(state))
    ptr <- MkPrime:::.InitMcmcChain(state)
    fill_partition_cache(dataPtr, ptr)
    # Return:
    ptr
  }

  # Quadrature on logit(p), whose Jacobian is p (1 - p).
  grid <- stats::plogis(seq(-15, 15, length.out = 1001L))
  logPost <- vapply(grid, function(p) {
    st <- get_mcmc_state(Pointer(p))
    st$logLik + st$logPrior
  }, double(1)) + log(grid) + log1p(-grid)
  w <- exp(logPost - max(logPost))
  w <- w / sum(w)
  exact <- sum(w * grid)

  statePtr <- Pointer(exact)
  set.seed(6771L)
  p <- vapply(seq_len(12000L), function(i) {
    do_move_cpp(dataPtr, statePtr, 35L, 0L, 0.5, 0, 1L, 1)
    get_mcmc_state(statePtr)$p
  }, double(1))
  batches <- colMeans(matrix(p, ncol = 40L))
  z <- (mean(batches) - exact) / (stats::sd(batches) / sqrt(40))
  expect_lt(abs(z), 4.5,
            label = sprintf("|z| of mean p = %.4f, exact %.4f,", mean(p), exact))
})
