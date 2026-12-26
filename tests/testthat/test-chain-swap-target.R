# Each chain of a coupled pair must sample its own tempered target (#673).
#
# One parameter moves and everything else is fixed, so both targets are known:
# by quadrature for tree length, in closed form for the extension parameter.
# The chains disagree strongly about that parameter, so an error in the swap
# ratio shifts the moments of both.

# States of two chains coupled for `nBatch` batches of one move type. `Read`
# maps a state to the moving parameter; `draws` has one column per chain.
.CoupledDraws <- function(dataPtr, statePtrs, betas, moveType, paramIdx, nEdge,
                          Read, nBatch = 3000L, batchSize = 10L, tuning = 1) {
  perChain <- matrix(0, 2L, 1L)
  swaps <- c(accept = 0, propose = 0)
  draws <- t(vapply(seq_len(nBatch), function(i) {
    out <- run_mcmc_batch_cpp(
      dataPtr, statePtrs, betas, moveType, 0L, paramIdx, 1,
      perChain + tuning, c(10, 10), c(1L, 1L), 0L, perChain + 1, perChain,
      batchSize, 1L, 0L, batchSize, TRUE, nEdge
    )
    swaps <<- swaps + c(out$swap_accept, out$swap_propose)
    vapply(statePtrs, function(ptr) Read(get_mcmc_state(ptr)), double(1))
  }, double(2)))
  # Return:
  list(draws = draws[-seq_len(nBatch %/% 20L), ],
       swapRate = swaps[["accept"]] / swaps[["propose"]])
}

# Batch-means z-scores of the first two moments of `x`.
.MomentZ <- function(x, target, nBatch = 40L) {
  BatchZ <- function(g) {
    g <- g[seq_len(nBatch * (length(g) %/% nBatch))]
    means <- colMeans(matrix(g, ncol = nBatch))
    mean(means) / (stats::sd(means) / sqrt(nBatch))
  }
  # Return:
  c(mean = BatchZ(x - target[["mean"]]),
    var = BatchZ((x - target[["mean"]])^2 - target[["var"]]))
}

.ExpectTargets <- function(run, targets) {
  expect_gt(run$swapRate, 0.05)
  expect_lt(run$swapRate, 0.95)
  for (ch in 1:2) {
    z <- .MomentZ(run$draws[, ch], targets[[ch]])
    expect_lt(max(abs(z)), 4.5, label = paste("chain", ch, "max |z|"))
  }
}

test_that("coupled chains sample their tempered tree lengths (#673)", {
  skip_under_memcheck()
  # The characters fit a short tree; the prior insists on a long one.
  tree <- Preorder(read.tree(
    text = "((t1:1,t2:1):1,(t3:1,t4:1):1,(t5:1,t6:1):1);"
  ))
  mat <- cbind(c(0, 0, 1, 1, 1, 1), c(1, 1, 0, 0, 1, 1), c(1, 1, 1, 1, 0, 0),
               c(0, 0, 1, 1, 2, 2), c(0, 0, 1, 1, 0, 0), c(1, 1, 2, 2, 0, 0))
  mat <- mat[, rep(1:6, 4)]
  rownames(mat) <- paste0("t", 1:6)
  mkd <- MkPrimeData(MatrixToPhyDat(mat), neomorphic = c(1L, 7L))
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(treeLengthShape = 12, treeLengthRate = 1.5), tree, mkd
  )
  state <- MkPrime:::.InitState(tree, mkd, model)
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  Pointer <- function(treeLength) {
    state$tree_length <- treeLength
    state$log_prior <- eval_log_prior_cpp(dataPtr,
                                          MkPrime:::.InitMcmcChain(state))
    ptr <- MkPrime:::.InitMcmcChain(state)
    fill_partition_cache(dataPtr, ptr)
    # Return:
    ptr
  }

  betas <- c(1, 0.1)
  logT <- seq(log(0.05), log(60), length.out = 1001L)
  onGrid <- vapply(exp(logT), function(treeLength) {
    st <- get_mcmc_state(Pointer(treeLength))
    c(st$logLik, st$logPrior)
  }, double(2))
  targets <- lapply(betas, function(beta) {
    logDensity <- beta * onGrid[1, ] + onGrid[2, ] + logT
    w <- exp(logDensity - max(logDensity))
    w <- w / sum(w)
    mu <- sum(w * exp(logT))
    c(mean = mu, var = sum(w * (exp(logT) - mu)^2))
  })
  # Were the two targets alike, no swap ratio could be wrong.
  expect_gt(targets[[2]][["mean"]], 1.3 * targets[[1]][["mean"]])

  set.seed(6731L)
  run <- .CoupledDraws(dataPtr, list(Pointer(3), Pointer(6)), betas, 0L, 0L,
                       length(state$rel_br_lengths),
                       function(st) st$treeLength, nBatch = 1500L)
  .ExpectTargets(run, targets)
})

test_that("coupled chains temper an extension likelihood (#673)", {
  skip_under_memcheck()
  fx <- ExtFixture()
  treeLength <- 20
  fx$tree$edge.length <- fx$tree$edge.length * treeLength /
    sum(fx$tree$edge.length)
  attach_extensions_cpp(fx$dataPtr, list(toy_lik_extension_cpp()))
  # toy_lambda ~ Gamma(2, 4) with three Poisson events at rate toy_lambda
  # along the tree: conjugate at any heat.
  betas <- c(1, 0.2)
  targets <- lapply(betas, function(beta) {
    shape <- 2 + 3 * beta
    rate <- 4 + beta * treeLength
    c(mean = shape / rate, var = shape / rate^2)
  })
  set.seed(6732L)
  run <- .CoupledDraws(fx$dataPtr, list(ExtState(fx, 0.2), ExtState(fx, 0.4)),
                       betas, 40L, length(MkPrime:::.kScalarParams),
                       nrow(fx$tree$edge), function(st) st$extParams)
  .ExpectTargets(run, targets)
})

test_that("logged likelihood and posterior include an extension (#677)", {
  fx <- ExtFixture()
  attach_extensions_cpp(fx$dataPtr, list(toy_lik_extension_cpp()))
  statePtr <- ExtState(fx, 0.5)
  set.seed(6770L)
  for (i in 1:20) {
    # tree_length and toy_lambda moves, so that both terms change.
    out <- run_mcmc_batch_cpp(
      fx$dataPtr, list(statePtr), 1, c(0L, 40L), 0L,
      c(0L, length(MkPrime:::.kScalarParams)), c(1, 1), matrix(0.5, 1, 2), 10,
      1L, c(0L, 0L), matrix(1, 1, 2), matrix(0, 1, 2),
      5L, 1L, 0L, 1L, TRUE, nrow(fx$tree$edge)
    )
    st <- get_mcmc_state(statePtr)
    logged <- out$scalar_samples[out$n_saved, 1:3]
    expect_identical(logged[[3]], st$treeLength)
    extension <- stats::dpois(3L, st$extParams * st$treeLength, log = TRUE)
    logLik <- eval_full_loglik_cpp(fx$dataPtr, statePtr) + extension
    expect_equal(logged[[2]], logLik, tolerance = 1e-10)
    expect_equal(logged[[1]],
                 logLik + eval_log_prior_cpp(fx$dataPtr, statePtr),
                 tolerance = 1e-10)
  }
})
