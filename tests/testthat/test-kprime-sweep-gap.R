# #567: a user-supplied empirical body may hold a gap wider than the sweep's
# 25-nat cutoff, so a prior weight that has fallen below the cutoff can recover.

.GapBody <- c(0.6, 0.1, rep(0, 6), 0.3) # N_obs = 2..10

.GapChain <- function(truncK = 20L, body = .GapBody) {
  tree <- Preorder(ape::read.tree(
    text = "((t1:0.2,t2:0.3):0.1,(t3:0.15,t4:0.25):0.1,(t5:0.4,t6:0.1):0.2);"
  ))
  mat <- cbind(c(0, 1, 0, 1, 1, 0), c(0, 0, 1, 1, 1, 1), c(0, 1, 2, 0, 1, 2))
  rownames(mat) <- paste0("t", 1:6)
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  emp <- MkPrimeEmpiricalPrior(body = body)
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(kPrimePrior = "empirical_geometric", empiricalNObs = emp,
                 kprimeTruncK = truncK),
    tree, mkd
  )
  list(emp = emp, truncK = truncK, mkd = mkd,
       state = MkPrime:::.InitState(tree, mkd, model),
       dataPtr = MkPrime:::.InitMcmcData(mkd, model))
}

.GapPointer <- function(ch, p, start) {
  state <- ch$state
  state$p <- p
  state$kPrime[] <- as.integer(start)
  statePtr <- MkPrime:::.InitMcmcChain(state)
  fill_partition_cache(ch$dataPtr, statePtr)
  allocate_cl_workspace(ch$dataPtr, statePtr)
  statePtr
}

# P(k'_i = k | everything else) for k = 1..K, over the whole support: the
# sweep's own candidate window would hide a sweep that stops short.
.GapConditional <- function(ch, p, i, beta = 1) {
  st <- get_mcmc_state(.GapPointer(ch, p, 3L))
  support <- seq.int(ch$mkd$kObs[[i]], ch$truncK)
  logW <- vapply(support, function(k) {
    kPrime <- st$kPrime
    kPrime[[i]] <- k
    logLik <- cpp_log_likelihood_xptr(
      ch$dataPtr, st$edge[, 1], st$edge[, 2], st$treeLength * st$relBrLengths,
      kPrime, st$rateLoss, st$rateLogSd, st$rateNeo, st$p, st$kprimeAlpha,
      st$kprimeBeta, st$betaScale
    )
    beta * logLik +
      MkPrime:::.LogPriorEmpiricalGeometric(k, ch$emp, p, K = ch$truncK)
  }, double(1))
  w <- exp(logW - max(logW))
  # Return:
  replace(double(ch$truncK), support, w / sum(w))
}

test_that("k' sweeps cross a gap in the empirical body (#567)", {
  ch <- .GapChain()
  nDraw <- 2000L
  for (p in c(0.99, 0.999)) for (beta in c(1, 0.5)) {
    exact <- vapply(seq_len(3), .GapConditional, double(ch$truncK),
                    ch = ch, p = p, beta = beta)
    # Both sides of the gap carry mass, and the weights inside it fall below
    # the sweep's cutoff.
    expect_gt(min(exact[10, ]), 0.005)
    expect_gt(min(exact[3, ]), 0.03)
    if (p == 0.999) {
      expect_lt(max(log(exact[8:9, ])) - log(max(exact)), -25)
    }
    for (start in c(3L, 10L)) {
      statePtr <- .GapPointer(ch, p, start)
      set.seed(567)
      draws <- vapply(seq_len(nDraw), function(j) {
        do_move_cpp(ch$dataPtr, statePtr, 25L, 0L, 0.5, 0.5, 1L, beta)
        get_mcmc_state(statePtr)$kPrime
      }, integer(3))
      for (i in seq_len(3)) {
        at <- which(exact[, i] * nDraw >= 5)
        observed <- tabulate(draws[i, ], ch$truncK)[at]
        z <- (observed - nDraw * exact[at, i]) /
          sqrt(nDraw * exact[at, i] * (1 - exact[at, i]))
        expect_lt(max(abs(z)), 4.5, label = sprintf(
          "max |z|, character %d from k' = %d at p = %g, beta = %g",
          i, start, p, beta
        ))
      }
    }
  }
})

test_that("the sweep's window reaches past a gap from every state (#567)", {
  ch <- .GapChain()
  kObs <- ch$mkd$kObs
  for (p in c(0.99, 0.999, 0.999999)) {
    Window <- function(start) {
      kprime_sweep_candidates(ch$dataPtr, .GapPointer(ch, p, start))
    }
    from3 <- Window(3L)
    expect_true(all(kObs + from3 - 1L >= 10L))
    expect_identical(Window(10L), from3)
    # Nothing past the body's last entry recovers, so the sweep stops there.
    expect_true(all(kObs + from3 - 1L < ch$truncK))
  }
})

test_that("body mass above K does not hold the sweep open (#567)", {
  # The recovery at k' = 10 lies beyond the support.
  ch <- .GapChain(truncK = 9L)
  nCand <- kprime_sweep_candidates(ch$dataPtr, .GapPointer(ch, 0.9999, 3L))
  expect_true(all(ch$mkd$kObs + nCand - 1L < 9L))
})
