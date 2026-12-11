# Issue #281: stepping out must split its budget between the two sides at
# random (Neal 2003, Fig. 3). A fixed cap per side is not reversible once it
# binds: with a width far below the slice's, a point near one end of the slice
# reaches that end while the other side stops at its cap, and no point near
# the other end generates the same interval. At beta = 0 the target is the
# prior, so starting from exact draws tests pi K^n = pi directly. The fixed
# cap gives KS p = 4e-5 and 3e-7 on the two samplers here.

SliceFixture <- function(kPrimePrior = "geometric") {
  mat <- matrix(c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L, 0L, 1L, 1L, 0L), nrow = 4,
                dimnames = list(paste0("t", 1:4), NULL))
  tree <- Preorder(
    ape::read.tree(text = "((t1:0.2,t2:0.3):0.1,(t3:0.15,t4:0.25):0.1);")
  )
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  list(tree = tree, mkd = mkd,
       model = MkPrime:::.FinalizeModel(
         MkPrimeModel(kPrimePrior = kPrimePrior), tree, mkd))
}

test_that("narrow slice_scalar holds the rate_log_sd prior at beta = 0", {
  skip_under_memcheck()
  fx <- SliceFixture()
  shape <- fx$model$rateLogSdShape
  rate <- fx$model$rateLogSdRate
  set.seed(2810)
  x <- vapply(seq_len(1000), function(r) {
    state <- MkPrime:::.InitState(fx$tree, fx$mkd, fx$model)
    state$rate_log_sd <- rgamma(1, shape, rate)
    state$log_prior <- MkPrime:::LogPrior(state, fx$model, fx$mkd)
    dataPtr <- MkPrime:::.InitMcmcData(fx$mkd, fx$model)
    statePtr <- MkPrime:::.InitMcmcChain(state)
    MkPrime:::fill_partition_cache(dataPtr, statePtr)
    MkPrime:::allocate_cl_workspace(dataPtr, statePtr)
    for (i in 1:50) {
      MkPrime:::do_move_cpp(dataPtr, statePtr, 19L, 2L, 0.05, 0.5, 1L, 0)
    }
    MkPrime:::get_mcmc_state(statePtr)$rateLogSd
  }, numeric(1))
  p <- ks.test(x, "pgamma", shape, rate)$p.value
  expect_gt(p, 1e-4, label = paste("KS p =", signif(p, 2)))
})

test_that("narrow slice_kprime_hyper holds the beta_geometric prior", {
  skip_slow_tests()
  skip_under_memcheck()
  fx <- SliceFixture("beta_geometric")
  trans <- which(fx$mkd$type == "transformational")
  # Exact joint draws of (alpha, beta, u) under the prior capped at K: each u
  # by rejection from the untruncated mixture.
  n <- fx$model$kprimeTruncK - fx$mkd$kObs[trans] + 1L
  Draw <- function() {
    a <- rexp(1)
    b <- rexp(1)
    u <- rep(NA_real_, length(trans))
    while (anyNA(u)) {
      todo <- which(is.na(u))
      d <- floor(log(runif(length(todo))) / log1p(-rbeta(length(todo), a, b)))
      u[todo] <- ifelse(d < n[todo], d, NA_real_)
    }
    list(a = a, b = b, u = u)
  }
  set.seed(2811)
  s <- vapply(seq_len(3000), function(r) {
    d <- Draw()
    state <- MkPrime:::.InitState(fx$tree, fx$mkd, fx$model)
    state$kprime_alpha <- d$a
    state$kprime_beta <- d$b
    state$kPrime[trans] <- fx$mkd$kObs[trans] + as.integer(d$u)
    state$log_prior <- MkPrime:::LogPrior(state, fx$model, fx$mkd)
    dataPtr <- MkPrime:::.InitMcmcData(fx$mkd, fx$model)
    statePtr <- MkPrime:::.InitMcmcChain(state)
    # paramCode 0: s = log(alpha + beta), which the cap binds on most.
    for (i in 1:50) {
      MkPrime:::do_move_cpp(dataPtr, statePtr, 29L, 0L, 0.05, 0.5, 1L, 0)
    }
    st <- MkPrime:::get_mcmc_state(statePtr)
    log(st$kprimeAlpha + st$kprimeBeta)
  }, numeric(1))
  # alpha + beta ~ Gamma(2, 1).
  p <- ks.test(exp(s), "pgamma", 2)$p.value
  expect_gt(p, 1e-4, label = paste("KS p =", signif(p, 2)))
})

# #516: at beta = 0 the test above cannot see a sampler that ignores beta, and
# its 4 x 3 likelihood is nearly flat in sigma. Here the data pull sigma well
# away from its prior, and at beta = 0.3 the tempered target, exact on a grid
# in u = log(sigma), differs from both the prior and the posterior.
test_that("slice_scalar targets the tempered rate_log_sd posterior", {
  skip_under_memcheck()
  set.seed(516)
  nTip <- 12L
  mat <- cbind(matrix(sample.int(2, nTip * 25, TRUE) - 1L, nTip),
               matrix(sample.int(3, nTip * 25, TRUE) - 1L, nTip))
  dimnames(mat) <- list(paste0("t", seq_len(nTip)), NULL)
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)
  tree <- Preorder(NJTree(pd, edgeLengths = TRUE))
  tree$edge.length <- pmax(tree$edge.length, 0.05)
  model <- MkPrime:::.FinalizeModel(MkPrimeModel(), tree, mkd)
  base <- MkPrime:::.InitState(tree, mkd, model)
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  Chain <- function(sd) {
    state <- base
    state$rate_log_sd <- sd
    state$log_prior <- MkPrime:::LogPrior(state, model, mkd)
    statePtr <- MkPrime:::.InitMcmcChain(state)
    # Recomputes logLik at this sd, which the slice height reads.
    MkPrime:::fill_partition_cache(dataPtr, statePtr)
    MkPrime:::allocate_cl_workspace(dataPtr, statePtr)
    statePtr
  }

  beta <- 0.3
  # The likelihood is NaN beyond sigma ~ 39, where the prior mass is ~e^-39.
  u <- seq(-4, 3.5, length.out = 1000)
  logLik <- vapply(exp(u), function(sd) get_mcmc_state(Chain(sd))$logLik, 0)
  logTarget <- dgamma(exp(u), model$rateLogSdShape, model$rateLogSdRate,
                      log = TRUE) + u + beta * logLik
  cdf <- cumsum(exp(logTarget - max(logTarget)))
  cdf <- cdf / cdf[length(cdf)]

  # Exact starting draws would pass a kernel that never moves.
  res <- vapply(seq_len(150), function(r) {
    start <- exp(approx(cdf, u, runif(1), ties = "ordered", rule = 2)$y)
    statePtr <- Chain(start)
    for (i in 1:20) {
      MkPrime:::do_move_cpp(dataPtr, statePtr, 19L, 2L, 1, 0.5, 1L, beta)
    }
    end <- get_mcmc_state(statePtr)$rateLogSd
    c(end, end != start)
  }, numeric(2))
  expect_gt(sum(res[2, ]), 140)
  x <- res[1, ]
  p <- ks.test(log(x), approxfun(u, cdf, yleft = 0, yright = 1,
                                 ties = "ordered"))$p.value
  expect_gt(p, 1e-4, label = paste("KS p =", signif(p, 2)))
})
