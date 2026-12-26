# Tests for Gibbs kPrime sweep (moveType 25) and block kPrime shift (moveType 26)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

.trans_tree <- function() {
  read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
}

.trans_pd <- function() {
  mat <- matrix(c(0, 1, 2, 0,
                  0, 1, 0, 1), 4, 2,
                dimnames = list(paste0("t", 1:4), NULL))
  MatrixToPhyDat(mat)
}

# Set up C++ data and state pointers from tree + phyDat
.setup_cpp <- function(tree, pd) {
  tree <- Preorder(tree)
  mkd   <- MkPrimeData(pd)
  model <- MkPrimeModel()
  model <- MkPrime:::.FinalizeModel(model, tree, mkd)
  state0   <- MkPrime:::.InitState(tree, mkd, model)
  dataPtr  <- MkPrime:::.InitMcmcData(mkd, model)
  statePtr <- MkPrime:::.InitMcmcChain(state0)
  fill_partition_cache(dataPtr, statePtr)
  allocate_cl_workspace(dataPtr, statePtr)
  list(mkd = mkd, dataPtr = dataPtr, statePtr = statePtr)
}

# ---------------------------------------------------------------------------
# .BuildMoves wiring
# ---------------------------------------------------------------------------

test_that("gibbs_kPrime and block_kPrime appear for transformational data", {
  mkd <- MkPrimeData(.trans_pd())
  nEdge <- 2 * NTip(.trans_tree()) - 3L
  nTrans <- sum(mkd$type == "transformational")
  moves <- MkPrime:::.BuildMoves(nEdge, nTrans, hasNeo = FALSE,
                                 mcmc = MkPrimeMCMC(), fixTopology = FALSE)
  move_names <- vapply(moves, `[[`, character(1), "name")
  expect_true("gibbs_kPrime" %in% move_names)
  expect_true("block_kPrime" %in% move_names)
})

test_that("gibbs_kPrime and block_kPrime absent when nTrans = 0", {
  mat <- matrix(c(0, 1, 0, 1), 4, 1,
                dimnames = list(paste0("t", 1:4), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd, knownStates = c("1" = 2L))
  moves <- MkPrime:::.BuildMoves(5L, nTrans = 0L, hasNeo = FALSE,
                                 mcmc = MkPrimeMCMC(), fixTopology = FALSE)
  move_names <- vapply(moves, `[[`, character(1), "name")
  expect_false("gibbs_kPrime" %in% move_names)
  expect_false("block_kPrime" %in% move_names)
})

test_that(".kMoveTypes maps new kPrime moves", {
  mt <- MkPrime:::.kMoveTypes
  expect_identical(mt[["gibbs_kPrime"]], 25L)
  expect_identical(mt[["block_kPrime"]], 26L)
})

# ---------------------------------------------------------------------------
# Gibbs kPrime sweep (moveType 25)
# ---------------------------------------------------------------------------

test_that("gibbs_kprime_sweep always accepts", {
  set.seed(8412)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())

  accepted <- 0L
  for (i in seq_len(30L)) {
    if (do_move_cpp(setup$dataPtr, setup$statePtr, 25L, 0L,
                    0.5, 0.5, 1L, 1.0))
      accepted <- accepted + 1L
  }
  expect_equal(accepted, 30L)
})

test_that("gibbs_kprime_sweep preserves kPrime >= kObs", {
  set.seed(2019)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())

  for (i in seq_len(50L))
    do_move_cpp(setup$dataPtr, setup$statePtr, 25L, 0L, 0.5, 0.5, 1L, 1.0)

  st <- get_mcmc_state(setup$statePtr)
  expect_true(all(st$kPrime >= setup$mkd$kObs))
})

test_that("gibbs_kprime_sweep leaves logLik/logPrior finite", {
  set.seed(5517)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())

  for (i in seq_len(20L))
    do_move_cpp(setup$dataPtr, setup$statePtr, 25L, 0L, 0.5, 0.5, 1L, 1.0)

  st <- get_mcmc_state(setup$statePtr)
  expect_true(is.finite(st$logLik))
  expect_true(is.finite(st$logPrior))
})

test_that("gibbs_kprime_sweep can explore k' > kObs with long branches", {
  # Long branches make hidden states plausible
  set.seed(4871)
  tree <- rtree(8, rooted = FALSE)
  tree$edge.length <- tree$edge.length * 10
  tree <- Preorder(tree)

  mat <- matrix(sample(0:2, 8 * 5, replace = TRUE), 8, 5,
                dimnames = list(tree$tip.label, NULL))
  pd <- MatrixToPhyDat(mat)
  setup <- .setup_cpp(tree, pd)

  kp_init <- get_mcmc_state(setup$statePtr)$kPrime
  expect_equal(kp_init, setup$mkd$kObs)

  # Gibbs samples from the full conditional, so k' need not still be above
  # kObs at the end: track the running maximum across the sweep instead.
  kp_max <- kp_init
  for (i in seq_len(100L)) {
    do_move_cpp(setup$dataPtr, setup$statePtr, 25L, 0L, 0.5, 0.5, 1L, 1.0)
    kp_max <- pmax(kp_max, get_mcmc_state(setup$statePtr)$kPrime)
  }

  # Every character must have been visited above its observed state count;
  # a sweep pinned at k' == kObs would leave kp_max at kp_init.
  expect_true(all(kp_max > setup$mkd$kObs))
  expect_true(is.finite(get_mcmc_state(setup$statePtr)$logLik))
})

test_that("gibbs_kprime_sweep logLik matches full recomputation", {
  set.seed(3328)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())

  for (i in seq_len(10L))
    do_move_cpp(setup$dataPtr, setup$statePtr, 25L, 0L, 0.5, 0.5, 1L, 1.0)

  st <- get_mcmc_state(setup$statePtr)
  fresh_ll <- eval_full_loglik_cpp(setup$dataPtr, setup$statePtr)
  expect_equal(st$logLik, fresh_ll, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Block kPrime shift (moveType 26)
# ---------------------------------------------------------------------------

test_that("block_kprime_shift preserves kPrime >= kObs", {
  set.seed(6199)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())

  # Push kPrime up first so downward shifts can be tested
  for (i in seq_len(50L))
    do_move_cpp(setup$dataPtr, setup$statePtr, 25L, 0L, 0.5, 0.5, 1L, 1.0)

  for (i in seq_len(50L))
    do_move_cpp(setup$dataPtr, setup$statePtr, 26L, 0L, 0.5, 0.5, 3L, 1.0)

  st <- get_mcmc_state(setup$statePtr)
  expect_true(all(st$kPrime >= setup$mkd$kObs))
})

test_that("block_kprime_shift leaves logLik/logPrior finite", {
  set.seed(9811)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())

  for (i in seq_len(30L))
    do_move_cpp(setup$dataPtr, setup$statePtr, 26L, 0L, 0.5, 0.5, 2L, 1.0)

  st <- get_mcmc_state(setup$statePtr)
  expect_true(is.finite(st$logLik))
  expect_true(is.finite(st$logPrior))
})

test_that("int_walk never proposes a null shift (#304)", {
  set.seed(304)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())
  nTrans <- sum(setup$mkd$type == "transformational")
  transIdx0 <- which(setup$mkd$type == "transformational") - 1L
  nNull <- 0L
  for (i in seq_len(300L)) {
    ci <- transIdx0[(i - 1L) %% nTrans + 1L]
    # `+ 0L` copies: the returned vector shares the live state's memory.
    before <- get_mcmc_state(setup$statePtr)$kPrime + 0L
    accepted <- do_move_cpp(setup$dataPtr, setup$statePtr, 7L, ci,
                            0.5, 0.5, 1L, 1.0)
    if (accepted && identical(get_mcmc_state(setup$statePtr)$kPrime, before)) {
      nNull <- nNull + 1L
    }
  }
  # A null shift scored as an acceptance would hold the window controller
  # at >= 1/3 acceptance whatever the posterior; block_kPrime draws its
  # shift from the same helper.
  expect_identical(nNull, 0L)
})

test_that("block_kprime_shift logLik matches full recomputation", {
  set.seed(4207)
  setup <- .setup_cpp(.trans_tree(), .trans_pd())

  for (i in seq_len(20L))
    do_move_cpp(setup$dataPtr, setup$statePtr, 26L, 0L, 0.5, 0.5, 2L, 1.0)

  st <- get_mcmc_state(setup$statePtr)
  fresh_ll <- eval_full_loglik_cpp(setup$dataPtr, setup$statePtr)
  expect_equal(st$logLik, fresh_ll, tolerance = 1e-10)
})

test_that("gibbs_kprime_sweep leaves a k' beyond its window in place (#678)", {
  tree <- Preorder(.trans_tree())
  mkd <- MkPrimeData(.trans_pd())
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(kPrimePrior = "geometric"), tree, mkd)
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  StateAt <- function(kPrime) {
    state0 <- MkPrime:::.InitState(tree, mkd, model)
    state0$kPrime[] <- as.integer(kPrime)
    state0$p <- 0.9  # A steep prior ends the window well short of K
    statePtr <- MkPrime:::.InitMcmcChain(state0)
    fill_partition_cache(dataPtr, statePtr)
    allocate_cl_workspace(dataPtr, statePtr)
    statePtr
  }
  Sweep <- function(statePtr) {
    do_move_cpp(dataPtr, statePtr, 25L, 0L, 0.5, 0.5, 1L, 1.0)
    get_mcmc_state(statePtr)$kPrime
  }
  nCand <- MkPrime:::kprime_sweep_candidates(dataPtr, StateAt(mkd$kObs), 1)
  beyond <- mkd$kObs + nCand
  expect_true(all(beyond <= model$kprimeTruncK))

  set.seed(678)
  expect_identical(Sweep(StateAt(beyond)), as.integer(beyond))
  # The last candidate is inside the window, so is redrawn...
  expect_true(all(Sweep(StateAt(beyond - 1L)) < beyond - 1L))
  # ...as is a k' above K, which has no prior mass.
  expect_true(all(Sweep(StateAt(model$kprimeTruncK + 1L)) < beyond))
})


test_that("Gibbs kPrime sweep at beta = 0 never draws a zero-likelihood k' (#383)", {
  # Near a tree length of 1e-322 the likelihood is subnormal for k' = 2 but
  # underflows to zero for k' = 3, where 0 * -Inf would give k' = 3 a NaN
  # weight that the categorical draw picks. The exact window depends on
  # floating-point rounding, so it is located rather than hard-coded.
  tree <- Preorder(.trans_tree())
  pd <- MatrixToPhyDat(matrix(c(0, 0, 1, 1), 4, 1,
                              dimnames = list(paste0("t", 1:4), NULL)))
  mkd <- MkPrimeData(pd)
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(coding = "none", kPrimePrior = "geometric",
                 expSteps = 1), tree, mkd)
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  StateAt <- function(treeLength) {
    state0 <- MkPrime:::.InitState(tree, mkd, model)
    state0$tree_length <- treeLength
    statePtr <- MkPrime:::.InitMcmcChain(state0)
    fill_partition_cache(dataPtr, statePtr)
    allocate_cl_workspace(dataPtr, statePtr)
    statePtr
  }
  NCand <- function(logLength) {
    MkPrime:::kprime_sweep_candidates(dataPtr, StateAt(10^logLength), 0)
  }
  # Bisect on log10(tree length) between a length at which k' = 3 is
  # evaluated and one at which k' = 2 already has zero likelihood.
  hi <- -310
  lo <- -324
  expect_gt(NCand(hi), 2L)
  expect_equal(NCand(lo), 1L)
  for (i in 1:60) {
    mid <- (hi + lo) / 2
    nCand <- NCand(mid)
    if (nCand == 2L) break
    if (nCand > 2L) hi <- mid else lo <- mid
  }
  if (nCand != 2L) {
    skip(paste("k' = 2 and 3 lose their likelihood at the same tree length",
               "on this platform; no state isolates a zero-likelihood k'."))
  }
  statePtr <- StateAt(10^mid)

  sweep <- list(name = "gibbs_kPrime", type = "gibbs_kprime_sweep",
                target = NULL, weight = 1, dim = 1L)
  set.seed(3830)
  for (i in 1:10) {
    MkPrime:::.DoMove(sweep, statePtr, tuning = MkPrimeMCMC()$tuning,
                      beta = 0, transIdx = 1L, mcmcData = dataPtr)
    state <- get_mcmc_state(statePtr)
    expect_equal(state$kPrime, 2L)
    expect_true(is.finite(state$logLik))
  }
})
