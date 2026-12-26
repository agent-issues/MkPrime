# Tests for MkPrimeModel, LogPrior (M-014), and Fitch parsimony (M-026)

test_that("MkPrimeModel creates valid object with defaults", {
  model <- MkPrimeModel()
  expect_s3_class(model, "MkPrimeModel")
  expect_equal(model$coding, "variable")
  expect_equal(model$nCat, 6L)
  expect_true(model$relabel)
  expect_equal(model$treeLengthShape, 2)
  expect_null(model$treeLengthRate)
  expect_null(model$expSteps)
})


test_that("MkPrimeModel accepts custom parameters", {
  model <- MkPrimeModel(
    coding = "none", nCat = 4L,
    treeLengthShape = 3, expSteps = 50,
    rateLossMeanlog = 1, rateLossSdlog = 0.5
  )
  expect_equal(model$coding, "none")
  expect_equal(model$nCat, 4L)
  expect_equal(model$expSteps, 50)
  expect_equal(model$treeLengthRate, 3 / 50)
})


test_that(".FinalizeModel computes defaults", {
  model <- MkPrimeModel()
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,t3:0.3);")

  mat <- matrix(c(0, 1, 0, 0, 1, 2), 3, 2,
                dimnames = list(c("t1", "t2", "t3"), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)

  model <- MkPrime:::.FinalizeModel(model, tree, mkd)
  expect_true(!is.null(model$expSteps))
  expect_true(model$expSteps > 0)
  expect_true(!is.null(model$treeLengthRate))
  expect_true(model$treeLengthRate > 0)
})


test_that("LogPrior matches manual density calculations", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 0, 1), 4, 1,
                dimnames = list(paste0("t", 1:4), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)
  # Explicit `geometric` prior because the manual calculation below assumes
  # the unconvoluted geometric density on k'.  The default
  # (`empirical_geometric`) uses a convolution and would give a different
  # value.
  model <- MkPrimeModel(expSteps = 10, kPrimePrior = "geometric")

  state <- list(
    tree_length = 0.5,
    rel_br_lengths = tree$edge.length / sum(tree$edge.length),
    rate_loss = 1.5,
    rate_log_sd = 0.3,
    kPrime = 3L,
    p = 0.4
  )

  lp <- MkPrime:::LogPrior(state, model, mkd)

  # Manual calculation
  expected <- dgamma(0.5, shape = 2, rate = 2 / 10, log = TRUE) +
    lfactorial(length(state$rel_br_lengths) - 1L) +
    dgamma(0.3, shape = 1, rate = 1, log = TRUE) +
    # k' geometric: u = 3 - 2 = 1, log(p) + u*log(1-p)
    log(0.4) + 1 * log1p(-0.4) +
    dbeta(0.4, 1, 1, log = TRUE)
  # No rate_loss prior since no neomorphic chars

  expect_equal(lp, expected, tolerance = 1e-12)
})


test_that("LogPrior's truncated geometric starts at 2, whatever kObs", {
  # kObs = 3 and a small K make an offset from kObs, or a normaliser over
  # [kObs, K], visible.
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 2, 0), 4, 1,
                dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  expect_equal(mkd$kObs, 3L)

  K <- 6L
  p <- 0.4
  state <- list(
    tree_length = 0.5,
    rel_br_lengths = tree$edge.length / sum(tree$edge.length),
    rate_loss = 1.5,
    rate_log_sd = 0.3,
    kPrime = 5L,
    p = p
  )

  # Everything except the k' term, which is the piece under test.
  log1mP <- log1p(-p)
  shared <- dgamma(0.5, shape = 2, rate = 2 / 10, log = TRUE) +
    lfactorial(length(state$rel_br_lengths) - 1L) +
    dgamma(0.3, shape = 1, rate = 1, log = TRUE) +
    dbeta(p, 1, 1, log = TRUE)

  # P(k') propto p (1-p)^(k'-2) on k' in [2, K].
  model <- MkPrimeModel(expSteps = 10, kPrimePrior = "geometric",
                        kprimeTruncK = K)
  expect_equal(
    MkPrime:::LogPrior(state, model, mkd),
    shared + log(p) + (5 - 2) * log1mP - log1p(-exp((K - 1) * log1mP)),
    tolerance = 1e-12
  )

  # k' outside the truncated support carries no mass.
  state$kPrime <- K + 1L
  expect_equal(MkPrime:::LogPrior(state, model, mkd), -Inf)
})


test_that("LogPrior includes rate_loss for neomorphic chars", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 0, 1), 4, 1,
                dimnames = list(paste0("t", 1:4), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd, neomorphic = 1L)
  # Non-default hyperparameters, so a term wired to the wrong ones (e.g. the
  # rate_neo pair, or the LogNormal(0, 2) the argument defaults to) differs.
  model <- MkPrimeModel(expSteps = 10,
                        rateLossMeanlog = log(2), rateLossSdlog = 0.73)

  state <- list(
    tree_length = 1.0,
    rel_br_lengths = tree$edge.length / sum(tree$edge.length),
    rate_loss = 2.0,
    rate_log_sd = 0.5,
    kPrime = 2L,
    p = 0.5
  )

  # All-neomorphic data, so there is no k' term: the total is exactly the
  # tree-length, branch-simplex, rate_loss and rate_log_sd densities.
  expected <- dgamma(1.0, shape = 2, rate = 2 / 10, log = TRUE) +
    lfactorial(length(state$rel_br_lengths) - 1L) +
    dlnorm(2.0, meanlog = log(2), sdlog = 0.73, log = TRUE) +
    dgamma(0.5, shape = 1, rate = 1, log = TRUE)

  expect_equal(MkPrime:::LogPrior(state, model, mkd), expected,
               tolerance = 1e-12)

  # The rate_loss term is the only one that moves with rate_loss.
  state2 <- state
  state2$rate_loss <- 1.0
  expect_equal(
    MkPrime:::LogPrior(state, model, mkd) -
      MkPrime:::LogPrior(state2, model, mkd),
    dlnorm(2.0, meanlog = log(2), sdlog = 0.73, log = TRUE) -
      dlnorm(1.0, meanlog = log(2), sdlog = 0.73, log = TRUE),
    tolerance = 1e-12
  )
})


test_that("LogPrior returns -Inf for invalid parameter values", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,t3:0.3);")
  mat <- matrix(c(0, 1, 0), 3, 1,
                dimnames = list(c("t1", "t2", "t3"), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)
  model <- MkPrimeModel(expSteps = 10)

  base_state <- list(
    tree_length = 0.5,
    rel_br_lengths = tree$edge.length / sum(tree$edge.length),
    rate_loss = 1.0,
    rate_log_sd = 0.3,
    kPrime = 2L,
    p = 0.5
  )

  # Negative tree_length
  bad <- base_state
  bad$tree_length <- -1
  expect_equal(MkPrime:::LogPrior(bad, model, mkd), -Inf)

  # Negative rate_log_sd
  bad <- base_state
  bad$rate_log_sd <- -0.1
  expect_equal(MkPrime:::LogPrior(bad, model, mkd), -Inf)
})


test_that("LogPrior: k' prior favors kObs when p is high", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,t3:0.3);")
  mat <- matrix(c(0, 1, 0), 3, 1,
                dimnames = list(c("t1", "t2", "t3"), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)
  model <- MkPrimeModel(expSteps = 10)

  state_low_k <- list(
    tree_length = 0.5,
    rel_br_lengths = tree$edge.length / sum(tree$edge.length),
    rate_loss = 1.0,
    rate_log_sd = 0.3,
    kPrime = 2L,
    p = 0.9
  )
  state_high_k <- state_low_k
  state_high_k$kPrime <- 10L

  lp_low <- MkPrime:::LogPrior(state_low_k, model, mkd)
  lp_high <- MkPrime:::LogPrior(state_high_k, model, mkd)

  # High p means geometric is concentrated near 0 (kObs)
  expect_gt(lp_low, lp_high)
})


test_that("Fitch parsimony matches hand calculation", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  # Char 1: (0,0,1,1) -> 1 change; Char 2: (0,1,0,1) -> 2 changes
  mat <- matrix(c(0, 0, 1, 1, 0, 1, 0, 1), 4, 2,
                dimnames = list(paste0("t", 1:4), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)

  expect_equal(MkPrime:::.FitchScore(tree, mkd), 3L)
})


test_that("Fitch score used for expSteps default", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 0, 1, 1, 0, 1, 0, 1), 4, 2,
                dimnames = list(paste0("t", 1:4), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)

  model <- MkPrimeModel()
  finalized <- MkPrime:::.FinalizeModel(model, tree, mkd)
  expect_equal(finalized$expSteps, 3 / 2)
  expect_equal(finalized$treeLengthRate, 2 / (3 / 2))
})


test_that("LogPrior rejects an unresolved treeLengthRate", {
  tree <- ape::read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 0, 1), 4, 1,
                dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  state <- list(
    tree_length    = 0.5,
    rel_br_lengths = tree$edge.length / sum(tree$edge.length),
    rate_loss      = 1.0,
    rate_log_sd    = 0.3,
    kPrime         = 2L,
    p              = 0.5
  )
  # dgamma(rate = NULL) yields numeric(0), evaporating the whole prior, so an
  # unresolved rate must abort rather than propagate.
  expect_error(LogPrior(state, MkPrimeModel(), mkd), "treeLengthRate")
  expect_length(LogPrior(state, MkPrimeModel(expSteps = 10), mkd), 1L)
})


test_that("print names the tree-length prior's unresolved rate", {
  unresolved <- capture.output(print(MkPrimeModel()), type = "message")
  expect_match(paste(unresolved, collapse = " "),
               "Gamma(2, auto: shape / expSteps)", fixed = TRUE)
  resolved <- capture.output(print(MkPrimeModel(expSteps = 10)),
                             type = "message")
  expect_match(paste(resolved, collapse = " "), "Gamma(2, 0.2)", fixed = TRUE)
})


test_that(".TreeLengthRate is the only resolution of treeLengthRate", {
  expect_error(MkPrime:::.TreeLengthRate(MkPrimeModel()), "treeLengthRate")
  expect_equal(MkPrime:::.TreeLengthRate(MkPrimeModel(expSteps = 8)), 2 / 8)
  expect_equal(MkPrime:::.TreeLengthRate(MkPrimeModel(treeLengthRate = 3)), 3)
})


test_that("empiricalNObs is read from this build, not a like-named one", {
  for (fn in list(MkPrime:::.FinalizeModel, MkPrime:::.EmpiricalNObs)) {
    expect_false(any(grepl('package = "MkPrime"', deparse(fn), fixed = TRUE)))
  }

  ns <- environment(MkPrime:::.EmpiricalNObs)
  e <- new.env(parent = emptyenv())
  utils::data("empiricalNObs", package = environmentName(ns), envir = e)
  expect_identical(MkPrime:::.EmpiricalNObs(), e$empiricalNObs)
})


test_that("Tree-length prior mean is per character, not per matrix (#62)", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 0, 1, 1, 0, 1, 0, 1), 4, 2,
                dimnames = list(paste0("t", 1:4), NULL))
  once <- MkPrime:::.FinalizeModel(MkPrimeModel(), tree,
                                   MkPrimeData(MatrixToPhyDat(mat)))
  thrice <- MkPrime:::.FinalizeModel(
    MkPrimeModel(), tree, MkPrimeData(MatrixToPhyDat(cbind(mat, mat, mat))))
  # Tree length is in changes per character, so copying the characters
  # leaves its prior unchanged.
  expect_equal(thrice$expSteps, once$expSteps)
  expect_equal(thrice$treeLengthRate, once$treeLengthRate)

  shape <- 3
  model <- MkPrime:::.FinalizeModel(MkPrimeModel(treeLengthShape = shape),
                                    tree, MkPrimeData(MatrixToPhyDat(mat)))
  expect_equal(shape / model$treeLengthRate, 3 / 2)
})


test_that("Per-character expSteps floors at one change per character", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 0, 1, 1, 0, 1, 0, 1), 4, 2,
                dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  mkd$matrix[] <- 0L
  model <- MkPrime:::.FinalizeModel(MkPrimeModel(), tree, mkd)
  expect_equal(model$expSteps, 1)
})


test_that("beta_geometric places its prior on k' - 2 (#48)", {
  tree <- read.tree(text = "((t1:0.1,t2:0.2):0.15,(t3:0.1,t4:0.3):0.2);")
  mat <- matrix(c(0, 1, 2, 0), 4, 1,
                dimnames = list(paste0("t", 1:4), NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat))
  expect_equal(mkd$kObs, 3L)
  K <- 6L
  state <- list(
    tree_length = 0.5,
    rel_br_lengths = tree$edge.length / sum(tree$edge.length),
    rate_loss = 1.5,
    rate_log_sd = 0.3,
    kPrime = 5L,
    kprime_alpha = 0.7,
    kprime_beta = 2
  )
  model <- MkPrimeModel(expSteps = 10, kPrimePrior = "beta_geometric",
                        kprimeTruncK = K)
  shared <- dgamma(0.5, shape = 2, rate = 2 / 10, log = TRUE) +
    lfactorial(length(state$rel_br_lengths) - 1L) +
    dgamma(0.3, shape = 1, rate = 1, log = TRUE) +
    dexp(0.7, log = TRUE) + dexp(2, log = TRUE)
  # P(k') propto B(alpha + 1, beta + k' - 2) on k' in [2, K], whatever kObs.
  w <- beta(0.7 + 1, 2 + (2:K) - 2)
  expect_equal(MkPrime:::LogPrior(state, model, mkd),
               shared + log(w[5 - 1] / sum(w)), tolerance = 1e-12)
})

test_that("Contradictory treeLengthRate and expSteps are refused (#642)", {
  expect_error(
    MkPrimeModel(treeLengthShape = 2, treeLengthRate = 100, expSteps = 5),
    "treeLengthRate.*0\\.02.*expSteps.*5"
  )
  expect_error(MkPrimeModel(treeLengthRate = 2 / 5.1, expSteps = 5),
               "disagree")
})

test_that("Agreeing treeLengthRate and expSteps are accepted and shown", {
  model <- MkPrimeModel(treeLengthShape = 2, treeLengthRate = 0.667,
                        expSteps = 3)
  expect_identical(model$treeLengthRate, 0.667)
  shown <- capture.output(print(model), type = "message")
  expect_match(paste(shown, collapse = " "), "expSteps: 3", fixed = TRUE)
  unset <- capture.output(print(MkPrimeModel()), type = "message")
  expect_no_match(unset, "expSteps: ", fixed = TRUE)
})

test_that("print marks an expSteps that does not set the prior mean", {
  model <- MkPrimeModel(treeLengthRate = 0.5)
  model$expSteps <- 1.5
  shown <- capture.output(print(model), type = "message")
  expect_match(paste(shown, collapse = " "), "not the prior mean")
})
