.InitValuesFixture <- function(neo = integer(0)) {
  set.seed(4120)
  tree <- Preorder(RandomTree(8, root = FALSE))
  tree$edge.length <- rexp(nrow(tree$edge), 5)
  mat <- matrix(sample(0:2, 8 * 12, replace = TRUE), 8,
                dimnames = list(tree$tip.label, NULL))
  mat[1:2, ] <- 0L
  mat[3, ] <- 1L
  mkd <- suppressWarnings(MkPrimeData(MatrixToPhyDat(mat), neomorphic = neo))
  model <- MkPrime:::.FinalizeModel(MkPrimeModel(), tree, mkd)
  list(tree = tree, mkd = mkd, model = model)
}

test_that("initValues = NULL leaves the initial state unchanged", {
  fx <- .InitValuesFixture()
  expect_identical(
    MkPrime:::.InitState(fx$tree, fx$mkd, fx$model, initValues = NULL),
    MkPrime:::.InitState(fx$tree, fx$mkd, fx$model)
  )
})

test_that("initValues set the state and its likelihood", {
  fx <- .InitValuesFixture()
  nEdge <- nrow(fx$tree$edge)
  rel <- seq_len(nEdge)
  kp <- fx$mkd$kObs + 1L
  st <- MkPrime:::.InitState(fx$tree, fx$mkd, fx$model, initValues = list(
    tree_length = 2.5, rel_br_lengths = rel, rate_loss = 1.7,
    rate_log_sd = 0.2, kPrime = kp
  ))
  expect_equal(st$tree_length, 2.5)
  expect_equal(st$rel_br_lengths, rel / sum(rel))
  expect_equal(st$tree$edge.length, 2.5 * rel / sum(rel))
  expect_identical(st$kPrime, as.integer(kp))
  expected <- MkPrime:::.MkpLogLikelihood(
    st$tree, fx$mkd, kPrime = kp, rate_loss = 1.7, rate_log_sd = 0.2,
    nCat = fx$model$nCat, coding = fx$model$coding, rate_neo = 1,
    relabel = fx$model$relabel, model = fx$model,
    p = st$p %||% 0.5, kprimeAlpha = st$kprime_alpha %||% 1,
    kprimeBeta = st$kprime_beta %||% 1
  )
  expect_identical(st$log_lik, expected)
  expect_identical(st$log_prior, LogPrior(st, fx$model, fx$mkd))
})

test_that("invalid initValues are rejected", {
  fx <- .InitValuesFixture()
  init <- function(...) {
    MkPrime:::.InitState(fx$tree, fx$mkd, fx$model, initValues = list(...))
  }
  expect_error(init(rate_los = 2), "Unknown")
  expect_error(init(tree_length = -1), "positive")
  expect_error(init(rate_log_sd = -0.1), "positive")
  # No sigma move can leave 0, so the chain would hold it there (#508).
  expect_error(init(rate_log_sd = 0), "positive")
  expect_error(init(rel_br_lengths = 1:3), "one positive value per edge")
  expect_error(init(kPrime = fx$mkd$kObs - 1L), "valid k'")
  expect_error(init(rate_neo = 2), "no character is neomorphic")
  expect_error(MkPrime:::.InitState(fx$tree, fx$mkd, fx$model,
                                    initValues = list(2)), "named list")
})

test_that("RunMkPrime starts every chain from initValues", {
  fx <- .InitValuesFixture()
  mcmc <- MkPrimeMCMC(nIter = 20L, thin = 10L, minWarmup = 10L,
                      maxWarmup = 10L, autoTune = FALSE, nRuns = 1L,
                      nChains = 2L, logFile = tempfile(fileext = ".log"),
                      checkpointFile = tempfile(fileext = ".ckp"))
  captured <- NULL
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, initialState, ...) {
      captured <<- initialState
      stop("captured")
    }
  )
  expect_error(
    RunMkPrime(fx$mkd, fx$tree, mcmc = mcmc,
               initValues = list(rate_loss = 3, rate_log_sd = 0.1)),
    "captured"
  )
  expect_identical(vapply(captured$chains, `[[`, 0, "rate_loss"), c(3, 3))
  expect_identical(vapply(captured$chains, `[[`, 0, "rate_log_sd"), c(0.1, 0.1))
})

test_that("initValues$kPrime respects the truncation cap K (#508)", {
  fx <- .InitValuesFixture()
  spec <- MkPrimeModel(kprimeTruncK = 10L)
  model <- MkPrime:::.FinalizeModel(spec, fx$tree, fx$mkd)
  Init <- function(k) {
    MkPrime:::.InitState(fx$tree, fx$mkd, model,
                         initValues = list(kPrime = rep(k, fx$mkd$nChar)))
  }
  expect_error(Init(50L), "valid k'")
  expect_true(is.finite(Init(10L)$log_prior))
})

test_that("initValues$kPrime is refused under marginal_k (#508)", {
  fx <- .InitValuesFixture()
  model <- MkPrime:::.FinalizeModel(MkPrimeModel(kPrimePrior = "geometric",
                                                 likelihoodMode = "marginal_k"),
                                    fx$tree, fx$mkd)
  expect_error(
    MkPrime:::.InitState(fx$tree, fx$mkd, model,
                         initValues = list(kPrime = fx$mkd$kObs)),
    "marginal_k"
  )
})

test_that("rel_br_lengths follow the edge order of the tree supplied (#508)", {
  fx <- .InitValuesFixture()
  # Postorder edges and a tip order unlike the data's: both are rewritten
  # before the chains start.
  tree <- Postorder(RenumberTips(fx$tree, rev(fx$tree$tip.label)))
  rel <- seq_len(nrow(tree$edge))
  captured <- NULL
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, initialState, ...) {
      captured <<- initialState
      stop("captured")
    }
  )
  mcmc <- MkPrimeMCMC(nIter = 20L, nRuns = 1L, autoTune = FALSE,
                      minWarmup = 10L, maxWarmup = 10L,
                      logFile = tempfile(fileext = ".log"),
                      checkpointFile = tempfile(fileext = ".ckp"))
  expect_error(
    RunMkPrime(fx$mkd, tree, mcmc = mcmc,
               initValues = list(rel_br_lengths = rel)),
    "captured"
  )
  chain <- captured$chains[[1]]
  started <- structure(
    list(edge = chain$edge, tip.label = rownames(fx$mkd$matrix),
         Nnode = nrow(chain$edge) - fx$mkd$nTip + 1L),
    class = "phylo"
  )
  given <- setNames(rel / sum(rel), MkPrime:::.CladeKeys(tree))
  expect_equal(chain$rel_br_lengths,
               unname(given[MkPrime:::.CladeKeys(started)]))
  expect_equal(chain$tree_length, sum(tree$edge.length))
})

test_that("a start state the prior excludes is refused (#508)", {
  fx <- .InitValuesFixture()
  local_mocked_bindings(
    LogPrior = function(...) -Inf,
    .RunMkPrimeSingleRun = function(...) stop("captured")
  )
  mcmc <- MkPrimeMCMC(nIter = 20L, nRuns = 1L, autoTune = FALSE,
                      minWarmup = 10L, maxWarmup = 10L,
                      logFile = tempfile(fileext = ".log"),
                      checkpointFile = tempfile(fileext = ".ckp"))
  expect_error(RunMkPrime(fx$mkd, fx$tree, mcmc = mcmc), "log-prior")
})

test_that("every run starts at the given rel_br_lengths (#508)", {
  fx <- .InitValuesFixture()
  initRun <- MkPrime:::.InitRun
  started <- list()
  local_mocked_bindings(
    .InitRun = function(...) {
      r <- initRun(...)
      started[[length(started) + 1L]] <<- r$chains[[1]]$rel_br_lengths
      if (length(started) == 2L) stop("captured")
      r
    }
  )
  rel <- seq_len(nrow(fx$tree$edge))
  mcmc <- MkPrimeMCMC(nIter = 20L, nRuns = 2L, nCore = 1L, autoTune = FALSE,
                      minWarmup = 10L, maxWarmup = 10L,
                      logFile = tempfile(fileext = ".log"),
                      checkpointFile = tempfile(fileext = ".ckp"))
  expect_error(
    RunMkPrime(fx$mkd, fx$tree, mcmc = mcmc, fixTopology = TRUE,
               initValues = list(rel_br_lengths = rel)),
    "captured"
  )
  expect_equal(started[[2]], started[[1]])
})

test_that("rel_br_lengths on a polytomous tree reach the chains (#508)", {
  fx <- .InitValuesFixture()
  poly <- TreeTools::CollapseNode(fx$tree, fx$mkd$nTip + 2L)
  rel <- seq_len(nrow(poly$edge))
  captured <- NULL
  local_mocked_bindings(
    .RunMkPrimeSingleRun = function(mkd, model, mcmc, initialState, ...) {
      captured <<- initialState
      stop("captured")
    }
  )
  mcmc <- MkPrimeMCMC(nIter = 20L, nRuns = 1L, autoTune = FALSE,
                      minWarmup = 10L, maxWarmup = 10L,
                      logFile = tempfile(fileext = ".log"),
                      checkpointFile = tempfile(fileext = ".ckp"))
  expect_error(suppressWarnings(
    RunMkPrime(fx$mkd, poly, mcmc = mcmc,
               initValues = list(rel_br_lengths = rel))
  ), "captured")
  started <- captured$chains[[1]]$rel_br_lengths
  expect_length(started, nrow(captured$chains[[1]]$edge))
  expect_equal(sum(started), 1)
  expect_true(all(started > 0))
})
