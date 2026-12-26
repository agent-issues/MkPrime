# GSPR-003: weighted_spr (moveType 13) leaves pi invariant.
#
# The move samples a branch-fraction bin, then draws the committed fraction
# from a Beta centred on that bin's midpoint.  The bin is auxiliary and is not
# carried in the state, so the fraction's proposal density is the Beta MIXTURE
# over bins; the components overlap far too heavily for one of them to stand
# in.  Derivation: dev/red-team/proofs/weighted-spr-hastings.md.
#
# At beta = 0 the target is the prior -- Uniform over labelled unrooted
# topologies, Dirichlet(1, ..., 1) over the edge fractions -- which is exactly
# i.i.d.-sampleable.  Starting each replicate from an exact draw therefore
# tests pi K^B = pi with no burn-in or mixing assumption.


# A fresh chain at the R state `start`
.WsprChain <- function(dataPtr, start) {
  statePtr <- MkPrime:::.InitMcmcChain(start)
  fill_partition_cache(dataPtr, statePtr)
  allocate_cl_workspace(dataPtr, statePtr)
  # Return:
  statePtr
}

# Log-likelihood at preorder `edge` with edge fractions `f`, under the parameters of `st`
.WsprLogLik <- function(dataPtr, st, edge, f) {
  cpp_log_likelihood_xptr(
    dataPtr, edge[, 1], edge[, 2], st$treeLength * f, st$kPrime, st$rateLoss,
    st$rateLogSd, st$rateNeo, st$p, st$kprimeAlpha, st$kprimeBeta
  )
}


test_that("weighted_spr holds the prior at beta = 0", {
  nTip <- 6L
  nEdge <- 2L * nTip - 3L
  tipLabel <- paste0("t", seq_len(nTip))
  nReps <- 1500L
  nSweeps <- 25L

  set.seed(41L)
  mat <- matrix(sample(0:1, nTip * 4L, replace = TRUE), nrow = nTip,
                dimnames = list(tipLabel, NULL))
  mkd <- suppressWarnings(MkPrimeData(MatrixToPhyDat(mat)))
  model <- MkPrimeModel()

  # An exact draw from the target: uniform topology, flat Dirichlet fractions.
  PiDraw <- function() {
    tree <- TreeTools::Preorder(
      ape::rtree(nTip, rooted = FALSE, tip.label = tipLabel))
    f <- rexp(nEdge)
    tree$edge.length <- f / sum(f)
    tree
  }
  Stats <- function(edge, f) {
    c(min(f), max(f), sum(f[edge[, 2] > nTip]))
  }

  sampled <- t(vapply(seq_len(nReps), function(r) {
    tree <- PiDraw()
    finalModel <- MkPrime:::.FinalizeModel(model, tree, mkd)
    dataPtr  <- MkPrime:::.InitMcmcData(mkd, finalModel)
    statePtr <- MkPrime:::.InitMcmcChain(
      MkPrime:::.InitState(tree, mkd, finalModel))
    fill_partition_cache(dataPtr, statePtr)
    allocate_cl_workspace(dataPtr, statePtr)
    for (i in seq_len(nSweeps))
      do_move_cpp(dataPtr, statePtr, 13L, 0L, 0.5, 0.5, 1L, 0.0)
    st <- get_mcmc_state(statePtr)
    Stats(st$edge, st$relBrLengths)
  }, numeric(3L)))

  reference <- t(vapply(seq_len(nReps * 10L), function(i) {
    tree <- PiDraw()
    Stats(tree$edge, tree$edge.length)
  }, numeric(3L)))

  # A single-component ratio drives fractions to the extremes, putting the
  # smallest 25% below its target mean at p ~ 1e-22.
  for (j in seq_len(3L)) {
    p <- suppressWarnings(ks.test(sampled[, j], reference[, j])$p.value)
    expect_gt(p, 1e-4)
  }
})


# The default start trees have a degree-2 root, 2n - 2 edges (#338).
test_that("weighted_spr holds the rooted prior at beta = 0", {
  skip_under_memcheck()
  set.seed(1306L)
  p <- .RootedInvarianceP(moveType = 13L, nMove = 25L, nReps = 1000L)
  expect_true(all(p > 1e-4), info = paste(signif(p, 2), collapse = ", "))
})


# The beta = 0 check above leaves every bin weight at 1, so it says nothing
# about how the weights enter the mixture.  Pin that separately against an
# independent R-side sum, and against the single component it replaces.
test_that("bin_mixture_log_density integrates over the bins", {
  nBins <- 10L
  conc <- 2 * nBins
  breaks <- c(0, qbeta(seq_len(nBins - 1L) / nBins, 0.25, 0.25), 1)
  mids <- 0.5 * (breaks[-1L] + breaks[-(nBins + 1L)])
  Component <- function(f, b) {
    dbeta(f, mids[b] * conc + 1, (1 - mids[b]) * conc + 1)
  }

  set.seed(20L)
  for (trial in seq_len(20L)) {
    weights <- exp(rnorm(nBins, sd = 2))
    f <- runif(1L)
    expected <- log(sum(weights * vapply(seq_len(nBins),
                                         function(b) Component(f, b),
                                         numeric(1L))))
    expect_equal(bin_mixture_log_density(weights, f, nBins), expected,
                 tolerance = 1e-12)
  }

  # Order matters: the weights are not interchangeable.
  weights <- c(5, rep(1, nBins - 1L))
  expect_false(isTRUE(all.equal(
    bin_mixture_log_density(weights, 0.9, nBins),
    bin_mixture_log_density(rev(weights), 0.9, nBins))))

  # A zero weight drops its component rather than poisoning the sum.
  weights <- c(0, rep(1, nBins - 1L))
  expect_equal(bin_mixture_log_density(weights, 0.5, nBins),
               log(sum(weights * vapply(seq_len(nBins),
                                        function(b) Component(0.5, b),
                                        numeric(1L)))),
               tolerance = 1e-12)
  expect_identical(bin_mixture_log_density(rep(0, nBins), 0.5, nBins), -Inf)
})


# At beta = 0 every bin weight is 1, so an offset between the forward and
# reverse mixtures goes unseen.  Five tips give fifteen unrooted topologies,
# whose tempered posterior mass integrates over the Dirichlet edge fractions by
# plain Monte Carlo.  weighted_spr never changes the pruned edge's length, so
# beta_simplex (moveType 4) alternates with it to mix the fractions.
test_that("weighted_spr samples the tempered topology posterior", {
  skip_under_memcheck()
  set.seed(562L)
  nTip <- 5L
  nEdge <- 2L * nTip - 3L
  nIter <- 5000L
  tipLabel <- paste0("t", seq_len(nTip))
  mat <- matrix(sample(0:1, nTip * 12L, replace = TRUE), nrow = nTip,
                dimnames = list(tipLabel, NULL))
  mkd <- suppressWarnings(MkPrimeData(TreeTools::MatrixToPhyDat(mat)))
  tree <- TreeTools::Preorder(TreeTools::RandomTree(tipLabel, root = FALSE))
  tree$edge.length <- rep(1 / nEdge, nEdge)
  model <- MkPrime:::.FinalizeModel(MkPrimeModel(), tree, mkd)
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  start <- MkPrime:::.InitState(tree, mkd, model)

  # Each internal edge as the smaller of its two tip bitmasks
  TopologyKey <- function(edge) {
    mask <- c(2 ^ (seq_len(nTip) - 1), numeric(nTip - 2L))
    for (i in rev(seq_len(nEdge))) {
      mask[[edge[i, 1]]] <- mask[[edge[i, 1]]] + mask[[edge[i, 2]]]
    }
    splits <- mask[edge[edge[, 2] > nTip, 2]]
    paste(sort(pmin(splits, 2 ^ nTip - 1 - splits)), collapse = " ")
  }
  topologies <- lapply(
    ape::as.phylo(0:14, nTip, tipLabel),
    function(t) TreeTools::Preorder(TreeTools::UnrootTree(t))
  )
  keys <- vapply(topologies, function(t) TopologyKey(t$edge), "")
  expect_length(unique(keys), 15L)

  st <- get_mcmc_state(.WsprChain(dataPtr, start))
  logLik <- vapply(topologies, function(t) {
    vapply(seq_len(2000L), function(i) {
      f <- rexp(nEdge)
      .WsprLogLik(dataPtr, st, t$edge, f / sum(f))
    }, numeric(1))
  }, numeric(2000L))

  for (beta in c(1, 0.4)) {
    ll <- beta * logLik
    target <- colMeans(exp(ll - max(ll)))
    target <- target / sum(target)

    statePtr <- .WsprChain(dataPtr, start)
    visited <- vapply(seq_len(nIter), function(i) {
      do_move_cpp(dataPtr, statePtr, 13L, 0L, 0.5, 0.5, 1L, beta)
      do_move_cpp(dataPtr, statePtr, 4L, 0L, 0.5, 5, 1L, beta)
      TopologyKey(get_mcmc_state(statePtr)$edge)
    }, "")
    visited <- factor(visited, keys)
    empirical <- as.numeric(table(visited)) / nIter
    batchFreq <- vapply(split(visited, rep(1:50, each = nIter / 50L)),
                        function(b) as.numeric(table(b)) / length(b),
                        numeric(length(keys)))
    z <- (empirical - target) / pmax(apply(batchFreq, 1, sd) / sqrt(50), 1e-3)
    # Over four seeds, at most 3.1; at least 8.7 if each direction's weights are
    # normalised by their own maximum.
    expect_lt(max(abs(z)), 6, label = paste("max |z| at beta", beta))
  }
})


# Every character conflicts with ((a, c), b, d), so the best bin of the current
# position lies more than 745 / beta log units below the best candidate, and
# its weights underflow as exponentials.  The acceptance probability is
# enumerable: two prune edges, with two candidates each.
test_that("weighted_spr accepts at its exact rate when bin weights underflow", {
  skip_under_memcheck()
  tipLabel <- c("a", "b", "c", "d")
  nChar <- 500L
  mat <- matrix(rep(c(0L, 0L, 1L, 1L), nChar), nrow = 4L,
                dimnames = list(tipLabel, NULL))
  mkd <- MkPrimeData(TreeTools::MatrixToPhyDat(mat),
                     neomorphic = seq_len(nChar))
  # Node 5 is the root; the prunable edges lead from node 6 to a and to c.
  edge <- rbind(c(5L, 6L), c(6L, 1L), c(6L, 3L), c(5L, 2L), c(5L, 4L))
  nBins <- 10L
  breaks <- c(0, qbeta(seq_len(nBins - 1L) / nBins, 0.25, 0.25), 1)
  mids <- 0.5 * (breaks[-1L] + breaks[-(nBins + 1L)])
  conc <- 2 * nBins
  LogSumExp <- function(x) max(x) + log(sum(exp(x - max(x))))
  LogMixture <- function(logW, f) {
    LogSumExp(logW + dbeta(f, mids * conc + 1, (1 - mids) * conc + 1,
                           log = TRUE))
  }

  # Midpoint rule over the quantiles of each bin's Beta
  nGrid <- 200L
  u <- (seq_len(nGrid) - 0.5) / nGrid

  AcceptRate <- function(dataPtr, st, len, beta) {
    LogW <- function(edge, LenAt) {
      beta * vapply(mids, function(f) {
        .WsprLogLik(dataPtr, st, edge, LenAt(f))
      }, numeric(1))
    }
    current <- .WsprLogLik(dataPtr, st, edge, len)
    byPrune <- vapply(2:3, function(prune) {
      sib <- 5L - prune
      merged <- len[[1L]] + len[[sib]]
      selfW <- LogW(edge, function(f) {
        replace(len, c(1L, sib), c(f, 1 - f) * merged)
      })
      reverse <- LogMixture(selfW, len[[1L]] / merged)
      candidates <- lapply(4:5, function(graft) {
        # The sibling takes the merged edge; node 6 moves onto `graft`
        grafted <- edge
        grafted[1L, 2L] <- edge[sib, 2L]
        grafted[graft, 2L] <- 6L
        grafted[sib, ] <- c(6L, edge[graft, 2L])
        preorder <- c(graft, 2:3, 1L, 9L - graft)
        grafted <- grafted[preorder, ]
        LenAt <- function(f) {
          replace(len, c(1L, graft, sib),
                  c(merged, c(f, 1 - f) * len[[graft]]))[preorder]
        }
        list(LogLik = function(f) .WsprLogLik(dataPtr, st, grafted, LenAt(f)),
             logW = LogW(grafted, LenAt),
             logJacobian = log(len[[graft]]) - log(merged))
      })
      logZ <- LogSumExp(c(selfW, unlist(lapply(candidates, `[[`, "logW"))))
      expect_lt(max(selfW) - logZ, -750)
      sum(vapply(candidates, function(cand) {
        binProb <- exp(cand$logW - logZ)
        sum(vapply(which(binProb > 1e-6), function(b) {
          f <- qbeta(u, mids[[b]] * conc + 1, (1 - mids[[b]]) * conc + 1)
          logAlpha <- vapply(f, function(fNew) {
            beta * (cand$LogLik(fNew) - current) + reverse -
              LogMixture(cand$logW, fNew) + cand$logJacobian
          }, numeric(1))
          binProb[[b]] * mean(pmin(1, exp(logAlpha)))
        }, numeric(1)))
      }, numeric(1)))
    }, numeric(1))
    mean(byPrune)
  }

  set.seed(5621L)
  tree <- structure(
    list(edge = edge, edge.length = c(0.02, 0.15, 0.3, 0.28, 0.25) * 0.02,
         tip.label = tipLabel, Nnode = 2L),
    class = "phylo", order = "preorder"
  )
  model <- MkPrime:::.FinalizeModel(MkPrimeModel(), tree, mkd)
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  start <- MkPrime:::.InitState(tree, mkd, model)
  st <- get_mcmc_state(.WsprChain(dataPtr, start))
  expect_identical(unname(st$edge), edge)
  nTry <- 1500L
  for (beta in c(1, 0.6)) {
    expected <- AcceptRate(dataPtr, st, st$relBrLengths, beta)
    accepted <- sum(vapply(seq_len(nTry), function(i) {
      do_move_cpp(dataPtr, .WsprChain(dataPtr, start), 13L, 0L, 0.5, 0.5, 1L, beta)
    }, logical(1)))
    expect_gt(expected, 0.05)
    expect_gt(binom.test(accepted, nTry, expected)$p.value, 1e-4,
              label = sprintf("p of %d / %d accepted, %.3f expected, beta %.1f",
                              accepted, nTry, expected, beta))
  }
})
