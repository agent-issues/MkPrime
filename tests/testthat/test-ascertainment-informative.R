# coding = "informative" must remove exactly the parsimony-uninformative
# patterns: those in which fewer than two states each occur twice or more.
# For k = 2 that is constant + singleton; for k >= 3 it also holds patterns
# such as (0, 0, 0, 1, 2), which the singleton term alone misses (#154).

# Exhaustive oracle: Felsenstein pruning under JC(k) over all k^nObs
# patterns of the observed tips, with missing tips marginalised.
.JcPatternProb <- function(parent, child, el, nTip, k, tipState, rates) {
  nNode <- max(parent)
  mean(vapply(rates, function(rate) {
    cl <- matrix(1, nNode, k)
    for (tip in seq_len(nTip)) {
      if (!is.na(tipState[tip])) {
        cl[tip, ] <- 0
        cl[tip, tipState[tip] + 1L] <- 1
      }
    }
    for (e in rev(seq_along(parent))) {
      expTerm <- exp(-k * el[e] * rate / (k - 1))
      pSame <- 1 / k + (1 - 1 / k) * expTerm
      pDiff <- (1 - expTerm) / k
      pMat <- matrix(pDiff, k, k)
      diag(pMat) <- pSame
      cl[parent[e], ] <- cl[parent[e], ] * (pMat %*% cl[child[e], ])
    }
    sum(cl[nTip + 1L, ]) / k
  }, double(1)))
}

.UninformativeMass <- function(tree, k, rates = 1, missing = NULL) {
  parent <- tree$edge[, 1]
  child <- tree$edge[, 2]
  nTip <- length(tree$tip.label)
  observed <- setdiff(seq_len(nTip), missing)
  patterns <- as.matrix(expand.grid(rep(list(seq_len(k) - 1L),
                                        length(observed))))
  total <- c(const = 0, uninf = 0, all = 0)
  for (i in seq_len(nrow(patterns))) {
    tipState <- rep(NA_integer_, nTip)
    tipState[observed] <- patterns[i, ]
    p <- .JcPatternProb(parent, child, tree$edge.length, nTip, k, tipState,
                        rates)
    counts <- tabulate(patterns[i, ] + 1L, k)
    total["all"] <- total["all"] + p
    if (sum(counts > 0) == 1L) total["const"] <- total["const"] + p
    if (sum(counts >= 2L) < 2L) total["uninf"] <- total["uninf"] + p
  }
  total
}

test_that("uninf_nonconst_prob_jc matches exhaustive enumeration", {
  set.seed(1540)
  cases <- list(
    list(nTip = 5L, k = 2L), list(nTip = 5L, k = 3L),
    list(nTip = 5L, k = 4L), list(nTip = 6L, k = 3L),
    list(nTip = 4L, k = 5L), list(nTip = 3L, k = 3L)
  )
  for (case in cases) {
    for (rooted in c(TRUE, FALSE)) {
      tree <- Preorder(ape::rtree(case$nTip, rooted = rooted,
                                  br = function(n) runif(n, 0.05, 0.6)))
      for (rates in list(1, c(0.3, 0.9, 1.8))) {
        oracle <- .UninformativeMass(tree, case$k, rates)
        expect_equal(oracle[["all"]], 1, tolerance = 1e-12)
        parent <- tree$edge[, 1]
        child <- tree$edge[, 2]
        el <- tree$edge.length
        pConst <- constant_site_prob_jc(parent, child, el, case$nTip, case$k,
                                        rep(1 / case$k, case$k), rates)
        pRest <- uninf_nonconst_prob_jc(parent, child, el, case$nTip,
                                        case$k, rates)
        info <- sprintf("nTip = %d, k = %d, rooted = %s, nCat = %d",
                        case$nTip, case$k, rooted, length(rates))
        expect_equal(pConst, oracle[["const"]], tolerance = 1e-12, info = info)
        expect_equal(pConst + pRest, oracle[["uninf"]], tolerance = 1e-12,
                     info = info)
      }
    }
  }
})

test_that("informative ascertainment marginalises missing tips exactly", {
  set.seed(1541)
  tree <- Preorder(ape::rtree(7L, rooted = FALSE,
                              br = function(n) runif(n, 0.05, 0.6)))
  parent <- tree$edge[, 1]
  child <- tree$edge[, 2]
  for (k in 3:4) {
    for (missing in list(c(2L, 5L), 1:4, 1:6)) {
      oracle <- .UninformativeMass(tree, k, missing = missing)
      miss <- seq_len(7L) %in% missing
      p <- asc_site_prob_missing(parent, child, tree$edge.length, 7L, k,
                                 FALSE, 1, 1, miss, TRUE)
      expect_equal(p, oracle[["uninf"]], tolerance = 1e-12,
                   info = sprintf("k = %d, missing = %s", k,
                                  paste(missing, collapse = ",")))
    }
  }
})

test_that("coding = 'informative' likelihood conditions on the exact set", {
  set.seed(1542)
  tree <- Preorder(ape::rtree(5L, rooted = FALSE,
                              br = function(n) runif(n, 0.05, 0.6)))
  mat <- matrix(c(0, 0, 1, 1, 2,
                  0, 1, 1, 2, 2,
                  1, 1, 0, 0, 0), nrow = 5L,
                dimnames = list(tree$tip.label, paste0("c", 1:3)))
  mkd <- MkPrimeData(MatrixToPhyDat(mat), knownStates = c(`1` = 3L, `2` = 3L, `3` = 3L))
  llVar <- MkpLogLikelihood(tree, mkd, coding = "variable")
  llInf <- MkpLogLikelihood(tree, mkd, coding = "informative")
  oracle <- .UninformativeMass(tree, 3L)
  pVar <- 1 - oracle[["const"]]
  pInf <- 1 - oracle[["uninf"]]
  expect_equal(llInf - llVar, -3 * (log(pInf) - log(pVar)), tolerance = 1e-10)
})

test_that("k = 2 informative mass marginalises missing tips exactly", {
  set.seed(1543)
  tree <- Preorder(ape::rtree(7L, rooted = FALSE,
                              br = function(n) runif(n, 0.05, 0.6)))
  rates <- c(0.4, 1.6)
  for (missing in list(integer(0), c(2L, 5L), 1:4)) {
    oracle <- .UninformativeMass(tree, 2L, rates, missing = missing)
    miss <- seq_len(7L) %in% missing
    expect_equal(
      asc_site_prob_missing(tree$edge[, 1], tree$edge[, 2], tree$edge.length,
                            7L, 2L, FALSE, 1, rates, miss, TRUE),
      oracle[["uninf"]], tolerance = 1e-12,
      info = paste(missing, collapse = ","))
  }
})

# #252 replaced the singleton kernels' one-pseudo-character-per-tip pruning
# with a two-partial pass shared across masks. Reference values are from the
# per-tip kernels.
.ParityTree <- function(nTip) {
  tree <- Preorder(BalancedTree(nTip))
  nEdge <- nrow(tree$edge)
  tree$edge.length <- 0.02 + 0.4 * ((seq_len(nEdge) * 0.618034) %% 1)
  tree
}

test_that("masked informative mass matches the per-tip kernels", {
  tree <- .ParityTree(24L)
  rates <- c(0.35, 0.9, 1.75)
  masks <- list(seq_len(24L) > 3L, (seq_len(24L) * 7L) %% 5L > 1L,
                seq_len(24L) > 11L, logical(24L))
  cfgs <- list(list(k = 2L, neo = FALSE, rl = 1),
               list(k = 3L, neo = FALSE, rl = 1),
               list(k = 4L, neo = FALSE, rl = 1),
               list(k = 2L, neo = TRUE, rl = 0.3),
               list(k = 2L, neo = TRUE, rl = 4))
  got <- t(vapply(masks, function(miss) {
    vapply(cfgs, function(cfg) {
      asc_site_prob_missing(tree$edge[, 1], tree$edge[, 2], tree$edge.length,
                            24L, cfg$k, cfg$neo, cfg$rl, rates, miss, TRUE)
    }, double(1))
  }, double(length(cfgs))))
  expected <- matrix(c(
    0.99999999999999989, 1.0000000000000018, 1, 1, 1.0000000000000007,
    0.16524578611100146, 0.18279127818222329, 0.20878860777916805,
    0.41299734949258726, 0.48267023856705127,
    0.18594945557368181, 0.19180540998096099, 0.20044918455134883,
    0.36917821700091774, 0.4259048656366955,
    0.034519821646537677, 0.040302537569187655, 0.044469679306904111,
    0.1010723288314237, 0.12706618949063464), 4L, byrow = TRUE)
  expect_equal(got, expected, tolerance = 1e-12)
})

test_that("informative Sun2018 likelihood matches the per-tip kernels", {
  nexFile <- system.file("datasets/Sun2018.nex", package = "TreeSearch")
  skip_if(nexFile == "", message = "TreeSearch not available")
  sun <- ReadAsPhyDat(nexFile)
  tree <- .ParityTree(length(sun))
  tree$tip.label <- names(sun)
  binary <- c(1L, 3L, 5L, 6L, 7L, 9L, 10L, 11L, 12L, 13L, 14L, 15L)
  ll <- vapply(list(integer(0), binary), function(neo) {
    mkd <- suppressWarnings(MkPrimeData(sun, neomorphic = neo))
    # As the R entry points do; reference from the per-tip kernels (9da52ce).
    mkd <- suppressMessages(MkPrime:::.DropUninformable(mkd))
    # The reference scored the other characters as transformational at
    # k' = kObs; declared known at kObs, they lose only the relabelling term.
    isTrans <- mkd$type == "transformational"
    relabel <- sum(vapply(mkd$kObs[isTrans], function(k) {
      MkPrime:::mk_prime_relabel_log_batch(k, k)
    }, double(1)))
    mkd$type[isTrans] <- "known"
    mkd$known_k[isTrans] <- mkd$kObs[isTrans]
    mkd$partitions <- MkPrime:::.BuildPartitions(mkd)
    model <- MkPrime:::.FinalizeModel(MkPrimeModel(coding = "informative"),
                                      tree, mkd)
    relabel + cpp_log_likelihood_xptr(
      MkPrime:::.InitMcmcData(mkd, model), tree$edge[, 1], tree$edge[, 2],
      tree$edge.length, as.integer(mkd$kObs), rateLoss = 0.6,
      rateLogSd = 0.4, rateNeo = 1.3, p = 0.5, kprimeAlpha = 1,
      kprimeBeta = 1)
  }, double(1))
  expect_lt(max(abs(ll - c(-2751.0193475561714, -2761.1086807231436))),
            1e-10)
})

test_that("k = 2 uninformative mass is exact with one or two observed tips", {
  set.seed(2651)
  tree <- Preorder(ape::rtree(6L, rooted = FALSE,
                              br = function(n) runif(n, 0.05, 0.6)))
  rates <- c(0.5, 1.5)
  for (missing in list(3:6, 2:6)) {
    oracle <- .UninformativeMass(tree, 2L, rates, missing = missing)
    expect_equal(
      asc_site_prob_missing(tree$edge[, 1], tree$edge[, 2], tree$edge.length,
                            6L, 2L, FALSE, 1, rates,
                            seq_len(6L) %in% missing, TRUE),
      oracle[["uninf"]], tolerance = 1e-12,
      info = paste(missing, collapse = ","))
    # Every pattern on two or fewer tips is uninformative.
    expect_equal(
      asc_site_prob_missing(tree$edge[, 1], tree$edge[, 2], tree$edge.length,
                            6L, 2L, TRUE, 0.4, rates,
                            seq_len(6L) %in% missing, TRUE),
      1, tolerance = 1e-12, info = paste(missing, collapse = ","))
  }
})

.SixTipData <- function(extra) {
  mat <- cbind(c(0, 0, 0, 1, 1, 1), c(0, 0, 1, 1, 2, 2), extra)
  dimnames(mat) <- list(paste0("t", 1:6), NULL)
  MatrixToPhyDat(mat)
}

# Informative coding needs a fixed k: three states per character.
.SixTipMkd <- function(extra) {
  nChar <- 2L + !is.null(extra)
  MkPrimeData(.SixTipData(extra),
              knownStates = setNames(rep(3L, nChar), seq_len(nChar)))
}

test_that("informative coding drops parsimony-uninformative characters", {
  tree <- Preorder(ape::read.tree(
    text = "((t1:0.2,t2:0.3):0.1,(t3:0.25,t4:0.15):0.2,(t5:0.3,t6:0.1):0.05);"
  ))
  ref <- MkpLogLikelihood(tree, .SixTipMkd(NULL),
                          coding = "informative")
  extras <- list(c(0, 1, "?", "?", "?", "?"), c(0, 1, 1, "?", "?", "?"),
                 c(0, 0, 0, 0, 0, 1), c(0, 0, 1, 2, "?", 0))
  for (extra in extras) {
    mkd <- .SixTipMkd(extra)
    expect_message(
      ll <- MkpLogLikelihood(tree, mkd, coding = "informative"),
      "Dropping 1 parsimony-uninformative character .*column 3"
    )
    expect_equal(ll, ref, tolerance = 1e-12)
  }
  # With under four observed tips the correction is undefined, so the
  # sampler's data setup refuses what the R entry points failed to drop.
  for (extra in extras[1:2]) {
    mkd <- .SixTipMkd(extra)
    model <- MkPrime:::.FinalizeModel(MkPrimeModel(coding = "informative"),
                                      tree, mkd)
    expect_error(MkPrime:::.InitMcmcData(mkd, model),
                 "four or more observed tips.*1 character")
  }
})

.PrepareData <- function(mkd, coding = "informative", qHet = FALSE) {
  MkPrime:::prepare_mcmc_data(
    partitions_r = mkd$partitions, kObs_r = mkd$kObs,
    charTypes_r = mkd$type, hasNeo = any(mkd$type == "neomorphic"),
    nCat = 4L, codingStr = coding, relabelFlag = TRUE,
    treeLengthShape = 1.5, treeLengthRate = 1.0,
    rateLossMeanlog = 0.0, rateLossSdlog = 1.0,
    rateLogSdShape = 1.0, rateLogSdRate = 1.0,
    rateNeoMeanlog = 0.0, rateNeoSdlog = 2.0,
    kprimeHyperA = 1.0, kprimeHyperB = 1.0,
    kPriorLogseries = TRUE, kprimeLogseriesC = 0.7,
    qHeterogeneity = qHet
  )
}

test_that("prepare_mcmc_data refuses what informative coding cannot score", {
  # #348: R entry points guard these; direct C++ callers must be refused too.
  expect_type(.PrepareData(.SixTipMkd(NULL)), "externalptr")
  for (extra in list(c(0, 0, 0, 0, 0, 1), c(0, 0, 1, 2, "?", 0))) {
    mkd <- .SixTipMkd(extra)
    expect_error(.PrepareData(mkd),
                 "parsimony-informative characters; 1 character")
    expect_type(.PrepareData(mkd, coding = "variable"), "externalptr")
  }
  mkd <- .SixTipMkd(NULL)
  expect_error(.PrepareData(mkd, qHet = TRUE), "qHeterogeneity cannot")
  expect_type(.PrepareData(mkd, coding = "variable", qHet = TRUE),
              "externalptr")
})

test_that("RunMkPrime drops parsimony-uninformative characters", {
  # A run this short warns that warmup did not stabilise.
  suppressWarnings(expect_message(
    result <- RunMkPrime(.SixTipMkd(c(0, 0, 0, 0, 0, 1)),
                         model = MkPrimeModel(coding = "informative"),
                         nIter = 20L, nRuns = 1L, autoTune = FALSE,
                         checkpointFile = FALSE, maxTime = 30),
    "Dropping 1 parsimony-uninformative character"
  ))
  expect_true(all(is.finite(result$samples[, "log_likelihood"])))
})

test_that("ResumeMkPrime and mkp_stepping_stone drop them too", {
  data <- .SixTipMkd(c(0, 0, 0, 0, 0, 1))
  model <- MkPrimeModel(coding = "informative")
  cp <- tempfile(fileext = ".ckp")
  on.exit(unlink(cp))
  suppressWarnings(suppressMessages(
    RunMkPrime(data, model = model, nIter = 20L, nRuns = 1L,
               autoTune = FALSE, checkpointFile = cp, maxTime = 30)
  ))
  suppressWarnings(expect_message(
    resumed <- ResumeMkPrime(cp, data, mcmc = list(nIter = 40L)),
    "Dropping 1 parsimony-uninformative character"
  ))
  expect_true(all(is.finite(resumed$samples[, "log_likelihood"])))
  suppressWarnings(expect_message(
    ss <- mkp_stepping_stone(data, model = model, nStones = 2L,
                             nIter = 20L, warmup = 10L, verbose = FALSE),
    "Dropping 1 parsimony-uninformative character"
  ))
  expect_true(is.finite(ss$log_marginal))
})

test_that("informative coding refuses transformational characters", {
  tree <- Preorder(ape::read.tree(
    text = "((t1:0.2,t2:0.3):0.1,(t3:0.25,t4:0.15):0.2,(t5:0.3,t6:0.1):0.05);"
  ))
  mkd <- MkPrimeData(.SixTipData(NULL))
  model <- MkPrimeModel(coding = "informative")
  expect_error(MkpLogLikelihood(tree, mkd, coding = "informative"),
               "not yet available for transformational")
  expect_error(MkPrime:::.FinalizeModel(model, tree, mkd),
               "not yet available for transformational")
  expect_error(.PrepareData(mkd), "not yet available for transformational")
  expect_type(.PrepareData(mkd, coding = "variable"), "externalptr")
})

# Closed form for a star tree with edges of length t: conditional on the root
# state, tips are independent, so patterns are counted rather than enumerated.
.StarUninfNonconst <- function(n, k, t) {
  expTerm <- exp(-k * t / (k - 1))
  logSame <- log(1 / k + (1 - 1 / k) * expTerm)
  logDiff <- log((1 - expTerm) / k)
  LogFall <- function(a, m) {
    ifelse(m > a, -Inf, lgamma(a + 1) - lgamma(pmax(a - m, 0) + 1))
  }
  m <- seq_len(n - 2)
  # Background state on n - m tips, m tips with a state each. The root holds
  # the background state, a deviant tip's state, or a state no tip carries.
  background <- lchoose(n, m) + c(
    (n - m) * logSame + m * logDiff + LogFall(k - 1, m),
    log(k - 1) + log(m) + logSame + (n - 1) * logDiff + LogFall(k - 2, m - 1),
    log(k - 1) + n * logDiff + LogFall(k - 2, m)
  )
  distinct <- c(log(n) + logSame + (n - 1) * logDiff + LogFall(k - 1, n - 1),
                n * logDiff + LogFall(k - 1, n))
  # Return:
  sum(exp(background), exp(distinct))
}

.StarKernel <- function(n, k, t) {
  uninf_nonconst_prob_jc(rep(n + 1L, n), seq_len(n), rep(t, n), n, k, 1)
}

test_that("Informative mass stays exact for hundreds of states (#664)", {
  star <- Preorder(StarTree(5L))
  star$edge.length <- rep(0.3, 5)
  oracle <- .UninformativeMass(star, 4L)
  expect_equal(.StarUninfNonconst(5, 4, 0.3),
               oracle[["uninf"]] - oracle[["const"]], tolerance = 1e-12)

  for (case in list(c(20L, 6L), c(12L, 30L), c(100L, 100L), c(171L, 171L),
                    c(200L, 200L), c(150L, 400L), c(400L, 150L),
                    c(300L, 1000L), c(800L, 800L))) {
    n <- case[[1]]
    k <- case[[2]]
    for (t in c(0.01, 0.5, 50)) {
      expected <- .StarUninfNonconst(n, k, t)
      if (expected < 1e-300) next  # too few significant bits to compare
      # A ratio, as expect_equal() compares tiny values by absolute difference.
      expect_equal(.StarKernel(n, k, t) / expected, 1,
                   tolerance = 1e-10,
                   info = sprintf("n = %d, k = %d, t = %g", n, k, t))
    }
  }
})

test_that("Saturated resolved trees match the star tree (#664)", {
  tree <- Preorder(BalancedTree(200L))
  expect_equal(
    uninf_nonconst_prob_jc(tree$edge[, 1], tree$edge[, 2],
                           rep(1000, nrow(tree$edge)), 200L, 200L, 1) /
      .StarUninfNonconst(200, 200, 1000),
    1,
    tolerance = 1e-10
  )
})

test_that("Informative likelihood is finite with a huge known k (#664)", {
  tree <- Preorder(BalancedTree(200L))
  tree$edge.length <- rep(0.1, nrow(tree$edge))
  mat <- matrix(rep(0:1, each = 100L), 200L, 1L,
                dimnames = list(tree$tip.label, NULL))
  mkd <- MkPrimeData(MatrixToPhyDat(mat), knownStates = c(`1` = 200L))
  expect_true(is.finite(MkpLogLikelihood(tree, mkd, coding = "informative")))
})
