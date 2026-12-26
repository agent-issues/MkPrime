.OneCol <- function(name, x) matrix(x, ncol = 1L, dimnames = list(NULL, name))

.LocalNullDevice <- function(env = parent.frame()) {
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off(), envir = env)
}

.Samples <- function(n) {
  matrix(seq_len(n), ncol = 1L, dimnames = list(NULL, "tree_length"))
}

test_that(".Rhat is Inf for chains stuck at different values (#604)", {
  expect_equal(MkPrime:::.Rhat(cbind(rep(1, 100), rep(2, 100))), Inf)
})

test_that("A log-scaled panel holding one value draws cleanly (#600)", {
  .LocalNullDevice()
  for (value in c(0.3, 1)) {
    expect_no_warning(MkPrime:::.PlotTracePanel(
      "rate_loss", list(.OneCol("rate_loss", value)), 1L, "red", 0L, 100L
    ))
  }
})

test_that("Trace x-axes span the longest run (#605)", {
  .LocalNullDevice()
  runs <- list(.Samples(20), .Samples(200))
  MkPrime:::.PlotTracePanel("tree_length", runs, 2L, c("red", "blue"),
                            0L, 200L)
  expect_gte(par("usr")[[2]], 200)

  posterior <- structure(
    list(samples = do.call(rbind, runs), trees = list(), nRuns = 2L,
         per_run = lapply(runs, function(s) list(samples = s))),
    class = "MkPosterior"
  )
  plot(posterior)
  expect_gte(par("usr")[[2]], 200)

  runs <- lapply(runs, function(s) {
    rownames(s) <- seq_len(nrow(s))
    s
  })
  MkPrime:::.WatchLogPlot(runs)
  expect_gte(par("usr")[[2]], 200)
})

test_that("A later job does not inherit the warmup trace (#605)", {
  .LocalNullDevice()
  env <- MkPrime:::.tracePlotEnv
  Reset <- function() {
    MkPrime:::.ResetWarmupHistory()
    env$lastIter <- 0L
    env$lastCall <- NULL
  }
  Reset()
  withr::defer(Reset())
  Warmup <- function(iter, elapsed) {
    MkpTracePlot(list(
      iter = iter, nIter = 1000L, warmup = 500L, inWarmup = TRUE,
      nRuns = 1L, runSamples = list(NULL),
      currentState = list(list(log_lik = -1, log_prior = -1)),
      recentAcceptance = NA_real_, elapsed = elapsed
    ))
  }
  Warmup(100L, 100)
  Warmup(150L, 1000)
  expect_equal(env$warmupIter, c(100L, 150L))
  env$lastCall <- env$lastCall - 10
  Warmup(200L, 1)
  expect_equal(env$warmupIter, 200L)
})

test_that("SetBurnin() rejects unusable values (#660)", {
  posterior <- structure(
    list(samples = .Samples(10), trees = list()),
    class = "MkPosterior"
  )
  for (bad in list(NA, NA_real_, NULL, c(1, 2), Inf, -1, "2")) {
    expect_error(SetBurnin(posterior, bad), "non-negative number")
  }
})

test_that("Log watcher skips a run with a header-only log (#668)", {
  .LocalNullDevice()
  files <- c(withr::local_tempfile(), withr::local_tempfile())
  writeLines("Sample\ttree_length", files[[1]])
  writeLines(c("Sample\ttree_length", "10\t1", "20\t2"), files[[2]])
  for (f in list(files, files[[1]])) {
    expect_no_error(
      MkPrime:::.MkpWatchLogImpl(f, 0, NULL, 2000L, NULL, maxUpdates = 1L)
    )
  }
})

test_that("graphics::axis is imported (#682)", {
  expect_true(exists("axis", envir = parent.env(asNamespace("MkPrime")),
                     inherits = FALSE))
})

test_that("print() reports the adapted thin (#584)", {
  local_mkp_verbosity()
  posterior <- structure(
    list(samples = .Samples(10), trees = list(), thin = 75L, treeThin = 150L,
         warmup = 100L, mcmc = list(thin = 17L, nIter = 1000L)),
    class = "MkPosterior"
  )
  out <- cli::cli_fmt(print(posterior))
  expect_match(paste(out, collapse = " "), "thinned by 75")
})

test_that("Tree burn-in follows thinning that changed mid-run (#584)", {
  # As `.RunSingleChain` stores trees: every `treeThin / thin`th row, with
  # thin adapting after row `switch`.
  Check <- function(n, switch, thin, treeThin, bi) {
    row <- seq_len(n)
    every <- ifelse(row <= switch, treeThin[[1]] / thin[[1]],
                    treeThin[[2]] / thin[[2]])
    treeRows <- row[row %% every == 0]
    samples <- .Samples(n)
    # Log rows are named by iteration, the first following warmup
    early <- thin[[1]] * (10L + seq_len(switch))
    later <- thin[[2]] * (max(early) %/% thin[[2]] + seq_len(n - switch))
    rownames(samples) <- c(early, later)
    posterior <- list(
      samples = samples, trees = as.list(treeRows),
      mcmc = list(thin = thin[[1]], treeThin = treeThin[[1]]),
      thin = thin[[2]], treeThin = treeThin[[2]]
    )
    kept <- MkPrime:::.PostBurninData(posterior, bi)$trees
    expect_equal(as.integer(unlist(kept)), treeRows[treeRows > bi])

    run <- posterior[c("samples", "trees", "thin", "treeThin")]
    both <- list(samples = rbind(samples, samples), mcmc = posterior$mcmc,
                 nRuns = 2L, per_run = list(run, run))
    for (r in MkPrime:::.PostBurninData(both, bi)$per_run) {
      expect_equal(as.integer(unlist(r$trees)), treeRows[treeRows > bi])
    }
  }
  for (bi in c(20L, 50L, 88L, 200L)) {
    # Thin grows, so trees become denser in rows
    Check(300L, 50L, c(17L, 68L), c(680L, 680L), bi)
    # Thin shrinks
    Check(300L, 50L, c(40L, 10L), c(200L, 200L), bi)
  }
})

test_that("Tree burn-in survives surplus trees and an ambiguous switch (#584)", {
  Posterior <- function(iters, nTree) {
    samples <- .Samples(length(iters))
    rownames(samples) <- iters
    list(samples = samples, trees = as.list(seq_len(nTree)),
         mcmc = list(thin = 10, treeThin = 20), thin = 20, treeThin = 20)
  }
  Dropped <- function(p) {
    length(p$trees) - length(MkPrime:::.PostBurninData(p, 40L)$trees)
  }
  later <- seq(1520, by = 20, length.out = 50)
  # A killed run's tree file may be ahead of its log
  expect_equal(
    Dropped(Posterior(c(seq(1010, by = 10, length.out = 50), later), 76L)), 20
  )
  # First new-thin iteration is also one old thin after the last old one
  expect_equal(
    Dropped(Posterior(c(seq(1020, by = 10, length.out = 50), later), 75L)), 20
  )
})

test_that("A later job does not inherit the ESS history (#605)", {
  .LocalNullDevice()
  env <- MkPrime:::.tracePlotEnv
  Reset <- function() {
    MkPrime:::.ResetEssHistory()
    env$lastIter <- 0L
    env$lastCall <- NULL
  }
  Reset()
  withr::defer(Reset())
  Sampling <- function(iter, elapsed) {
    MkpTracePlot(list(
      iter = iter, nIter = 5000L, warmup = 500L, inWarmup = FALSE,
      nRuns = 1L, runSamples = list(.Samples(20)),
      recentAcceptance = NA_real_, elapsed = elapsed
    ))
  }
  Sampling(1000L, 100)
  env$lastCall <- env$lastCall - 10
  Sampling(3000L, 1)
  expect_equal(env$iterHistory, 3000L)
})

test_that("SetBurnin() reports a too-large value itself (#660)", {
  posterior <- structure(
    list(samples = .Samples(10), trees = list()),
    class = "MkPosterior"
  )
  expect_error(SetBurnin(posterior, 3e9), "less than the number")
})
