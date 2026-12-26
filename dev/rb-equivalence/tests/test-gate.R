# Tests for dev/rb-equivalence/R/gate.R (agent-issues/MkPrime#216), on
# synthetic chains. Needs only testthat, posterior, coda and TreeTools.
#
# Usage:
#   Rscript -e 'testthat::test_file("dev/rb-equivalence/tests/test-gate.R")'

suppressPackageStartupMessages(library(testthat))

source(file.path("..", "R", "gate.R"))

# compare.R's gate before #216, kept to show what the new gate catches.
OldGate <- function(mkChains, rbChains, targetRhat = 1.025, targetEss = 128) {
  mat <- do.call(cbind, c(mkChains, rbChains))
  rhat <- posterior::rhat_basic(mat)
  ess <- as.numeric(coda::effectiveSize(unlist(c(mkChains, rbChains))))
  rhat < targetRhat && ess > targetEss
}

OldDropBurnin <- function(x, frac = 0.25) {
  n <- length(x)
  start <- max(2L, floor(n * frac))
  x[start:n]
}

IidRuns <- function(nRuns, n, mu = 0) lapply(seq_len(nRuns), function(i) rnorm(n, mu))

test_that("DropBurnin drops exactly the first quarter (RB-111)", {
  expect_length(OldDropBurnin(1:8), 7L)
  expect_identical(DropBurnin(1:8), 3:8)
  expect_identical(DropBurnin(1:100), 26:100)
  df <- data.frame(a = 1:8)
  expect_identical(DropBurnin(df)$a, 3:8)
  expect_identical(DropBurnin(1:3), 1:3)
})

test_that("a 0.4-SD cross-sampler shift fails the gate (RB-110)", {
  set.seed(216)
  verdicts <- oldPass <- logical(0)
  for (i in 1:20) {
    mk <- IidRuns(2, 500)
    rb <- IidRuns(2, 500, mu = 0.4)
    oldPass[i] <- OldGate(mk, rb)
    verdicts[i] <- GateParam(mk, rb, 1.025, 128, nTests = 5L)$verdict == "FAIL"
  }
  expect_gt(mean(oldPass), 0.5)
  expect_true(all(verdicts))
})

test_that("identical samplers pass", {
  set.seed(1)
  g <- GateParam(IidRuns(2, 2000), IidRuns(2, 2000), 1.025, 128, nTests = 5L)
  expect_identical(g$verdict, "PASS")
  expect_identical(g$reasons, "")
  expect_lt(g$mdd_sd, 0.25)
})

test_that("MkPrime runs that disagree with each other fail, whatever RB does", {
  # pid 950's CID: MkPrime-only R-hat 1.23 hidden by RB's large pooled ESS.
  set.seed(950)
  mk <- list(rnorm(2000, 0), rnorm(2000, 0.5))
  rb <- IidRuns(2, 20000, mu = 0.25)
  expect_true(OldGate(mk, rb, targetRhat = 1.1))
  g <- GateParam(mk, rb, 1.025, 128)
  expect_identical(g$verdict, "FAIL")
  expect_match(g$reasons, "mkprime_unconverged")
})

test_that("low per-sampler ESS fails even when pooled ESS clears the target", {
  set.seed(3)
  ar <- function(n) as.numeric(arima.sim(list(ar = 0.995), n)) * sqrt(1 - 0.995^2)
  mk <- list(ar(2000), ar(2000))
  rb <- IidRuns(2, 5000)
  g <- GateParam(mk, rb, 1.025, 128)
  expect_lt(g$mkp_ess, 128)
  expect_identical(g$verdict, "FAIL")
  expect_match(g$reasons, "mkprime_unconverged")
})

test_that("a test too weak to see the tolerance is UNDERPOWERED, not PASS", {
  set.seed(4)
  g <- GateParam(IidRuns(2, 100), IidRuns(2, 100), 1.1, 64, nTests = 5L)
  expect_gt(g$mdd_sd, 0.25)
  expect_identical(g$verdict, "UNDERPOWERED")
})

test_that("log scale sees a location shift in a skewed parameter", {
  set.seed(5)
  mk <- lapply(1:2, function(i) rlnorm(2000, 0, 2))
  rb <- lapply(1:2, function(i) rlnorm(2000, 0.5, 2))  # 0.25 SD on log scale
  expect_identical(
    GateParam(mk, rb, 1.025, 128, logScale = TRUE, nTests = 5L)$verdict, "FAIL"
  )
  expect_error(MeanShiftTest(list(c(1, 0, 2, 3, 4)), list(1:5), logScale = TRUE),
               "Non-positive")
})

test_that("a missing scalar is an error, not a smaller comparison (RB-109)", {
  full <- data.frame(tree_length = 1, rate_log_sd = 1, rate_loss = 1, rate_neo = 1)
  expect_true(AssertScalarsPresent(list(full, full), "rb"))
  expect_error(AssertScalarsPresent(list(full, full[, -4]), "rb"),
               "rb run 2 lacks expected scalar\\(s\\): rate_neo")
})

test_that("MkPrime runs must have converged at the gate's own targets (RB-226)", {
  ok <- list(stop_reason = "converged", mcmc = list(maxRhat = 1.025, minEss = 128))
  expect_true(AssertMkRunTargets(ok, 1.025, 128))
  timedOut <- modifyList(ok, list(stop_reason = "max_time"))
  expect_error(AssertMkRunTargets(timedOut, 1.025, 128), "max_time")
  loose <- modifyList(ok, list(mcmc = list(maxRhat = 1.1, minEss = 32)))
  expect_error(AssertMkRunTargets(loose, 1.025, 128), "looser")
  expect_error(AssertMkRunTargets(list(), 1.025, 128), "NA")
})

RenderTemplate <- function(name) {
  txt <- readLines(file.path("..", "templates", name))
  txt <- gsub("\\$\\{NCHAR_NEO\\}", "10", txt)
  gsub("\\$\\{NCHAR_TRANS\\}", "20", txt)
}

rbMatchedSpec <- list(
  coding = "variable", nCat = 6L,
  treeLengthShape = 2, treeLengthRate = 2,
  rateLogSdShape = 1, rateLogSdRate = 1,
  rateLossMeanlog = 0, rateLossSdlog = 2,
  rateNeoMeanlog = 0, rateNeoSdlog = 2
)

test_that("RevModelSpec reads the settings RevBayes actually runs (RB-109)", {
  for (tmpl in c("by_nt_9v.template.Rev", "by_nt_kv.template.Rev")) {
    expect_identical(RevModelSpec(RenderTemplate(tmpl)), rbMatchedSpec)
  }
})

test_that("RevModelSpec reports a changed or unparseable template", {
  rev <- RenderTemplate("by_nt_9v.template.Rev")
  changed <- sub("rate_neo ~ dnLognormal(mean = 0, sd = 2)",
                 "rate_neo ~ dnLognormal(mean = 0, sd = 1)", rev, fixed = TRUE)
  expect_identical(RevModelSpec(changed)$rateNeoSdlog, 1)
  expect_false(isTRUE(all.equal(RevModelSpec(changed), rbMatchedSpec)))
  expect_error(RevModelSpec(sub("dnGamma( 1, 1 )", "dnExponential(1)", rev,
                                fixed = TRUE)), "rate_log_sd")
  firstCoding <- grep('coding = "variable"', rev, fixed = TRUE)[[1]]
  rev[firstCoding] <- sub('"variable"', '"all"', rev[firstCoding], fixed = TRUE)
  expect_error(RevModelSpec(rev), "one coding")
})

test_that("MkModelSpec matches RevModelSpec for the harness's model", {
  expect_error(MkModelSpec(NULL), "MkPrimeModel")
  skip_if_not_installed("MkPrime")
  source(file.path("..", "R", "utils.R"))
  expect_equal(MkModelSpec(RBMatchedModel()), rbMatchedSpec)
})

test_that("AssertSameSetup refuses mismatched or unstamped rds", {
  mk <- list(model_spec = rbMatchedSpec, burnin_frac = 0.25)
  expect_true(AssertSameSetup(mk, mk))
  expect_error(AssertSameSetup(list(), mk), "model_spec missing")
  expect_error(AssertSameSetup(mk, modifyList(mk, list(burnin_frac = 0))),
               "burnin_frac")
  other <- modifyList(mk, list(model_spec = list(nCat = 4L)))
  expect_error(AssertSameSetup(mk, other), "Model settings differ")
})

test_that("AppendCsv tolerates new columns and replaces same-key rows", {
  path <- tempfile(fileext = ".csv")
  write.csv(data.frame(pid = c("1", "2"), model = "m", param = "a", rhat = 1),
            path, row.names = FALSE)
  AppendCsv(data.frame(pid = "1", model = "m", param = "a", rhat = 2,
                       verdict = "PASS"), path)
  out <- read.csv(path, stringsAsFactors = FALSE)
  expect_setequal(names(out), c("pid", "model", "param", "rhat", "verdict"))
  expect_identical(nrow(out), 2L)
  expect_equal(out$rhat[out$pid == 1], 2)
  expect_true(is.na(out$verdict[out$pid == 2]))
})

test_that("identical constant chains PASS instead of erroring (RB-247)", {
  zero <- list(rep(0, 200), rep(0, 200))
  row <- GateParam(zero, zero, 1.025, 128)
  expect_identical(row$verdict, "PASS")
  expect_identical(row$reasons, "")
})

test_that("differing constant chains FAIL on mean shift (RB-247)", {
  row <- GateParam(list(rep(0, 200), rep(0, 200)),
                   list(rep(1, 200), rep(1, 200)), 1.025, 128)
  expect_identical(row$verdict, "FAIL")
  expect_match(row$reasons, "mean_shift")
})

test_that("a varying chain is not treated as constant", {
  expect_null(ConstantParam(IidRuns(2, 100), IidRuns(2, 100)))
})

# --- Scale test (agent-issues/MkPrime#518, RB-241) -------------------------

LogNormalRuns <- function(n, sdlog) lapply(1:2, function(i) rlnorm(n, 0, sdlog))

test_that("a 1.5-fold log-SD ratio fails on scale alone (RB-241)", {
  set.seed(241)
  for (i in 1:10) {
    g <- GateParam(LogNormalRuns(2000, 1.5), LogNormalRuns(2000, 1), 1.025, 256,
                   logScale = TRUE, nTests = 15L)
    expect_identical(g$verdict, "FAIL")
    expect_match(g$reasons, "scale_shift")
  }
  expect_equal(g$spread_ratio, 1.5, tolerance = 0.1)
})

test_that("the scale test has power 0.8 at the ratio it reports", {
  set.seed(80)
  hits <- replicate(300, {
    ScaleShiftTest(lapply(IidRuns(2, 500), `*`, 1.135), IidRuns(2, 500),
                   nTests = 15L)[c("shifted", "mdd")]
  })
  expect_equal(mean(unlist(hits["mdd", ])), 1.135, tolerance = 0.01)
  expect_gt(mean(unlist(hits["shifted", ])), 0.7)
  expect_lt(mean(unlist(hits["shifted", ])), 0.9)
})

test_that("the scale test ignores location, but not tail weight", {
  set.seed(3)
  moved <- ScaleShiftTest(IidRuns(2, 2000, mu = 5), IidRuns(2, 2000), nTests = 15L)
  expect_false(moved$shifted)
  t3 <- lapply(1:2, function(i) rt(2000, 3) / sqrt(3))
  expect_true(ScaleShiftTest(t3, IidRuns(2, 2000), nTests = 15L)$shifted)
})

test_that("a scale test too weak to see its tolerance is UNDERPOWERED", {
  set.seed(4)
  runs <- list(IidRuns(2, 1000), IidRuns(2, 1000))
  g <- GateParam(runs[[1]], runs[[2]], 1.025, 256, nTests = 15L,
                 scaleTolerance = 1.02)
  expect_identical(g$verdict, "UNDERPOWERED")
  expect_identical(g$reasons, "scale_power")
  expect_match(DescribeRow(cbind(param = "x", g)), "tolerance 1.02")
  expect_error(ScaleShiftTest(runs[[1]], runs[[2]], tolerance = 0.25), "ratio")
})

# --- Split frequencies (agent-issues/MkPrime#518, RB-240) ------------------

Read <- function(...) lapply(c(...), function(x) ape::read.tree(text = x))
cherry12 <- "(((t1,t2),t3),((t4,t5),(t6,t7)));"
cherry13 <- "(((t1,t3),t2),((t4,t5),(t6,t7)));"
cherry23 <- "(((t2,t3),t1),((t4,t5),(t6,t7)));"
TreeRuns <- function(shapes, prob, n = 1000) {
  lapply(1:2, function(i) shapes[sample.int(length(shapes), n, TRUE, prob)])
}
SplitGate <- function(mk, rb, ...) SplitFreqTest(SplitIndicators(mk, rb), ...)

test_that("swapped cherry tips fail although CID to the median agrees (RB-240)", {
  set.seed(240)
  mk <- TreeRuns(Read(cherry12, cherry23), c(0.6, 0.4))
  rb <- TreeRuns(Read(cherry12, cherry13), c(0.6, 0.4))
  Cid <- function(runs) lapply(runs, function(trees) {
    vapply(trees, function(tree) {
      1 - ape::is.monophyletic(tree, c("t1", "t2"))
    }, double(1))
  })
  cid <- GateParam(Cid(mk), Cid(rb), 1.025, 256, nTests = 15L)
  expect_identical(cid$verdict, "PASS")

  splits <- SplitGate(mk, rb)
  expect_setequal(splits$split, c("t1+t2", "t1+t3", "t2+t3"))
  expect_setequal(splits$split[splits$shifted], c("t1+t3", "t2+t3"))
  expect_identical(splits$mkp_freq[splits$split == "t1+t3"], 0)
  row <- SplitRow(splits, 0.125)
  expect_identical(row$verdict, "FAIL")
  expect_match(DescribeRow(cbind(param = "split_frequencies", row)),
               "split t[12]\\+t3: MkPrime - RevBayes frequency [+-]0\\.[34]")
})

test_that("tip order and rooting do not affect splits", {
  set.seed(5)
  shapes <- Read(cherry12, cherry13)
  redrawn <- Read("((t7,t6),(t5,t4),(t3,(t2,t1)));", "(t2,((t3,t1),((t6,t7),(t5,t4))));")
  pick <- sample.int(2, 1000, TRUE)
  splits <- SplitGate(list(redrawn[pick]), list(shapes[pick]))
  expect_setequal(splits$split, c("t1+t2", "t1+t3"))
  expect_equal(splits$delta_freq, c(0, 0))
  expect_error(SplitGate(list(Read("((t1,t2),(t3,t8),t4);")), list(shapes)),
               "Tip labels differ")
})

test_that("samplers fixed on different trees fail; on the same tree pass", {
  fixed <- function(x) TreeRuns(Read(x), 1, n = 100)
  apart <- SplitGate(fixed(cherry12), fixed(cherry13))
  expect_identical(SplitRow(apart, 0.125)$verdict, "FAIL")
  same <- SplitGate(fixed(cherry12), fixed(cherry12))
  expect_identical(nrow(same), 0L)
  expect_identical(SplitRow(same, 0.125)$verdict, "PASS")
})

# Runs in the form SplitIndicators() returns, from logical traces.
AsRuns <- function(...) lapply(list(...), function(traces) {
  list(n = length(traces[[1]]), hits = lapply(traces, which))
})

test_that("a split one sampler never leaves borrows its slowest known ESS", {
  set.seed(8)
  Coin <- function(n = 1000) runif(n) < 0.5
  Slow <- function() rep(Coin(100), each = 10)
  mk <- AsRuns(list(a = rep(TRUE, 1000), b = Slow()),
               list(a = rep(TRUE, 1000), b = Slow()))
  rb <- AsRuns(list(a = Coin(), b = Coin()), list(a = Coin(), b = Coin()))
  splits <- SplitFreqTest(list(mk = mk, rb = rb), minEss = 64, mkTreeEss = 900)
  expect_lt(splits$mkp_ess[[2]], 400)
  expect_identical(splits$mkp_ess[[1]], splits$mkp_ess[[2]])
  splits <- SplitFreqTest(list(mk = mk, rb = rb), minEss = 64, mkTreeEss = 70)
  expect_identical(splits$mkp_ess[[1]], 70)
  expect_true(splits$shifted[[1]])
})

test_that("a slow split too rare to test is UNDERPOWERED, not PASS", {
  set.seed(9)
  Coin <- function() runif(2000) < 0.5
  oneVisit <- seq_len(2000) %in% 700:850
  never <- rep(FALSE, 2000)
  mk <- AsRuns(list(slow = oneVisit, b = Coin()), list(slow = never, b = Coin()))
  rb <- AsRuns(list(slow = never, b = Coin()), list(slow = never, b = Coin()))
  splits <- SplitFreqTest(list(mk = mk, rb = rb))
  expect_identical(splits$tested, c(FALSE, TRUE))
  row <- SplitRow(splits, 0.125)
  expect_identical(row$verdict, "UNDERPOWERED")
  expect_identical(row$worst_split, "slow")

  briefly <- seq_len(2000) %in% seq(1, 2000, by = 100)
  mk <- AsRuns(list(rare = briefly, b = Coin()), list(rare = briefly, b = Coin()))
  splits <- SplitFreqTest(list(mk = mk, rb = rb))
  expect_identical(SplitRow(splits, 0.125)$verdict, "PASS")
})

test_that("a split with too low an ESS cannot fail the cell", {
  set.seed(10)
  Coin <- function(p) runif(2000) < p
  Slow <- function() rep(runif(20) < 0.5, each = 100)
  mk <- AsRuns(list(a = Slow()), list(a = Slow()))
  rb <- AsRuns(list(a = Coin(0.01)), list(a = Coin(0.01)))
  splits <- SplitFreqTest(list(mk = mk, rb = rb))
  expect_gt(abs(splits$z), splits$z_crit)
  expect_identical(SplitRow(splits, 0.125)$verdict, "UNDERPOWERED")
})

test_that("a trace mostly at its floor needs no power from the scale test", {
  set.seed(12)
  Cid <- function(p) lapply(1:2, function(i) rbinom(2000, 1, p) * runif(2000))
  same <- GateParam(Cid(0.05), Cid(0.05), 1.025, 256, nTests = 15L)
  expect_gt(same$mdd_ratio, 1.25)
  expect_identical(same$verdict, "PASS")
  expect_match(GateParam(Cid(0.05), Cid(0.15), 1.025, 256, nTests = 15L)$reasons,
               "scale_shift")
})

test_that("runs that disagree about a split are UNDERPOWERED, not PASS", {
  stuck <- list(Read(cherry12)[rep(1, 500)], Read(cherry13)[rep(1, 500)])
  set.seed(6)
  row <- SplitRow(SplitGate(stuck, TreeRuns(Read(cherry12, cherry13), c(0.5, 0.5))), 0.125)
  expect_identical(row$verdict, "UNDERPOWERED")
  expect_identical(row$reasons, "split_power")
})

test_that("GateCell gates every scalar, CID and the splits together", {
  set.seed(7)
  Scalars <- function(sd = 1) lapply(1:2, function(i) {
    draws <- lapply(ExpectedScalars, function(p) {
      rlnorm(1000, 0, if (p == "rate_loss") sd else 1)
    })
    setNames(as.data.frame(draws), ExpectedScalars)
  })
  shapes <- Read(cherry12, cherry13)
  trees <- TreeRuns(shapes, c(0.6, 0.4))
  trees2 <- TreeRuns(shapes, c(0.6, 0.4))
  Cell <- function(sd) {
    GateCell(Scalars(sd), Scalars(), IidRuns(2, 1000), IidRuns(2, 1000),
             trees, trees2, targetRhat = 1.025, targetEss = 256)$gate
  }
  same <- Cell(1)
  expect_identical(same$param,
                   c(ExpectedScalars, "cid_to_median", "split_frequencies"))
  expect_true(all(same$verdict == "PASS"))
  wider <- Cell(1.5)
  expect_identical(wider$param[wider$verdict == "FAIL"], "rate_loss")
  expect_match(DescribeRow(wider[wider$param == "rate_loss", ]),
               "spread 1\\.[45].x", all = FALSE)
})
