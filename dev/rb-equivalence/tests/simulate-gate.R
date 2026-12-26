#!/usr/bin/env Rscript
# False-FAIL rate and power of GateCell() (../R/gate.R) on synthetic posteriors.
# Needs posterior, TreeTools and TreeDist; runs no sampler.
#
# Usage: Rscript simulate-gate.R <scenario> [reps] [seed]
#
# Whole cells of 12 tips and 2 + 2 runs. Trees resolve three groups of tips at
# random; scalars are lognormal.
#   null        same posterior, independent draws, 2000 per run
#   null-sticky same posterior, autocorrelated draws, 3000 per run
#   swap        t1 and t2 exchanged in every MkPrime tree
#   sd<x>       MkPrime's rate_loss has <x> times the log-SD, e.g. sd1.5
# One test alone, on many more replicates:
#   splits-null  30 splits, autocorrelated; MkPrime ESS ~400, RevBayes ~7000
#   splits-power the same, one split differing by the tolerance (0.125)
#   splits-slow  one split of frequency 0.1 on which MkPrime mixes badly (true
#                ESS 50), among 30: false-FAIL rate
#   splits-rare  a split at 0.125 in MkPrime (true ESS 20) and 0 in RevBayes:
#                how often is it called PASS?
#   splits-tail  20 common and 200 rare splits (frequency 0.0005 to 0.05), ESS ~600
#                in both samplers: does the rare tail block a PASS?
#   scale-<d>    d in normal, t3, logexp: autocorrelated, equal spreads

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[[1]]
reps <- if (length(args) > 1L) as.integer(args[[2]]) else 100L
seed <- if (length(args) > 2L) as.integer(args[[3]]) else 1L
set.seed(seed)

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "..", "R", "gate.R"))

# First-order autoregressive draws, standard normal margins.
Ar <- function(n, rho) {
  innovations <- rnorm(n, sd = sqrt(1 - rho^2))
  as.numeric(stats::filter(innovations, rho, "recursive", init = rnorm(1)))
}

# Draws from 1..length(p) that repeat the previous draw with probability `rho`.
Sticky <- function(n, p, rho) {
  fresh <- c(TRUE, runif(n - 1L) >= rho)
  sample.int(length(p), sum(fresh), TRUE, p)[cumsum(fresh)]
}

Report <- function(label, hits) {
  ci <- stats::binom.test(sum(hits), length(hits))$conf.int
  cat(sprintf("%-14s seed %d  %-30s %4d / %4d = %.4f [%.4f, %.4f]\n", scenario,
              seed, label, sum(hits), length(hits), mean(hits), ci[1], ci[2]))
}

# --- Whole cells -----------------------------------------------------------

shapes <- expand.grid(
  a = c("((t1,t2),t3)", "((t1,t3),t2)"),
  b = c("((t4,t5),t6)", "((t4,t6),t5)", "((t5,t6),t4)"),
  c = c("((t7,t8),t9)", "((t7,t9),t8)", "((t8,t9),t7)"),
  stringsAsFactors = FALSE
)
weight <- as.vector(outer(outer(c(0.6, 0.4), c(0.7, 0.2, 0.1)), c(0.5, 0.3, 0.2)))
newick <- sprintf("((%s,%s),(%s,(t10,(t11,t12))));", shapes$a, shapes$b, shapes$c)
swapped <- chartr("#", "1", gsub("t1([,)])", "t2\\1",
                                 gsub("t2([,)])", "t#\\1", newick)))
topologies <- lapply(newick, function(x) ape::read.tree(text = x))
swappedTopologies <- lapply(swapped, function(x) ape::read.tree(text = x))

CidMatrix <- function(from, to) {
  as.matrix(TreeDist::ClusteringInfoDistance(
    structure(from, class = "multiPhylo"), structure(to, class = "multiPhylo"),
    normalize = TRUE
  ))
}

CellVerdict <- function() {
  sticky <- scenario == "null-sticky"
  rho <- if (sticky) 0.7 else 0
  n <- if (sticky) 3000L else 2000L
  mkTopologies <- if (scenario == "swap") swappedTopologies else topologies
  mkSd <- if (startsWith(scenario, "sd")) as.numeric(substring(scenario, 3)) else 1

  Shapes <- function() lapply(1:2, function(i) Sticky(n, weight, rho))
  Scalars <- function(sd) lapply(1:2, function(i) {
    draws <- lapply(ExpectedScalars, function(p) {
      exp(Ar(n, rho) * if (p == "rate_loss") sd else 1)
    })
    stats::setNames(as.data.frame(draws), ExpectedScalars)
  })
  mk <- Shapes()
  rb <- Shapes()
  all <- c(mkTopologies, topologies)
  use <- c(tabulate(unlist(mk), length(topologies)),
           tabulate(unlist(rb), length(topologies)))
  median <- all[which.min(CidMatrix(all, all) %*% use)]
  mkCid <- as.vector(CidMatrix(mkTopologies, median))
  rbCid <- as.vector(CidMatrix(topologies, median))
  GateCell(Scalars(mkSd), Scalars(1),
           lapply(mk, function(i) mkCid[i]), lapply(rb, function(i) rbCid[i]),
           lapply(mk, function(i) mkTopologies[i]),
           lapply(rb, function(i) topologies[i]),
           targetRhat = 1.025, targetEss = 256)$gate
}

# --- One test alone --------------------------------------------------------

SplitRuns <- function(p, n, rho) lapply(1:2, function(i) {
  hits <- Map(function(freq, stay) which(Sticky(n, c(freq, 1 - freq), stay) == 1L),
              p, rho)
  list(n = n, hits = stats::setNames(hits, paste0("s", seq_along(p))))
})

# One slowly mixing split among 29 that mix well.
SlowVerdict <- function(mkFreq, rbFreq, trueEss) {
  p <- rep(0.5, 30)
  slow <- (4000 - trueEss) / (4000 + trueEss)
  test <- SplitFreqTest(list(
    mk = SplitRuns(replace(p, 1, mkFreq), 2000L, c(slow, rep(0, 29))),
    rb = SplitRuns(replace(p, 1, rbFreq), 2000L, 0)
  ), alpha = 0.05 / 3)
  i <- match("s1", test$split)
  c(fail = test$shifted[[i]], weak = test$underpowered[[i]],
    seen = test$mkp_freq[[i]] > 0)
}

TailVerdict <- function() {
  p <- c(runif(20, 0.08, 0.92), exp(runif(200, log(0.0005), log(0.05))))
  Runs <- function() SplitRuns(p, 2000L, 0.74)
  test <- SplitFreqTest(list(mk = Runs(), rb = Runs()), alpha = 0.05 / 3)
  c(fail = any(test$shifted), common = any(test$underpowered & test$tested),
    rare = any(test$underpowered & !test$tested))
}

SplitVerdict <- function(difference) {
  p <- runif(30, 0.08, 0.92)
  p[[1]] <- 0.5
  mkP <- replace(p, 1, 0.5 + difference)
  test <- SplitFreqTest(list(mk = SplitRuns(mkP, 2000L, 0.82),
                             rb = SplitRuns(p, 5000L, 0.18)), alpha = 0.05 / 3)
  c(fail = any(test$shifted), first = test$shifted[[1]],
    weak = any(test$underpowered))
}

ScaleVerdict <- function(shape) {
  Quantile <- switch(shape, normal = identity,
                     t3 = function(x) qt(pnorm(x), 3),
                     logexp = function(x) log(qexp(pnorm(x))))
  Runs <- function() lapply(1:2, function(i) Quantile(Ar(2000L, 0.8)))
  ScaleShiftTest(Runs(), Runs(), nTests = 15L)$z
}

if (scenario %in% c("splits-slow", "splits-rare")) {
  out <- if (scenario == "splits-slow") {
    replicate(reps, SlowVerdict(0.1, 0.1, 50))
  } else {
    replicate(reps, SlowVerdict(0.125, 0, 20))
  }
  Report("slow split FAILs", out["fail", ])
  Report("slow split UNDERPOWERED", out["weak", ] & !out["fail", ])
  Report("slow split PASS", !out["weak", ] & !out["fail", ])
  Report("slow split never sampled", !out["seen", ])
} else if (scenario == "splits-tail") {
  out <- replicate(reps, TailVerdict())
  Report("any split FAILs (nominal .0167)", out["fail", ])
  Report("a tested split UNDERPOWERED", out["common", ])
  Report("a rare split UNDERPOWERED", out["rare", ])
} else if (startsWith(scenario, "splits-")) {
  difference <- if (scenario == "splits-power") 0.125 else 0
  out <- replicate(reps, SplitVerdict(difference))
  Report("any split FAILs (nominal .0167)", out["fail", ])
  Report("the 0.5-frequency split FAILs", out["first", ])
  Report("underpowered", out["weak", ])
} else if (startsWith(scenario, "scale-")) {
  z <- replicate(reps, ScaleVerdict(substring(scenario, 7)))
  Report("|z| > 1.96 (nominal .05)", abs(z) > qnorm(0.975))
  Report("FAIL (nominal .0033)", abs(z) > qnorm(1 - 0.05 / 30))
} else {
  gates <- replicate(reps, CellVerdict(), simplify = FALSE)
  Any <- function(reason) vapply(gates, function(g) {
    any(grepl(reason, g$reasons, fixed = TRUE))
  }, logical(1))
  verdicts <- vapply(gates, function(g) {
    if (any(g$verdict == "FAIL")) "FAIL" else
      if (any(g$verdict == "UNDERPOWERED")) "UNDERPOWERED" else "PASS"
  }, character(1))
  Report("cell PASS", verdicts == "PASS")
  Report("cell FAIL", verdicts == "FAIL")
  for (reason in c("unconverged", "cross_rhat", "mean_shift", "scale_shift",
                   "split_frequency")) {
    Report(paste("  reason", reason), Any(reason))
  }
}
