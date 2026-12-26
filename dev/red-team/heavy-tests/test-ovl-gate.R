#!/usr/bin/env Rscript
# Checks the statistics and the move-flag guard of T-OVL-sampled-vs-marginal.R
# (#719): false-FAIL rates under equal posteriors, detection of unequal ones, and
# results that must not read as PASS.
#
# Run from the repository root (one to two minutes; compiles nothing, runs no chain):
#   Rscript dev/red-team/heavy-tests/test-ovl-gate.R

source("dev/red-team/heavy-tests/marginal-k/T-OVL-sampled-vs-marginal.R")

failed <- character(0L)
ok <- function(label, cond) {
  cat(sprintf("%-68s %s\n", label, if (isTRUE(cond)) "PASS" else "*** FAIL"))
  if (!isTRUE(cond)) failed <<- c(failed, label)
}

## ---- Simulated chains ------------------------------------------------------
set.seed(719)
N_DRAW <- N_STORE

# Stationary AR(1) chains, one per column, pushed through a quantile function (a
# Gamma(2) is the sum of two exponentials) so that the marginal is exact. `rho` = 7 / 9 gives the normal an ESS of N / 8,
# about ESS_MEAN: the least the gate accepts.
Chains <- function(shape, rho, nChain) {
  if (shape == "gamma2") {
    return(Chains("exponential", rho, nChain) +
             Chains("exponential", rho, nChain))
  }
  e <- matrix(stats::rnorm(N_DRAW * nChain), N_DRAW)
  z <- if (rho == 0) e else {
    e[1L, ] <- e[1L, ] / sqrt(1 - rho ^ 2)
    sqrt(1 - rho ^ 2) * unclass(stats::filter(e, rho, "recursive"))
  }
  # Return:
  switch(
    shape,
    normal = z,
    exponential = -stats::pnorm(z, lower.tail = FALSE, log.p = TRUE),
    lognormal = exp(0.6 * z) # excess kurtosis about 10
  )
}

Compare <- function(x, y) {
  r <- as.data.frame(do.call(rbind, lapply(seq_len(ncol(x)), function(i) {
    r <- compare_param(x[, i], y[, i])
    c(d_mean = r$d_mean, d_sd = r$d_sd,
      gaussian = abs(r$sd_s - r$sd_m) /
        sqrt(r$sd_s ^ 2 / (2 * r$ess_s) + r$sd_m ^ 2 / (2 * r$ess_m)),
      fail = r$status == "FAIL", pass = r$status == "PASS",
      suspect = r$status == "SUSPECT")
  })))
  r$pass <- r$pass == 1
  r$fail <- r$fail == 1
  # Return:
  r
}

# At the critical value for 1 false FAIL in 370 tests (3 SEs of a normal); the
# grid's own value is stricter, too much so to measure here.
NOMINAL <- 2 * stats::pnorm(-3)
crit <- stats::qt(1 - NOMINAL / 2, 2L * (N_BATCH - 1L))
N_SIM <- 2000L
cat(sprintf("\nFalse-FAIL rates, %d pairs of chains (nominal %.2f%%)\n", N_SIM,
            100 * NOMINAL))
null <- list()
for (shape in c("normal", "gamma2", "exponential", "lognormal")) {
  for (rho in c(0, 7 / 9)) {
    r <- do.call(rbind, lapply(1:8, function(i) {
      Compare(Chains(shape, rho, N_SIM / 8L), Chains(shape, rho, N_SIM / 8L))
    }))
    rate <- c(mean = mean(r$d_mean > crit), sd = mean(r$d_sd > crit),
              gaussian = mean(r$gaussian > 3), gate = mean(r$fail))
    label <- sprintf("%s, %s", shape,
                     if (rho == 0) "independent" else "autocorrelated")
    null[[label]] <- rate
    cat(sprintf("  %-28s mean %.2f%%  sd %.2f%%  Gaussian SE %5.2f%%  gate %.2f%%\n",
                label, 100 * rate[["mean"]], 100 * rate[["sd"]],
                100 * rate[["gaussian"]], 100 * rate[["gate"]]))
  }
}
null <- do.call(rbind, null)
# 1% is 20 of 2000: P < 1e-5 at the nominal rate.
ok("mean test: false-FAIL rate below 1% in every case",
   all(null[, "mean"] < 0.01))
ok("sd test: false-FAIL rate below 1% in every case", all(null[, "sd"] < 0.01))
ok("gate at the grid's own critical value: false-FAIL rate at most 0.3%",
   all(null[, "gate"] <= 0.003))
ok("the simulation exposes an SE that assumes normal draws",
   all(null[grep("exponential|lognormal", rownames(null)), "gaussian"] > 0.03))

# Below its targets the gate can still FAIL, where batch means are weaker. Twice
# the nominal rate per comparison is 0.21%; 0.5% is 10 of 2000.
cat("\nEqual posteriors, chains short of the ESS targets\n")
for (shape in c("normal", "exponential")) {
  for (ess in c(200, 100)) {
    rho <- (N_DRAW / ess - 1) / (N_DRAW / ess + 1)
    r <- do.call(rbind, lapply(1:4, function(i) {
      Compare(Chains(shape, rho, N_SIM / 4L), Chains(shape, rho, N_SIM / 4L))
    }))
    cat(sprintf("  %-12s ESS %d: FAIL %.2f%%, SUSPECT %.2f%%, PASS %.2f%%\n", shape,
                as.integer(ess), 100 * mean(r$fail), 100 * mean(r$suspect),
                100 * mean(r$pass)))
    ok(sprintf("%s, ESS %d: false-FAIL rate at most 0.5%%, never a PASS", shape,
               as.integer(ess)), mean(r$fail) <= 0.005 && !any(r$pass))
  }
}

## ---- Real differences ------------------------------------------------------
cat("\nDetection of a difference at the tolerance, autocorrelated chains\n")
N_POWER <- 400L
for (shape in c("normal", "gamma2", "exponential")) {
  # An ESS near the targets; heavier tails need more draws for the same sd-ESS.
  rho <- c(normal = 7, gamma2 = 5, exponential = 3)[[shape]]
  rho <- (rho - 1) / (rho + 1)
  x <- Chains(shape, rho, N_POWER)
  y <- Chains(shape, rho, N_POWER)
  centre <- c(normal = 0, gamma2 = 2, exponential = 1)[[shape]]
  spread <- c(normal = 1, gamma2 = sqrt(2), exponential = 1)[[shape]]
  wide <- Compare(x, centre + SD_TOL * (y - centre))
  moved <- Compare(x, y + MEAN_TOL * spread)
  cat(sprintf("  %-12s sd x%.2f: FAIL %.0f%%, PASS %.0f%%   ", shape, SD_TOL,
              100 * mean(wide$fail), 100 * mean(wide$pass)),
      sprintf("mean +%.2f SD: FAIL %.0f%%, PASS %.0f%%\n", MEAN_TOL,
              100 * mean(moved$fail), 100 * mean(moved$pass)), sep = "")
  ok(sprintf("%s: a %.2fx sd is a FAIL in most pairs", shape, SD_TOL),
     mean(wide$fail) > 0.75 && mean(wide$pass) < 0.25)
  ok(sprintf("%s: a %.2f SD shift is a FAIL in most pairs", shape, MEAN_TOL),
     mean(moved$fail) > 0.75 && mean(moved$pass) < 0.25)
  ok(sprintf("%s: twice the tolerance never passes", shape),
     !any(Compare(x, centre + SD_TOL ^ 2 * (y - centre))$pass) &&
       !any(Compare(x, y + 2 * MEAN_TOL * spread)$pass))
}

## ---- What must not read as PASS --------------------------------------------
cat("\n")
Status <- function(x, y) compare_param(x, y)$status
iid <- stats::rnorm(N_DRAW)
other <- stats::rnorm(N_DRAW)
ok("two good chains of one posterior PASS", Status(iid, other) == "PASS")
ok("a chain that never moves is a FAIL, not INCONCLUSIVE",
   Status(iid, rep(0, N_DRAW)) == "FAIL" &&
     Status(rep(0, N_DRAW), rep(0, N_DRAW)) == "FAIL")
ok("a chain that freezes for its last 5% is a FAIL",
   Status(iid, replace(other, 4751:5000, other[[4750L]])) == "FAIL")
ok("a chain that moves once, then freezes, is a FAIL",
   Status(iid, c(1, 2, rep(3, N_DRAW - 2L))) == "FAIL")
ok("a chain that often repeats its value has not frozen",
   !any(replicate(200L, Frozen(rep(stats::rnorm(50L),
                                   1L + stats::rgeom(50L, 1 / 40))))))
ok("no draws at all is INCONCLUSIVE",
   Status(double(0L), other) == "INCONCLUSIVE")
ok("a non-finite draw is a FAIL", Status(iid, replace(other, 9L, NaN)) == "FAIL")
ok("too few effective draws is INCONCLUSIVE",
   Status(iid[1:500], other[1:500]) == "INCONCLUSIVE")
slowPair <- Chains("normal", 0.85, 100L) # ESS about 400
shifted <- Compare(slowPair[, 1:50], slowPair[, 51:100] + 2)
ok("a gross difference is a FAIL short of the ESS targets", all(shifted$fail))
ok("a gross difference below the ESS floor is SUSPECT",
   Status(Chains("normal", 0.99, 1L)[, 1L],
          Chains("normal", 0.99, 1L)[, 1L] + 20) == "SUSPECT")
grid <- rep(c("PASS", "INCONCLUSIVE"), each = 8L)
names(grid) <- rep("p", 16L)
ok("half the cells INCONCLUSIVE can PASS; one of them SUSPECT cannot",
   OvlVerdict(grid, "p") == "PASS" &&
     OvlVerdict(replace(grid, 16L, "SUSPECT"), "p") == "INCONCLUSIVE")
walks <- replicate(200L, cumsum(stats::rnorm(N_DRAW)))
ok("a random walk never PASSes",
   !any(Compare(walks[, 1:100], walks[, 101:200])$pass))
heavy <- Chains("lognormal", 7 / 9, 200L)
ok("an sd too poorly known is not a PASS, however well the mean is known",
   !any(vapply(seq_len(100L), function(i) {
     r <- compare_param(heavy[, i], heavy[, i + 100L])
     r$status == "PASS" && min(r$ess_sd_s, r$ess_sd_m) < ESS_SD
   }, logical(1L))))
ok("a difference in the mean is a FAIL even where the sd is INCONCLUSIVE",
   local({
     x <- exp(1.5 * stats::rnorm(N_DRAW))
     y <- exp(1.5 * stats::rnorm(N_DRAW)) + 3
     r <- compare_param(x, y)
     r$status == "FAIL" && min(r$ess_sd_s, r$ess_sd_m) < ESS_SD
   }))

## ---- Budget ----------------------------------------------------------------
Pilot <- function(x) {
  matrix(x, N_DRAW, length(PARAMS), dimnames = list(NULL, PARAMS))
}
good <- Pilot(stats::rnorm(N_DRAW * 3L))
slow <- good
slow[, "p"] <- Chains("normal", 0.99, 1L)
ok("a pilot that mixes well needs no longer main run",
   MainIter(good, N_PILOT) == N_PILOT)
ok("one slow parameter lengthens the main run",
   MainIter(slow, N_PILOT) > 2L * N_PILOT)
heavyPilot <- good
heavyPilot[, "p"] <- exp(1.2 * stats::rnorm(N_DRAW))
s <- bm_stats(heavyPilot[, "p"])
ok("a poorly known sd lengthens the main run, by the stated margin",
   s$ess > ESS_MEAN && ESS_SD / s$ess_sd > ESS_MEAN / s$ess &&
     abs(MainIter(heavyPilot, N_PILOT) -
           2 * N_PILOT * ESS_SD / s$ess_sd) <= 1)
ok("a pilot with a stuck parameter asks for the longest run",
   MainIter(replace(good, seq_len(N_DRAW), 1), N_PILOT) == MAX_ITER)

## ---- MARGINAL_K_OVL_EXTRA must change what runs ----------------------------
# The R sources of this tree, not an installed copy that may be older.
pkg <- new.env(parent = globalenv())
for (f in list.files("R", "\\.R$", full.names = TRUE)) {
  code <- sub("^\ufeff", "", readLines(f, encoding = "UTF-8", warn = FALSE))
  eval(parse(text = code, keep.source = FALSE, encoding = "UTF-8"), pkg)
}
Arms <- function(...) {
  flags <- c(...)
  extra <- stats::setNames(as.list(rep(TRUE, length(flags))), flags)
  tryCatch(ExtraMoves(extra, 8L, 24L, pkg)$arms, error = conditionMessage)
}
for (flag in c("gibbsSpr", "gibbsSubtreeSwap")) {
  ok(sprintf("%s alone stops: it changes neither arm", flag),
     grepl(paste0(flag, " changes the move schedule of neither"), Arms(flag)))
}
ok("a flag that does nothing stops the run beside one that works",
   all(grepl("gibbsSpr changes the move schedule of neither",
             Arms("weightedSpr", "gibbsSpr"))))
both <- c("weightedSpr", "weightedSubtreeSwap", "weightedBranchScale",
          "blockGibbsBranch")
ok("each opt-in tree move changes both arms",
   identical(Arms(both), stats::setNames(rep("sampled_k and marginal_k", 4L),
                                         both)))
ok("gibbsPMarginal changes the marginal arm only",
   identical(Arms("gibbsPMarginal"), c(gibbsPMarginal = "marginal_k")))

ok("the moves a flag adds are named for each arm",
   identical(ExtraMoves(list(gibbsPMarginal = TRUE, weightedSpr = TRUE), 8L, 24L,
                        pkg)$moves,
             list(sampled_k = "weighted_spr",
                  marginal_k = c("weighted_spr", "gibbs_p_marginal"))))

if (length(failed)) {
  stop(length(failed), " check(s) failed")
}
cat("\nALL CHECKS PASSED\n")
