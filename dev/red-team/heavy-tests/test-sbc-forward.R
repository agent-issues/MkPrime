#!/usr/bin/env Rscript
# Checks that sbc.R's Mk' forward matches the model MkPrime infers under (#501):
# k' truncated to [2, K] with kprimeTruncK = K on the inference side, and each
# recorded character from the joint Pr(K = k, y | V) = pi(k) L(y | k) / D.
# Holding k' fixed, or the rate category, while redrawing must fail the gates.
#
# Run from the repository root (about five minutes):
#   Rscript dev/red-team/heavy-tests/test-sbc-forward.R

.Ok <- function(label, cond) {
  cat(sprintf("%-66s %s\n", label, if (isTRUE(cond)) "PASS" else "*** FAIL"))
  if (!isTRUE(cond)) stop(label)
}

suppressPackageStartupMessages({
  source("dev/red-team/heavy-tests/load-mkprime.R")
  LoadMkPrime(".")
})
source("dev/red-team/heavy-tests/kprime-viability/T-EG-C-forward.R")

# sbc.R's forward helpers, evaluated without running the harness.
sbcR <- "dev/red-team/heavy-tests/sbc.R"
sbc <- new.env(parent = globalenv())
wanted <- c(
  "EXPSTEPS_FIXED", "K_MAX_PRIOR", "N_CAT", "ALL_ARMS", ".simJCchar",
  ".canonicaliseLabels", ".drawKPrime", ".SimCharacters", ".InferenceModelArgs"
)
for (e in as.list(parse(sbcR, keep.source = FALSE))) {
  if (is.call(e) && identical(e[[1L]], quote(`<-`)) &&
        as.character(e[[2L]]) %in% wanted) {
    eval(e, sbc)
  }
}
defined <- ls(sbc, all.names = TRUE)
.Ok("sbc.R defines every forward helper", all(wanted %in% defined))

K <- sbc$K_MAX_PRIOR
arms <- Filter(function(a) a$model == "Mkp", sbc$ALL_ARMS)
names(arms) <- vapply(arms, `[[`, "", "prior")
emp <- MkPrime::empiricalNObs
hp <- list(
  kprimeHyperA = 1, kprimeHyperB = 1, kprimeLogseriesC = 0.5,
  empiricalNObs = emp
)

# pi(k) on 2..K, as inference evaluates it.
.Prior <- function(prior, p) {
  k <- 2:K
  w <- switch(prior,
    geometric = stats::dgeom(k - 2L, p),
    empirical_geometric = exp(MkPrime:::.LogEmpGeomCapped(emp, p, K)$logPk[k]),
    logseries = hp$kprimeLogseriesC^k / k
  )
  # Return:
  w / sum(w)
}

# On two tips Pr(V | k) depends strongly on k. A finite path length and widely
# spread categories let the category control fail. Pr(V | k) comes from the
# kernel inference uses for D, so the forward's JC convention is checked too.
twoTip <- TreeTools::Preorder(ape::read.tree(text = "(a:0.5,b:0.5);"))
rates <- MkPrime:::DiscreteLognormalRates(2.5, sbc$N_CAT)
prVariable <- 1 - MkPrime:::lumped_const_probs(
  twoTip$edge[, 1], twoTip$edge[, 2], twoTip$edge.length, 2L, rates,
  matrix(0L, 2L, 1L), as.numeric(2:K)
)[1, ]
.Joint <- function(prior, p) {
  w <- .Prior(prior, p) * prVariable
  # Return:
  w / sum(w)
}

# Chi-square p-value of iid k' draws against a pmf on 2..K; cells expecting
# fewer than 5 draws are pooled so the asymptotic null holds.
.ChisqP <- function(k, pmf) {
  observed <- tabulate(k, nbins = K)[2:K]
  if (any(observed[pmf == 0] > 0)) return(0)
  observed <- observed[pmf > 0]
  expected <- length(k) * pmf[pmf > 0]
  small <- expected < 5
  if (any(small)) {
    observed <- c(observed[!small], sum(observed[small]))
    expected <- c(expected[!small], sum(expected[small]))
  }
  stat <- sum((observed - expected)^2 / expected)
  stats::pchisq(stat, df = length(expected) - 1L, lower.tail = FALSE)
}

# Negative control: k' redrawn whole, but the category drawn once per character.
.FixedCategory <- function(arm, p, n) {
  vapply(seq_len(n), function(i) {
    rate <- rates[sample.int(length(rates), 1L)]
    repeat {
      k <- sbc$.drawKPrime(arm, p, hp, 1L)
      v <- sbc$.simJCchar(twoTip, k, rate)
      if (length(unique(v)) >= 2L) break
    }
    # Return:
    k
  }, integer(1))
}

set.seed(5010)
nChar <- 2e4L
p <- 0.3
for (prior in names(arms)) {
  arm <- arms[[prior]]
  joint <- .Joint(prior, p)
  chars <- sbc$.SimCharacters(arm, twoTip, p, hp, rates, nChar)
  kFixed <- sbc$.drawKPrime(arm, p, hp, nChar)
  catFixed <- .FixedCategory(arm, p, 3L * nChar)
  Label <- function(x) sprintf("%s: %s", prior, x)
  .Ok(Label("recorded characters all vary"), all(chars$kObs == 2L))
  .Ok(Label("recorded k' lie in [2, K]"), all(chars$kTrue %in% 2:K))
  .Ok(Label("recorded k' follow the joint"), .ChisqP(chars$kTrue, joint) > 1e-3)
  .Ok(Label("control fails: k' fixed"), .ChisqP(kFixed, joint) < 1e-10)
  .Ok(Label("control fails: category fixed"), .ChisqP(catFixed, joint) < 1e-10)
}

# MkNT: k is data, so recorded k follow the clamped geometric, not the joint.
armNames <- vapply(sbc$ALL_ARMS, `[[`, "", "name")
mknt <- sbc$ALL_ARMS[[which(armNames == "MkNT_geometric")]]
recordedK <- sbc$.SimCharacters(mknt, twoTip, p, hp, rates, nChar)$kTrue
clamped <- c(stats::dgeom(0:17, p), stats::pgeom(17, p, lower.tail = FALSE))
mkntPmf <- c(clamped, rep(0, K - 20L))
.Ok("MkNT: recorded k follow the prior", .ChisqP(recordedK, mkntPmf) > 1e-3)

# Low p puts most untruncated empirical_geometric mass above K.
kLow <- sbc$.drawKPrime(arms$empirical_geometric, 0.005, hp, 1e5L)
lowPrior <- .Prior("empirical_geometric", 0.005)
.Ok("empirical_geometric at p = 0.005: no k' exceeds K", max(kLow) <= K)
.Ok("empirical_geometric at p = 0.005: matches truncated prior",
    .ChisqP(kLow, lowPrior) > 1e-3)

for (arm in sbc$ALL_ARMS) {
  args <- sbc$.InferenceModelArgs(arm, hp)
  if (arm$model == "Mkp") {
    model <- do.call(MkPrime::MkPrimeModel, args)
    truncK <- as.integer(model$kprimeTruncK)
    .Ok(paste(arm$name, "inference truncates k' at K"), identical(truncK, K))
  } else {
    .Ok(paste(arm$name, "sets no k' truncation"), is.null(args$kprimeTruncK))
  }
}
