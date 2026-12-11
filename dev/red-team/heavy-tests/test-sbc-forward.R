#!/usr/bin/env Rscript
# Checks that sbc.R's Mk' forward matches the model MkPrime infers under (#501):
# k' truncated to [2, K] with kprimeTruncK = K on the inference side, and each
# recorded character from the joint Pr(K = k, y | V) = pi(k) L(y | k) / D.
# Holding k' fixed, or the rate category, while redrawing must fail the gates.
#
# Run from the repository root (about a minute):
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
.Ok("sbc.R defines every forward helper", all(wanted %in% ls(sbc, all.names = TRUE)))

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

# Two tips at path length pathLen: Pr(V | k) has a closed form. A finite
# length and widely spread categories let the category control fail.
pathLen <- 1
twoTip <- TreeTools::Preorder(ape::read.tree(text = "(a:0.5,b:0.5);"))
rates <- MkPrime:::DiscreteLognormalRates(2.5, sbc$N_CAT)
.PrVariable <- function(k, rate = rates) {
  vapply(k, function(kk) {
    mean((1 - 1 / kk) * (1 - exp(-kk * rate * pathLen / (kk - 1))))
  }, double(1))
}
.Joint <- function(prior, p) {
  w <- .Prior(prior, p) * .PrVariable(2:K)
  # Return:
  w / sum(w)
}

# Chi-square p-value of iid k' draws against a pmf on 2..K; cells expecting
# fewer than 5 draws are pooled so the asymptotic null holds.
.ChisqP <- function(k, pmf) {
  observed <- tabulate(k, nbins = K)[2:K]
  expected <- length(k) * pmf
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
  .Ok(sprintf("%s: recorded characters all vary", prior),
      all(chars$kObs == 2L))
  .Ok(sprintf("%s: recorded k' lie in [2, K]", prior),
      min(chars$kTrue) >= 2L && max(chars$kTrue) <= K)
  .Ok(sprintf("%s: recorded k' follow the joint Pr(K, y | V)", prior),
      .ChisqP(chars$kTrue, joint) > 1e-3)
  .Ok(sprintf("%s: negative control, k' held fixed, fails", prior),
      .ChisqP(sbc$.drawKPrime(arm, p, hp, nChar), joint) < 1e-10)
  .Ok(sprintf("%s: negative control, category held fixed, fails", prior),
      .ChisqP(.FixedCategory(arm, p, 3L * nChar), joint) < 1e-10)
}

# Low p puts most untruncated empirical_geometric mass above K.
kLow <- sbc$.drawKPrime(arms$empirical_geometric, 0.005, hp, 1e5L)
.Ok("empirical_geometric at p = 0.005: no k' exceeds K", max(kLow) <= K)
.Ok("empirical_geometric at p = 0.005: forward matches the truncated prior",
    .ChisqP(kLow, .Prior("empirical_geometric", 0.005)) > 1e-3)

for (arm in sbc$ALL_ARMS) {
  args <- sbc$.InferenceModelArgs(arm, hp)
  if (arm$model == "Mkp") {
    model <- do.call(MkPrime::MkPrimeModel, args)
    .Ok(sprintf("%s: inference truncates k' at the forward's K", arm$name),
        identical(as.integer(model$kprimeTruncK), K))
  } else {
    .Ok(sprintf("%s: MkNT inference sets no k' truncation", arm$name),
        is.null(args$kprimeTruncK))
  }
}
