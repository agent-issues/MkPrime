#' Marginal likelihood via stepping-stone sampling
#'
#' Estimates the marginal likelihood of the data under the Mk' model using
#' stepping-stone sampling (Xie et al., 2011). This runs MCMC at a series of
#' "power posteriors" interpolating between the prior (beta = 0) and the full
#' posterior (beta = 1), then combines the results into a marginal likelihood
#' estimate.
#'
#' @param data A `phyDat` object or `MkPrimeData` object. To fix the number
#'   of states of some characters, as `knownStates` does in [RunMkPrime()],
#'   pass `MkPrimeData(data, knownStates = ...)`.
#' @param tree `phylo` object giving the starting tree, or `NULL` to start from
#'   a neighbour-joining tree; missing edge lengths are set as in
#'   [RunMkPrime()].
#' @param neomorphic Integer vector of neomorphic character indices (if `data`
#'   is `phyDat`). Ignored if `data` is `MkPrimeData`.
#' @param model An `MkPrimeModel` object. Default: `MkPrimeModel()`.
#' @param mcmc `MkPrimeMCMC` object supplying the move schedule and proposal
#'   tuning for each stone; its run-length, stopping-rule and heating
#'   (`nChains`, `heat`) settings are ignored.
#' @param nStones Number of stepping stones (power posterior levels). Default 50.
#' @param nIter Number of MCMC iterations per stone, each a single move (not
#'   a sweep through every move type). Default 1000.
#' @param warmup Warmup iterations per stone (discarded), counted as for
#'   `nIter`. Default 200.
#' @param burnin Integer specifying the number of discarded iterations at
#'   beta = 1 before a descending run (see Details) reaches its first stone.
#' @param alpha Shape parameter for the Beta(alpha, 1) quantile schedule.
#'   Smaller values concentrate more stones near beta = 0 where the integrand
#'   changes fastest. Default 0.3 (Xie et al. recommendation).
#' @param fixTopology If `TRUE`, fix the tree topology and only sample
#'   continuous parameters + branch lengths. Default `FALSE`.
#' @param nRuns Integer specifying the number of runs through the whole
#'   ladder, alternately descending and ascending; at least two are needed for
#'   a standard error. Default 2.
#' @param verbose Logical specifying whether to report per-stone progress;
#'   see [MkPrimeVerbosity()].
#'
#' @return A list with components:
#'   \describe{
#'     \item{log_marginal}{Log marginal likelihood estimate: the mean of
#'       `run_log_marginal`.}
#'     \item{se}{Standard error of the estimate, never less than half the gap
#'       between descending and ascending runs (see Details); `NA` when
#'       `nRuns = 1`.}
#'     \item{run_log_marginal}{The estimate from each run alone (length `nRuns`).}
#'     \item{log_ratios}{Per-stone log ratios, averaged over runs (length
#'       `nStones`). Under `likelihoodMode = "sampled_k"` their sum omits the
#'       log prior mass that `log_marginal` includes (see Details).}
#'     \item{betas}{The beta schedule used.}
#'   }
#'   If any stone of any run has no finite log-likelihood, or an infinite one,
#'   `log_marginal` and `se` are `NA`, with a warning.
#'
#' @details
#' Every stone runs for `warmup + nIter` iterations under the schedule `model`
#' and `mcmc` specify, with the moves of any prior-only [MkPrimeExtension()],
#' less the 2D joint proposals (which need a correlation this function does not
#' adapt) and `gibbs_p_marginal` (which is not tempered), and with no weight
#' adaptation. An extension's `log_prior` need not be normalised: the estimate
#' is taken relative to the prior stone.
#' One iteration performs one move, so a stone updates a parameter about
#' `nIter` times the weight of the moves that change it; a large tree, whose
#' many branch lengths share those weights, needs a correspondingly larger
#' `nIter`.
#'
#' Estimates under different models can be compared only where the data and the
#' character classification (which characters are neomorphic, transformational
#' or of known state) match.
#'
#' Under `likelihoodMode = "sampled_k"`, no stone visits `k'_i < kObs_i`, so
#' the prior-only stone is normalised on `k' >= kObs` alone; the estimate adds
#' back the log prior mass of that region, integrated numerically over the
#' `k'` prior's hyperparameters.
#'
#' Each run is one chain that carries its state from stone to stone.
#' Odd-numbered runs first sample the posterior (beta = 1) for `burnin`
#' iterations, then descend from the highest stone, `betas[nStones]`, to the
#' prior; even-numbered runs climb from the prior to that stone. A stone too
#' short for the chain to equilibrate keeps some of the log-likelihood of the
#' stone before it, which biases a descending run upwards and an ascending run
#' downwards (Lartillot & Philippe 2006). With an even `nRuns`, half the runs go
#' each way, so the biases partly cancel in their mean, but they need not be
#' equal; a single run descends, and is biased upwards when stones are short.
#'
#' The first run starts from `tree`; later runs start from a perturbed copy (a
#' few random nearest-neighbour interchanges, unless `fixTopology`, and jittered
#' branch lengths) and, under a geometric `k'` prior, a random `p`. The estimate
#' is the mean of the `n = nRuns` runs' own estimates; its standard error is
#' the larger of \eqn{s / \sqrt{n}}, where \eqn{s} is their standard deviation,
#' and half the gap between the mean descending and mean ascending estimate.
#' More runs shrink the first but not the lag bias, which the second stands in
#' for. A warning is given when the gap exceeds what the scatter among runs in
#' the same direction explains (a two-sided *t* test at the 5% level, which
#' needs at least three runs): raise `nIter`, not `nRuns`, to reduce it. With
#' two runs the standard error is half their difference, which cannot separate
#' lag from chance. An error computed from each stone's draws alone (the delta
#' method of Xie et al. 2011) misses the autocorrelation that carries from stone
#' to stone, and can understate the true error several-fold.
#'
#' @references
#' Lartillot, N., & Philippe, H. (2006). Computing Bayes factors using
#' thermodynamic integration. *Systematic Biology*, 55(2), 195--207.
#'
#' Xie, W., Lewis, P.O., Fan, Y., Kuo, L., & Chen, M.-H. (2011).
#' Improving marginal likelihood estimation for Bayesian phylogenetic model
#' selection. *Systematic Biology*, 60(2), 150--160.
#'
#' @family diagnostics and model comparison
#' @export
mkp_stepping_stone <- function(data, tree = NULL,
                              neomorphic = integer(0),
                              model = NULL,
                              mcmc = NULL,
                              nStones = 50L,
                              nIter = 1000L,
                              warmup = 200L,
                              burnin = 5L * (nIter + warmup),
                              alpha = 0.3,
                              fixTopology = FALSE,
                              nRuns = 2L,
                              verbose = MkPrimeVerbosity() > 0L) {

  # --- Input processing ---
  if (inherits(data, "MkPrimeData")) {
    mkd <- data
  } else {
    mkd <- MkPrimeData(data, neomorphic = neomorphic)
  }

  if (is.null(tree)) {
    njInput <- if (inherits(data, "phyDat")) data else mkd$phyDat
    tree <- TreeTools::NJTree(njInput)
    if (verbose) {
      cli::cli_alert_info("No starting tree supplied; using neighbour-joining tree.")
    }
  }

  classIdx <- vapply(mkd$partitions, function(p) as.integer(p$classIdx %||% 1L),
                     integer(1))
  if (any(classIdx > 1L)) {
    cli::cli_abort(c(
      "{.fn mkp_stepping_stone} does not support partitioned models.",
      "i" = "Supply {.arg data} without a user {.arg partition}."
    ))
  }

  if (is.null(model)) model <- MkPrimeModel()
  if (.ExtensionHasLik(model)) {
    cli::cli_abort(c(
      "{.fn mkp_stepping_stone} does not support extension likelihoods.",
      "i" = "Extensions that contribute only parameters and priors are fine."
    ))
  }
  if (identical(model$coding, "informative")) {
    mkd <- .DropUninformable(mkd)
  }
  if (is.null(mcmc)) mcmc <- MkPrimeMCMC()
  if (isTRUE(mcmc$gibbsPMarginal)) {
    # gibbs_p_marginal accepts on a truncation-normaliser ratio that carries
    # no power, so in a stone it would draw p from the beta = 1 conditional.
    cli::cli_warn(c(
      "{.arg gibbsPMarginal} is ignored by {.fn mkp_stepping_stone}.",
      "i" = "{.code gibbs_p_marginal} is not tempered; {.code mh_logit_p}
             samples {.code p} in each stone instead."
    ))
    mcmc$gibbsPMarginal <- FALSE
  }
  model <- .FinalizeModel(model, NULL, mkd)
  tree <- .PrepareStartTree(tree, mkd, model$expSteps)

  nStones <- .CheckWholeNumber(nStones, "nStones")
  nIter <- .CheckWholeNumber(nIter, "nIter")
  warmup <- .CheckWholeNumber(warmup, "warmup", minimum = 0L)
  burnin <- .CheckWholeNumber(burnin, "burnin", minimum = 0L)
  nRuns <- .CheckWholeNumber(nRuns, "nRuns")
  if (!(is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) &&
        alpha > 0)) {
    cli::cli_abort(
      "{.arg alpha} must be a single positive finite number, not {.val {alpha}}."
    )
  }

  # --- Beta schedule: quantiles of Beta(alpha, 1) ---
  # beta_k = (k/K)^(1/alpha), k = 0, ..., K
  # This concentrates stones near beta = 0
  betas <- ((seq_len(nStones + 1L) - 1L) / nStones)^(1 / alpha)
  # betas[1] = 0 (prior only), betas[nStones + 1] = 1 (full posterior)

  starts <- .SteppingStoneStarts(tree, nRuns, fixTopology, mkd, model)

  moves <- .SteppingStoneMoves(
    nrow(tree$edge), sum(mkd$type == "transformational"),
    any(mkd$type == "neomorphic"), mcmc, model, fixTopology, .RateNeoLive(mkd)
  )
  moveWeights <- vapply(moves, `[[`, numeric(1), "weight")
  names(moveWeights) <- vapply(moves, `[[`, character(1), "name")
  moveWeights <- moveWeights / sum(moveWeights)
  pinnedWeights <- .SchedulePins(
    moveWeights, vapply(moves, `[[`, character(1), "type"),
    .ResolvePinnedWeights(mcmc$moveWeights, names(moveWeights))
  )
  if (!is.null(pinnedWeights)) {
    moveWeights <- .NormalizeMoveWeights(moveWeights, pinnedWeights)
  }

  mcmcTuning <- mcmc$tuning
  mcmcData <- .InitMcmcData(mkd, model)
  set_branch_bins(mcmcData, mcmc$nBranchBins)
  transIdx <- which(mkd$type == "transformational")

  # Before the stones, so a failed quadrature costs no sampling.
  logZ0 <- .LogZ0(model, mkd)

  descending <- seq_len(nRuns) %% 2L == 1L

  # One chain per run walks the whole ladder, carrying its state from stone
  # to stone; that carry-over is why runs, not stones, are the replicates.
  logLiks <- lapply(seq_len(nRuns), function(run) {
    statePtr <- .InitMcmcChain(starts[[run]])
    fill_partition_cache(mcmcData, statePtr)
    allocate_cl_workspace(mcmcData, statePtr)  # M-063
    Step <- function(beta) {
      move <- moves[[sample.int(length(moves), 1L, prob = moveWeights)]]
      .DoMove(move, statePtr, tuning = mcmcTuning,
              beta = beta, transIdx = transIdx, mcmcData = mcmcData)
    }
    if (descending[run]) {
      if (verbose) {
        cli::cli_progress_step("Run {run}/{nRuns}: burn-in at beta = 1")
      }
      for (iter in seq_len(burnin)) Step(1)
    }
    visitOrder <- seq_len(nStones)
    if (descending[run]) visitOrder <- rev(visitOrder)
    runLogLiks <- matrix(NA_real_, nIter, nStones)
    for (visit in seq_len(nStones)) {
      stone <- visitOrder[visit]
      if (verbose) {
        cli::cli_progress_step(
          "Run {run}/{nRuns}, stone {visit}/{nStones}: \\
           beta = [{round(betas[stone], 4)}, {round(betas[stone + 1L], 4)}]"
        )
      }
      for (iter in seq_len(warmup)) Step(betas[stone])
      for (iter in seq_len(nIter)) {
        Step(betas[stone])
        runLogLiks[iter, stone] <- get_state_log_lik(statePtr)
      }
    }
    runLogLiks
  })

  result <- .SteppingStoneEstimate(logLiks, betas, logZ0, descending)
  if (verbose) {
    cli::cli_alert_success(
      "Log marginal likelihood: {round(result$log_marginal, 2)} \\
       (SE: {round(result$se, 2)})"
    )
  }

  # Return:
  c(result, list(betas = betas))
}


# joint2d = FALSE: stepping-stone doesn't adapt rho, so joint moves would
# always run with rho = 0 (redundant with individual scale moves).
.SteppingStoneMoves <- function(nEdge, nTrans, hasNeo, mcmc, model,
                                fixTopology, rateNeoLive) {
  moves <- .BuildMoves(nEdge, nTrans, hasNeo, mcmc,
                       fixTopology = fixTopology,
                       kPrimePrior = model$kPrimePrior %||% "geometric",
                       qHeterogeneity = isTRUE(model$qHeterogeneity),
                       joint2d = FALSE,
                       likelihoodMode = model$likelihoodMode %||% "sampled_k",
                       rateNeoLive = rateNeoLive)
  # Return:
  .WithExtensionMoves(moves, model)
}


# Run 1 starts from `tree`; later runs from an overdispersed state, as in
# RunMkPrime(), so that the spread of the runs, and with it the standard
# error, includes any transient that a shared start would hide (#382).
.SteppingStoneStarts <- function(tree, nRuns, fixTopology, mkd, model) {
  lapply(seq_len(nRuns), function(run) {
    if (run == 1L) {
      # Return:
      return(.InitState(tree, mkd, model))
    }
    start <- if (fixTopology) {
      tree$edge.length <- tree$edge.length *
        exp(stats::rnorm(length(tree$edge.length), sd = 0.1))
      tree
    } else {
      .PerturbStart(tree)
    }
    state <- .InitState(start, mkd, model)
    if (!is.null(state$p)) {
      state$p <- stats::runif(1L, 0.2, 0.8)
      state$log_prior <- LogPrior(state, model, mkd)
      state$log_post <- state$log_lik + state$log_prior
    }
    # Return:
    state
  })
}


.CheckWholeNumber <- function(value, name, minimum = 1L) {
  if (!(is.numeric(value) && length(value) == 1L && is.finite(value) &&
        value == round(value) && value >= minimum)) {
    cli::cli_abort(
      "{.arg {name}} must be a whole number no less than {minimum}, not
       {.val {value}}."
    )
  }
  # Return:
  as.integer(value)
}


# `logLiks` holds one draws x stones matrix per run. The estimate is the mean
# of the runs' own estimates, which are independent where a run's stones are
# not, so its standard error comes from their spread (#382).
.SteppingStoneEstimate <- function(logLiks, betas, logZ0,
                                   descending = seq_along(logLiks) %% 2L == 1L) {
  nStones <- length(betas) - 1L
  runRatios <- matrix(vapply(logLiks, .StoneLogRatios, numeric(nStones),
                             betas), nStones)
  runLogMarginal <- colSums(runRatios) + logZ0
  logRatios <- rowMeans(runRatios)
  degenerate <- which(rowSums(is.na(runRatios)) > 0L)
  if (length(degenerate) > 0L) {
    cli::cli_warn(c(
      "Log marginal likelihood is undefined: {length(degenerate)} stone{?s}
       had no finite log-likelihood, or an infinite one.",
      "i" = "{cli::qty(length(degenerate))}Stone{?s} {degenerate};
             check the model and starting values."
    ))
    logMarginal <- NA_real_
    se <- NA_real_
  } else {
    logMarginal <- mean(runLogMarginal)
    se <- .SteppingStoneSe(runLogMarginal, descending)
  }
  # Return:
  list(log_marginal = logMarginal, se = se, run_log_marginal = runLogMarginal,
       log_ratios = logRatios)
}


# Lag biases the two directions oppositely and does not average out over runs,
# so half the gap between their means bounds the standard error below (#576).
# That floor exceeds the runs' own standard error by chance in a third or more
# of unbiased estimates, so the warning waits for a gap that a t test on the
# scatter within directions finds significant.
.SteppingStoneSe <- function(runLogMarginal, descending) {
  nRuns <- length(runLogMarginal)
  if (nRuns < 2L) {
    # Return:
    return(NA_real_)
  }
  se <- stats::sd(runLogMarginal) / sqrt(nRuns)
  if (length(unique(descending)) < 2L) {
    # Return:
    return(se)
  }
  byDirection <- split(runLogMarginal, descending)
  gap <- abs(diff(vapply(byDirection, mean, 0)))[[1]]
  df <- nRuns - 2L
  if (df > 0L) {
    withinSS <- sum((runLogMarginal - stats::ave(runLogMarginal, descending))^2)
    gapSe <- sqrt(withinSS / df * sum(1 / lengths(byDirection)))
    if (gap > stats::qt(0.975, df) * gapSe) {
      cli::cli_warn(c(
        "Stones are too short to equilibrate: descending and ascending runs
         differ by {signif(gap, 3)} log units.",
        "i" = "{.field se} is at least half that gap. Raise {.arg nIter} to
               reduce it; raising {.arg nRuns} will not."
      ))
    }
  }
  # Return:
  max(se, gap / 2)
}


# Stepping-stone log ratios, one per stone, from a draws x stones matrix of
# log-likelihoods sampled at betas[-length(betas)]. NA marks a stone with no
# finite draw or one at +Inf / NaN, whose ratio is undefined.
.StoneLogRatios <- function(logLiks, betas) {
  deltaBeta <- diff(betas)
  vapply(seq_along(deltaBeta), function(stone) {
    ll <- logLiks[, stone]
    if (anyNA(ll) || any(ll == Inf) || !any(is.finite(ll))) {
      # Return:
      return(NA_real_)
    }
    shifted <- deltaBeta[stone] * ll
    maxShifted <- max(shifted)
    # Return:
    maxShifted + log(mean(exp(shifted - maxShifted)))
  }, numeric(1))
}


# sampled_k gives k'_i < kObs_i zero likelihood and no move proposes it, so
# the beta = 0 stone samples the prior restricted to k' >= kObs and the stones
# multiply to Z1 / Z0 (#267), with
#   Z0 = E_prior[prod_i P(k'_i >= kObs_i | hyperparameters)],
# each prior taken on its support capped at K (#377, #392). marginal_k carries
# that mass in its per-character sum, so Z0 = 1 there.
.LogZ0 <- function(model, mkd) {
  model <- .ResolvePriorDefaults(model)
  if (identical(model$likelihoodMode, "marginal_k")) {
    # Return:
    return(0)
  }
  kObs <- mkd$kObs[mkd$type == "transformational"]
  kObs <- kObs[kObs > 2L]
  if (length(kObs) == 0L) {
    # Return:
    return(0)
  }
  counts <- table(kObs)
  ko <- as.integer(names(counts))
  counts <- as.vector(counts)
  K <- as.integer(model$kprimeTruncK %||% 200L)

  if (identical(model$kPrimePrior, "logseries")) {
    # Return:
    return(sum(counts * vapply(ko, .LogseriesLogTail, 0,
                               model$kprimeLogseriesC, K)))
  }
  if (identical(model$kPrimePrior, "beta_geometric")) {
    # Return:
    return(.LogZ0BetaGeometric(ko, counts, K))
  }
  LogTail <- switch(
    model$kPrimePrior,
    geometric = {
      function(k, p, log1mP) {
        (k - 2) * log1mP + .Log1mExp((K - k + 1) * log1mP) -
          .Log1mExp((K - 1) * log1mP)
      }
    },
    empirical_geometric = {
      emp <- model$empiricalNObs
      # P(k' >= k | p) on [2, K]: the mass above k over the whole.
      function(k, p, log1mP) {
        vapply(p, function(pj) {
          logZ <- .LogEmpGeomCapped(emp, pj, K)$logZ
          logZ[k] - logZ[2]
        }, 0)
      }
    },
    cli::cli_abort("Unknown {.field kPrimePrior} {.val {model$kPrimePrior}}.")
  )

  a <- model$kprimeHyperA
  b <- model$kprimeHyperB
  # Integrate over x = logit(p); p^a (1-p)^b folds in the Jacobian p (1-p).
  LogF <- function(x) {
    p <- stats::plogis(x)
    log1mP <- stats::plogis(-x, log.p = TRUE)
    lf <- a * stats::plogis(x, log.p = TRUE) + b * log1mP - lbeta(a, b)
    for (j in seq_along(ko)) {
      lf <- lf + counts[j] * LogTail(ko[j], p, log1mP)
    }
    # Out at |x| ~ 700, p rounds to 0 or 1 and the tail is 0/0.
    lf[is.nan(lf)] <- -Inf
    # Return:
    lf
  }
  grid <- seq(-40, 40, by = 0.5)
  xMax <- grid[which.max(LogF(grid))]
  xMax <- stats::optimize(LogF, xMax + c(-0.5, 0.5), maximum = TRUE)$maximum
  fMax <- LogF(xMax)
  Integrand <- function(x) exp(LogF(x) - fMax)
  mass <- stats::integrate(Integrand, -Inf, xMax, rel.tol = 1e-10)$value +
    stats::integrate(Integrand, xMax, Inf, rel.tol = 1e-10)$value
  # Return:
  fMax + log(mass)
}


# Z0 under beta_geometric, whose alpha and beta carry Exp(1) priors. On
# [2, K], with u = k' - 2,
#   P(k' >= c) = (S(c - 2) - S(K - 1)) / (1 - S(K - 1)),
#   S(m) = P(u >= m) = prod_{j < m} (beta + j) / (alpha + beta + j),
# each difference taken from the logs of the factors it spans, so neither
# cancels. Integrated over x = log(alpha), y = log(beta).
.LogZ0BetaGeometric <- function(ko, counts, K) {
  j <- seq.int(0L, K - 2L)
  LogF <- function(x, y) {
    vapply(x, function(xi) {
      alpha <- exp(xi)
      beta <- exp(y)
      r <- alpha / (alpha + beta + j)
      logFactor <- ifelse(r < 0.5, log1p(-r), log((beta + j) / (alpha + beta + j)))
      head <- c(0, cumsum(logFactor))
      tail <- rev(cumsum(rev(logFactor)))
      logTail <- head[ko - 1L] + .Log1mExp(tail[ko - 1L]) - .Log1mExp(tail[1])
      lf <- xi + y - alpha - beta + sum(counts * logTail)
      # Return:
      if (is.na(lf)) -Inf else lf
    }, 0)
  }
  mode <- stats::optim(c(0, 0), function(v) -LogF(v[1], v[2]))$par
  fMax <- LogF(mode[1], mode[2])
  Mass <- function(f, at) {
    stats::integrate(f, -Inf, at, rel.tol = 1e-8)$value +
      stats::integrate(f, at, Inf, rel.tol = 1e-8)$value
  }
  Inner <- function(y) {
    vapply(y, function(yi) Mass(function(x) exp(LogF(x, yi) - fMax), mode[1]),
           0)
  }
  # Return:
  fMax + log(Mass(Inner, mode[2]))
}


# log P(k' >= ko; logseriesC) under the logseries prior on 2 <= k' <= K: a sum
# of positive terms over [ko, K].
.LogseriesLogTail <- function(ko, logseriesC, K) {
  kk <- seq.int(ko, K)
  logTerms <- kk * log(logseriesC) - log(kk)
  mx <- max(logTerms)
  # Return:
  mx + log(sum(exp(logTerms - mx))) - .LogseriesLogNorm(logseriesC, K)
}
