# Convergence monitoring for MkPrime MCMC
#
# Phase 5: ESS, R-hat (rank-normalized), convergence diagnostics.
# Replaced coda-based PSRF with native rank-normalized R-hat
# (Vehtari et al. 2021) and native ESS (Geyer 1992).

# Reductions that report "nothing to assess" rather than a passing value.
#
# `max(x, na.rm = TRUE)` on an all-NA vector returns `-Inf`, and `min()`
# returns `Inf`. Both satisfy any `maxRhat <= threshold` / `minEss >= threshold`
# stopping rule, so an unassessable window reads as a converged one. That is
# the worst possible direction for the error: R-hat and ESS are `NA` precisely
# when a chain is constant over the window, which is the signature of a stuck
# sampler, so the bug turns the worst mixing outcome into a green light exactly
# where the user is trusting the automatic stopping rule instead of the traces.
#
# With `dropNA = FALSE`, a single NA also gives NA: a stopping-rule column that
# cannot be assessed blocks the verdict rather than leaving the gate.
.MaxOrNA <- function(x, dropNA = TRUE) {
  if (all(is.na(x)) || (!dropNA && anyNA(x))) NA_real_ else max(x, na.rm = TRUE)
}

.MinOrNA <- function(x, dropNA = TRUE) {
  if (all(is.na(x)) || (!dropNA && anyNA(x))) NA_real_ else min(x, na.rm = TRUE)
}

#' Compute convergence diagnostics for an MkPosterior
#'
#' Calculates effective sample size (ESS) per parameter and, when
#' `nRuns >= 2`, the rank-normalized split-chain R-hat
#' (Vehtari et al. 2021) across runs.  R-hat supersedes the classical
#' PSRF (Gelman-Rubin): it is robust to skewed and multimodal
#' posteriors, and also checks tail convergence.
#'
#' Optionally computes topology ESS using the Robinson-Foulds distance
#' via **TreeDist**.
#'
#' @param posterior An `MkPosterior` object.
#' @param trees Logical. If `TRUE` and **TreeDist** is installed, compute
#'   topology ESS (median pseudo-ESS) from the sampled trees.
#'   Defaults to `FALSE`.
#'   Each run is subsampled to at most 1,000 trees.
#' @param frechetESS Logical. If `TRUE`, also compute the Frechet
#'   correlation ESS (Magee et al. 2021).  This requires the full
#'   n x n pairwise distance matrix rather than the partial cross-distance
#'   matrix used for median pseudo-ESS, so is substantially slower.
#'   Implies `trees = TRUE`.
#' @return An object of class `MkpDiagnostics`, a list with components:
#'   - `ess`: Named numeric vector of ESS per parameter (including kPrime).
#'   - `minEss`: Scalar minimum ESS across **scalar** parameters.
#'     Individual kPrime values are discrete nuisance parameters that are
#'     marginalized over, so they are excluded from the summary minimum
#'     to avoid blocking convergence (see M-098), as are parameters no move
#'     updates. `NA` if any other parameter is constant.
#'   - `rhat`: Named numeric vector of R-hat values per parameter
#'     (only if `nRuns >= 2`; `NULL` otherwise).
#'   - `maxRhat`: Scalar maximum R-hat across scalar parameters (or `NA`
#'     if single run). kPrime excluded for the same reason as `minEss`.
#'   - `treeEss`: Named numeric vector with `frechetCorrelationESS` and
#'     `medianPseudoESS` (or `NULL` if not computed).
#'     `frechetCorrelationESS` is `NA` unless `frechetESS = TRUE`; both are
#'     `NA` if any run sampled a single topology.
#' @family diagnostics and model comparison
#' @export
ConvergenceDiagnostics <- function(posterior, trees = FALSE,
                                   frechetESS = FALSE) {
  if (!inherits(posterior, "MkPosterior")) {
    cli::cli_abort("{.arg posterior} must be an {.cls MkPosterior} object.")
  }

  pb <- .PostBurninData(posterior)
  keyCols <- .KeyParamCols(pb$samples)
  nRuns <- posterior$nRuns %||% 1L

  # --- ESS (combined samples) ---
  ess <- .ComputeEss(pb$samples[, keyCols, drop = FALSE])

  # kPrime and log_likelihood are nuisance columns -- exclude from summary
  # min/max (M-098). Individual kPrime ESS/R-hat remain in the output for
  # display.
  isConvParam <- .ConvergenceTier(names(ess), posterior$mcmc$fixedCols) ==
    "gate"

  # --- R-hat across runs ---
  rhat <- NULL
  maxRhat <- NA_real_

  if (nRuns >= 2L && !is.null(posterior$per_run)) {
    rhat <- .ComputeRhat(pb$per_run, keyCols)
    maxRhat <- .MaxOrNA(rhat[isConvParam[names(rhat) %in% names(ess)]],
                        dropNA = FALSE)
  }

  # --- Tree ESS ---
  if (isTRUE(frechetESS)) trees <- TRUE
  treeEss <- .ComputeTreeEss(pb, trees, frechet = isTRUE(frechetESS))

  # As in the stopping rule, a gate column that cannot be assessed blocks the
  # verdict rather than leaving it.
  minEss <- .MinOrNA(ess[isConvParam], dropNA = FALSE)

  # A constant column is the signature of a stuck chain. Saying so is worth
  # more than an NA, which is easy to read as "diagnostic unavailable" rather
  # than "the sampler did not move".
  if (is.na(minEss)) {
    stuck <- names(ess)[isConvParam & !is.finite(ess)]
    cli::cli_warn(c(
      "Convergence cannot be assessed: {.field {stuck}} {?has/have} no ESS
       over the retained samples.",
      i = "This is the signature of a stuck chain, not of convergence."
    ))
  }

  structure(
    list(
      ess = ess,
      minEss = minEss,
      rhat = rhat,
      maxRhat = maxRhat,
      treeEss = treeEss,
      nRuns = nRuns,
      nSamples = nrow(pb$samples),
      burnin = posterior$burnin %||% 0L
    ),
    class = "MkpDiagnostics"
  )
}


#' Print convergence diagnostics
#'
#' Displays a colour-coded table of ESS and R-hat values for each parameter.
#' ESS < 100 is shown in red, 100--199 in yellow, and \eqn{\ge}{>=} 200 in
#' plain text. Individual k' parameters are summarised as a single
#' min--median--max row.
#'
#' @param x An `MkpDiagnostics` object from [ConvergenceDiagnostics()].
#' @param ... Ignored.
#' @return `x` invisibly.
#' @export
print.MkpDiagnostics <- function(x, ...) {
  hasRhat <- !is.null(x$rhat)

  nms <- names(x$ess)
  tier <- .ConvergenceTier(nms)
  scalarNms <- nms[tier == "gate"]
  # log_likelihood is redundant with log_posterior, so only kPrime nuisance
  # columns get a summary row
  kPrimeNms <- nms[tier == "nuisance" & grepl("^kPrime_", nms)]

  cli::cli_rule(
    left = sprintf(
      "Convergence diagnostics  (%d run%s, %d samples)",
      x$nRuns, if (x$nRuns == 1L) "" else "s", x$nSamples
    )
  )

  # Column header
  if (hasRhat) {
    cat(sprintf("  %-20s  %6s  %7s\n", "Parameter", "ESS", "Rhat"))
  } else {
    cat(sprintf("  %-20s  %6s\n", "Parameter", "ESS"))
  }
  cat(sprintf("  %s\n", strrep("-", if (hasRhat) 38L else 28L)))

  # Scalar parameter rows
  for (nm in scalarNms) {
    essStr <- .FmtEss(x$ess[nm])
    if (hasRhat && nm %in% names(x$rhat)) {
      cat(sprintf("  %-20s  %s  %s\n", nm, essStr, .FmtRhat(x$rhat[nm])))
    } else {
      cat(sprintf("  %-20s  %s\n", nm, essStr))
    }
  }

  # kPrime summary row (min / median / max) -- compact numbers, no fixed width
  if (length(kPrimeNms) > 0L) {
    kpEss <- x$ess[kPrimeNms]
    essRange <- paste0(
      .ColorEss(.MinOrNA(kpEss)), " / ",
      .ColorEss(median(kpEss, na.rm = TRUE)), " / ",
      .ColorEss(.MaxOrNA(kpEss)),
      "  (min/med/max)"
    )
    label <- sprintf("kPrime (%d)", length(kPrimeNms))
    kpRhat <- if (hasRhat) x$rhat[intersect(kPrimeNms, names(x$rhat))]
    rhatMin <- if (length(kpRhat) > 0L) .MinOrNA(kpRhat) else NA_real_
    if (is.na(rhatMin)) {
      cat(sprintf("  %-20s  %s\n", label, essRange))
    } else {
      rhatRange <- sprintf("%.3f\u2013%.3f", rhatMin, .MaxOrNA(kpRhat))
      cat(sprintf("  %-20s  %s  Rhat %s\n", label, essRange, rhatRange))
    }
  }

  # Topology ESS row (always shown; NA when not computed)
  cat(sprintf("  %s\n", strrep("-", if (hasRhat) 38L else 28L)))
  if (!is.null(x$treeEss)) {
    frech <- x$treeEss[["frechetCorrelationESS"]]
    mdps  <- x$treeEss[["medianPseudoESS"]]
    cat(sprintf("  %-20s  %s\n", "topology (Frechet)",  .FmtEss(frech)))
    cat(sprintf("  %-20s  %s\n", "topology (med.pseudo)", .FmtEss(mdps)))
  } else {
    cat(sprintf("  %-20s  %s\n", "topology (Frechet)",   formatC("NA", width = 6)))
    cat(sprintf("  %-20s  %s\n", "topology (med.pseudo)", formatC("NA", width = 6)))
  }

  # Legend
  cat("\n")
  cat("  ESS: ",
      cli::col_green("\u2265 200"),
      "  ",
      cli::col_yellow("100\u2013199"),
      "  ",
      cli::col_red("< 100"),
      "\n", sep = "")
  if (hasRhat) {
    cat("  Rhat: \u2264 1.01 OK  ",
        cli::col_yellow("1.01\u20131.05"),
        "  ",
        cli::col_red("> 1.05"),
        "\n", sep = "")
  } else {
    cli::cli_alert_info(
      "Single run: R-hat not available. Use {.code nRuns >= 2} for convergence checking."
    )
  }

  invisible(x)
}


# Color an ESS value without fixed-width padding (used in range summaries)
.ColorEss <- function(ess) {
  if (is.na(ess) || !is.finite(ess)) return("NA")
  s <- as.character(round(ess))
  if (ess < 100) cli::col_red(s)
  else if (ess < 200) cli::col_yellow(s)
  else s
}


# Format ESS value with color coding
.FmtEss <- function(ess) {
  if (is.na(ess) || !is.finite(ess)) return(formatC("NA", width = 6))
  s <- formatC(round(ess), width = 6, format = "d")
  if (ess < 100) cli::col_red(s)
  else if (ess < 200) cli::col_yellow(s)
  else s
}


# Format R-hat value with color coding
# Thresholds: <= 1.01 OK, 1.01-1.05 caution, > 1.05 poor
# (Vehtari et al. 2021 recommend < 1.01 for reliable inference)
.FmtRhat <- function(rhat) {
  if (is.na(rhat) || !is.finite(rhat)) return(formatC("NA", width = 7))
  s <- formatC(rhat, width = 7, digits = 3, format = "f")
  if (rhat > 1.05) cli::col_red(s)
  else if (rhat > 1.01) cli::col_yellow(s)
  else s
}


#' Compute ESS for a matrix of samples
#' @keywords internal
.ComputeEss <- function(samples) {
  .EssMatrix(samples)
}


#' Compute R-hat across independent runs
#'
#' Computes rank-normalized split-chain R-hat (Vehtari et al. 2021)
#' for each parameter.  Each run provides one chain; the split-chain
#' procedure further splits each chain in half.
#'
#' @param perRun List of per-run objects, each with `$samples` matrix.
#' @param keyCols Integer vector of column indices.
#' @return Named numeric vector of R-hat values.
#' @keywords internal
.ComputeRhat <- function(perRun, keyCols) {
  nRuns <- length(perRun)
  paramNames <- colnames(perRun[[1]]$samples[, keyCols, drop = FALSE])
  nParams <- length(paramNames)

  # CONV-002: per-run sample matrices may differ in nrow (e.g. when runs are
  # truncated at different points by adaptive stopping). cbind() would either
  # recycle silently or warn "number of rows of result is not a multiple of
  # vector length"; either is incorrect. Tail-equalise: keep the last `nKeep`
  # rows of each run, where `nKeep = min(nrow over runs)`.
  nKeep <- min(vapply(perRun, function(r) nrow(r$samples), integer(1L)))

  rhat <- vapply(seq_len(nParams), function(j) {
    # Build nKeep x nRuns matrix for this parameter (tail-equalised).
    chainMat <- do.call(cbind, lapply(perRun, function(r) {
      v <- r$samples[, keyCols[j]]
      n <- length(v)
      if (n > nKeep) v[(n - nKeep + 1L):n] else v
    }))
    .Rhat(chainMat)
  }, numeric(1))

  names(rhat) <- paramNames
  rhat
}


# Two consecutive checkpoints must agree before a run stops. R-hat and ESS are
# noisy, and one favourable excursion across many checkpoints and many
# parameters is the optional-stopping bias this blunts.
.kConvergenceStreak <- 2L

#' Track consecutive checkpoints meeting the stopping criteria
#'
#' @param streak Integer counting the consecutive checkpoints met so far.
#' @param met Logical giving this checkpoint's verdict.
#' @param fresh Logical; `FALSE` marks a checkpoint that saw no new samples,
#'   which leaves the streak unchanged.
#' @return List with the updated `streak` and a logical `stop`.
#' @keywords internal
.ConvergenceStreak <- function(streak, met, fresh = TRUE) {
  if (!fresh) return(list(streak = streak, stop = FALSE))
  streak <- if (isTRUE(met)) streak + 1L else 0L
  # Return:
  list(streak = streak, stop = streak >= .kConvergenceStreak)
}

# A criterion is judged only at convergence checks, so a job that sets one but
# makes no checks would never stop for it.
.RequireChecks <- function(mcmc) {
  criteria <- c("minEss", "maxRhat", "minTreeEss")
  set <- criteria[!vapply(criteria, function(x) is.null(mcmc[[x]]),
                          logical(1))]
  if (length(set) && !isTRUE(mcmc$checkEvery > 0)) {
    cli::cli_abort(c(
      "{.arg {set}} cannot stop the job, as {.arg checkEvery} allows no \\
       convergence checks.",
      "i" = "Set {.arg checkEvery} to a positive integer, or {.arg {set}} \\
             to {.code NULL}."
    ))
  }
  invisible()
}


# Iterations the runs' logs reach, summed over runs. Rows would undercount
# once a worker adapts its thin, which the parent does not see (#506).
.LogIterations <- function(perRunSamples) {
  # Return:
  sum(vapply(perRunSamples, function(s) {
    as.numeric(rownames(s)[nrow(s)])
  }, numeric(1)))
}

# The criteria a convergence streak was earned under.
.StreakCriteria <- function(mcmc) {
  lapply(c(minEss = "minEss", maxRhat = "maxRhat", minTreeEss = "minTreeEss"),
         function(criterion) as.numeric(mcmc[[criterion]]))
}

# The streak a resumed run carries on: one earned under other criteria, or
# under unrecorded ones, does not count towards the new (#506).
.ResumedStreak <- function(r, mcmc) {
  if (!identical(r$streak_criteria, .StreakCriteria(mcmc))) return(0L)
  # Return:
  r$convStreak %||% 0L
}


#' Fingerprint of an unrooted topology
#'
#' @param tree A `phylo` object.
#' @return Character scalar, identical for two trees exactly when they share
#' an unrooted topology, whatever their rooting or tip order.
#' @keywords internal
.TopologyFingerprint <- function(tree) {
  tree <- TreeTools::RenumberTips(tree, sort(tree[["tip.label"]]))
  splits <- TreeTools::PolarizeSplits(TreeTools::as.Splits(tree), 1L)
  # Return:
  paste(sort(as.character(splits)), collapse = ";")
}


#' Record whether a parallel worker's run meets `minTreeEss`
#'
#' Trees are not in the logs, so a parallel parent cannot judge `minTreeEss`
#' itself. Each worker writes its run's tree verdict at every check, and the
#' parent stops on convergence only once [.TreeVerdictsMet()] holds for
#' every run.
#'
#' @param verdictFile Path to write, or `NULL` to do nothing.
#' @param diagCheck A [.CheckConvergence()] result for one run.
#' @param mcmc The `MkPrimeMCMC` settings.
#' @param iter Integer iteration of the check.
#' @return `NULL`, invisibly.
#' @keywords internal
.WriteTreeVerdict <- function(verdictFile, diagCheck, mcmc, iter) {
  if (is.null(verdictFile)) return(invisible())
  stuck <- identical(diagCheck$treeEssStatus, "stuck")
  verdict <- list(
    iter = iter,
    treeEss = diagCheck$treeEss,
    met = is.null(mcmc$minTreeEss) ||
      identical(diagCheck$treeEssStatus, "agree") ||
      isTRUE(diagCheck$treeEss >= mcmc$minTreeEss),
    stuck = stuck,
    topology = if (stuck) diagCheck$treeTopology else NA_character_
  )
  # The parent may read at any moment, so it must never see a partial file.
  tmp <- paste0(verdictFile, ".tmp")
  saveRDS(verdict, tmp)
  if (!suppressWarnings(file.rename(tmp, verdictFile))) {
    # A stale verdict could read as met, so none is better.
    unlink(c(tmp, verdictFile))
  }
  invisible()
}


# Do serial runs meet `minTreeEss` together? The cross-run phase of
# .RunSerialRuns() judges its scalars on the logs, which hold no trees. TRUE
# where `minTreeEss` is unset, every run's tree ESS meets it, or the runs have
# settled on one shared topology.
.CrossRunTreesMet <- function(runs, mcmc, isStreaming = TRUE) {
  if (is.null(mcmc$minTreeEss)) return(TRUE)
  tree <- .ComputeTreeEssInLoop(runs, .FineTreesPerRun(mcmc$minTreeEss),
                                isStreaming)
  # Return:
  identical(tree[["status"]], "agree") ||
    isTRUE(tree[["ess"]] >= mcmc$minTreeEss)
}


#' Which parallel runs have met `minTreeEss`?
#'
#' @param verdictFiles Paths written by [.WriteTreeVerdict()].
#' @return Logical, one per file; `FALSE` where no verdict is readable yet.
#' @keywords internal
.ReadTreeVerdicts <- function(verdictFiles) {
  .TreeVerdictsMet(.ReadVerdictFiles(verdictFiles))
}

#' @describeIn dot-ReadTreeVerdicts Each verdict, or `NULL` where none is
#'   readable.
#' @keywords internal
.ReadVerdictFiles <- function(verdictFiles) {
  lapply(verdictFiles, function(f) {
    if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL)
  })
}

#' @describeIn dot-ReadTreeVerdicts Judge verdicts already read.
#' @param verdicts List of verdicts written by [.WriteTreeVerdict()], `NULL`
#'   where none is readable.
#' @details A run stuck on one topology cannot meet `minTreeEss` alone, but
#' two or more runs that started apart and settled on the same topology agree,
#' so tree ESS does not apply to any of them (#195).
#' @keywords internal
.TreeVerdictsMet <- function(verdicts) {
  met <- vapply(verdicts, function(v) isTRUE(v$met), logical(1L))
  # Return:
  met | .TreeVerdictsAgree(verdicts)
}

#' @describeIn dot-ReadTreeVerdicts Have all runs settled on one topology?
#' @keywords internal
.TreeVerdictsAgree <- function(verdicts) {
  keys <- vapply(verdicts, function(v) {
    if (isTRUE(v$stuck)) v$topology %||% NA_character_ else NA_character_
  }, character(1L))
  # Return:
  length(keys) > 1L && !anyNA(keys) && length(unique(keys)) == 1L
}


#' Compare serial runs that stopped on a single topology
#'
#' A serial run that meets every criterion except tree ESS, because it has
#' sampled one topology, stops as `"single_topology"`. Once every run has
#' done so on the same topology, the runs agree and have converged; otherwise
#' they have not, and a warning says why.
#'
#' @param runs List of finished run states.
#' @param mcmc The `MkPrimeMCMC` settings.
#' @param isStreaming Logical; `TRUE` where trees are held as a flat list.
#' @return List with `runs`, each marked `"converged"` where the runs agree,
#' and the job's `stopReason`; `NULL` where no run stopped on one topology.
#' @keywords internal
.SingleTopologyStop <- function(runs, mcmc, isStreaming = TRUE) {
  reasons <- vapply(runs, function(r) r$stop_reason %||% "max_iter",
                    character(1L))
  single <- reasons == "single_topology"
  if (!any(single)) return(list(runs = runs, stopReason = NULL))
  agree <- length(runs) > 1L && length(runs) == mcmc$nRuns && all(single) &&
    identical(.ComputeTreeEssInLoop(
      runs, .FineTreesPerRun(mcmc$minTreeEss), isStreaming
    )[["status"]], "agree")
  if (!agree) {
    cli::cli_warn(if (mcmc$nRuns == 1L) {
      c("The run has sampled a single topology, so {.arg minTreeEss} \\
         cannot be met.",
        "i" = "Use {.arg nRuns} >= 2 to compare runs that start apart, or \\
               drop {.arg minTreeEss} if the posterior is concentrated on \\
               one topology.")
    } else {
      c("{.arg minTreeEss} is not met: the runs have not all settled on one \\
         shared topology.",
        "i" = "{sum(single)} of {mcmc$nRuns} runs sampled a single topology; \\
               a run stuck where the others are not has not mixed.")
    })
    return(list(runs = runs,
                stopReason = .WorkersStopReason(reasons, mcmc$nRuns)))
  }
  # Return:
  list(
    runs = lapply(runs, function(r) {
      r$stop_reason <- "converged"
      r
    }),
    stopReason = "converged"
  )
}


#' Stop reason of a parallel job whose workers all stopped on their own
#'
#' The job converged only if every requested run returned and converged.
#' Otherwise the first of `"cancelled"`, `"max_time"`, `"too_short"`,
#' `"single_topology"` that a run reports explains why the job stopped short,
#' and `"max_iter"` is the default.
#'
#' @param runReasons Character `stop_reason` of each returned run.
#' @param nRuns Integer number of runs requested.
#' @return Character scalar.
#' @keywords internal
.WorkersStopReason <- function(runReasons, nRuns) {
  if (length(runReasons) == nRuns && all(runReasons == "converged")) {
    return("converged")
  }
  for (reason in c("cancelled", "max_time", "too_short", "single_topology")) {
    if (reason %in% runReasons) return(reason)
  }
  # Return:
  "max_iter"
}


#' Has a job already converged on what is now asked of it?
#'
#' Runs that a parallel job stops on convergence are recorded as
#' `"cancelled"`, so only the job can say that they converged.
#'
#' @param stopReason Character giving the job's stop reason.
#' @param runs List of the runs that the job returned.
#' @param verdict List that `.JobVerdict()` returned when the job was saved.
#' @param mcmc The `MkPrimeMCMC` settings in force.
#' @return `.JobVerdict()` returns the criteria and `nIter` under which the job
#' converged, or `NULL` if it did not or if any run is missing.
#' `.JobStillConverged()` returns `FALSE` if there is no such verdict, if a
#' criterion is new or stricter, if none is left, or if `nIter` is higher.
#' @keywords internal
.JobVerdict <- function(stopReason, runs, mcmc) {
  if (!identical(stopReason, "converged") || length(runs) < mcmc$nRuns) {
    return(NULL)
  }
  # Return:
  c(.StreakCriteria(mcmc), list(nIter = mcmc$nIter))
}

#' @rdname dot-JobVerdict
#' @keywords internal
.JobStillConverged <- function(verdict, mcmc) {
  now <- .StreakCriteria(mcmc)
  if (is.null(verdict) || !any(lengths(now))) return(FALSE)
  Met <- function(criterion, NoStricter) {
    !length(now[[criterion]]) ||
      isTRUE(NoStricter(now[[criterion]], verdict[[criterion]]))
  }
  # Return:
  Met("minEss", `<=`) && Met("maxRhat", `>=`) && Met("minTreeEss", `<=`) &&
    mcmc$nIter <= verdict$nIter
}


#' Does a run that stopped as converged still meet the stopping criteria?
#'
#' A resume may raise `minEss` or `minTreeEss`, or drop both to run to
#' `nIter`. A run whose state does not record the criteria it converged under
#' is run on, to check them afresh.
#'
#' @param r A run state.
#' @param mcmc The `MkPrimeMCMC` settings now in force.
#' @return Logical.
#' @keywords internal
.StillConverged <- function(r, mcmc) {
  was <- r$conv_criteria
  if (!identical(r$stop_reason, "converged") || is.null(was)) return(FALSE)
  now <- list(mcmc$minEss, mcmc$minTreeEss)
  before <- list(was$minEss, was$minTreeEss)
  Met <- function(target, met) is.null(target) || isTRUE(target <= met)
  # Return:
  !all(vapply(now, is.null, logical(1))) && all(mapply(Met, now, before))
}


#' Samples the convergence window of a run being carried on should hold
#'
#' A run carried on from memory keeps its window. One resumed from a
#' checkpoint, which omits the window, takes the last `size` rows of its log,
#' which a resume has already rewound to the checkpoint. Without them,
#' `minEss` would be earned again from post-resume samples alone.
#'
#' @param r A run state.
#' @param logFile Path to the run's log, or `NULL`.
#' @param paramNames Character vector naming the window's columns.
#' @param size Integer rows the window holds.
#' @return A matrix of up to `size` rows, oldest first, or `NULL`.
#' @keywords internal
.PriorWindowRows <- function(r, logFile, paramNames, size) {
  if (!is.null(r$conv_window)) {
    rows <- .ConvWindowRows(r, minRows = 1L)
  } else if (isTRUE(r$saved_idx > 0L) && !is.null(logFile) &&
             file.exists(logFile)) {
    rows <- tryCatch(ReadMkLog(logFile), error = function(e) NULL)
    if (!identical(colnames(rows), paramNames)) return(NULL)
  } else {
    return(NULL)
  }
  n <- NROW(rows)
  if (n == 0L) return(NULL)
  # Return:
  rows[seq.int(to = n, length.out = min(n, size)), , drop = FALSE]
}


#' Fill an empty convergence window with earlier samples
#'
#' @param r A run state holding an empty `conv_window`.
#' @param rows Matrix of samples, oldest first, no longer than the window;
#'   or `NULL`.
#' @return `r`, with `rows` at the head of its window.
#' @keywords internal
.SeedConvWindow <- function(r, rows) {
  n <- NROW(rows)
  if (n == 0L) return(r)
  r$conv_window[seq_len(n), ] <- rows
  r$conv_head   <- n
  r$conv_filled <- n == nrow(r$conv_window)
  r
}


#' Identify key parameter columns (exclude branch lengths)
#' @keywords internal
.KeyParamCols <- function(samples) {
  .ReportCols(colnames(samples))
}


#' Identify scalar parameter columns for plotting (exclude kPrime_ and br_)
#' @keywords internal
.PlotParamCols <- function(samples) {
  .GateCols(colnames(samples))
}


#' Print a per-parameter ESS/R-hat progress table during MCMC
#'
#' Called at each convergence-check interval to show a table of per-parameter
#' ESS and R-hat (when available). Mirrors the format of
#' [print.MkpDiagnostics()].
#'
#' On dynamic terminals, consecutive tables overwrite each other using ANSI
#' cursor-up codes. Pass `prevLines` (the return value of the previous call)
#' to enable overwriting.
#'
#' @param diagCheck Return value of `.CheckConvergence()`.
#' @param nRuns Number of independent runs.
#' @param iter Current iteration number.
#' @param nSamples Total saved samples across all runs.
#' @param prevLines Number of lines printed by the previous call (0 on first
#'   call). Used to overwrite the old table on dynamic terminals.
#' @return Number of lines printed (invisibly), for passing as `prevLines`
#'   to the next call.
#' @keywords internal
.PrintProgressTable <- function(diagCheck, nRuns, iter, nSamples,
                                prevLines = 0L) {
  ess  <- diagCheck$ess
  rhat <- diagCheck$rhat
  hasRhat <- !is.null(rhat)

  nms  <- names(ess)
  tier <- .ConvergenceTier(nms)
  scalarNms <- nms[tier == "gate"]
  kPrimeNms <- nms[tier == "nuisance" & grepl("^kPrime_", nms)]

  # Build all output as a character vector (one element per line)
  out <- character()
  out <- c(out, cli::rule(left = sprintf(
    "Progress diagnostics  (iter %d | %d run%s | %d samples)",
    iter, nRuns, if (nRuns == 1L) "" else "s", nSamples
  )))

  if (hasRhat) {
    out <- c(out, sprintf("  %-20s  %6s  %7s", "Parameter", "ESS", "Rhat"))
  } else {
    out <- c(out, sprintf("  %-20s  %6s", "Parameter", "ESS"))
  }
  out <- c(out, sprintf("  %s", strrep("-", if (hasRhat) 38L else 28L)))

  for (nm in scalarNms) {
    essStr <- .FmtEss(ess[[nm]])
    if (hasRhat && nm %in% names(rhat)) {
      out <- c(out, sprintf("  %-20s  %s  %s", nm, essStr,
                            .FmtRhat(rhat[[nm]])))
    } else {
      out <- c(out, sprintf("  %-20s  %s", nm, essStr))
    }
  }

  # kPrime summary row (min / median / max)
  if (length(kPrimeNms) > 0L) {
    kpEss    <- ess[kPrimeNms]
    kpFinite <- kpEss[is.finite(kpEss)]
    if (length(kpFinite) > 0L) {
      kpMin <- min(kpFinite)
      kpMed <- stats::median(kpFinite)
      kpMax <- max(kpFinite)
    } else {
      kpMin <- kpMed <- kpMax <- NA_real_
    }
    essRange <- paste0(
      .ColorEss(kpMin), " / ", .ColorEss(kpMed), " / ", .ColorEss(kpMax),
      "  (min/med/max)"
    )
    label <- sprintf("kPrime (%d)", length(kPrimeNms))
    if (hasRhat && any(kPrimeNms %in% names(rhat))) {
      kpRhat    <- rhat[kPrimeNms[kPrimeNms %in% names(rhat)]]
      kpRhatFin <- kpRhat[is.finite(kpRhat)]
      if (length(kpRhatFin) > 0L) {
        rhatRange <- sprintf("%.3f\u2013%.3f", min(kpRhatFin), max(kpRhatFin))
        out <- c(out, sprintf("  %-20s  %s  Rhat %s", label, essRange,
                              rhatRange))
      } else {
        out <- c(out, sprintf("  %-20s  %s", label, essRange))
      }
    } else {
      out <- c(out, sprintf("  %-20s  %s", label, essRange))
    }
  }

  # Tree ESS row (when available from adaptive convergence check)
  treeEss  <- diagCheck$treeEss %||% NA_real_
  treePrec <- diagCheck$treeEssPrecision %||% "skip"
  if (!is.na(treeEss) && is.finite(treeEss)) {
    precLabel <- switch(treePrec,
      coarse = cli::col_silver(" (coarse)"),
      fine   = "",
      ""
    )
    out <- c(out, sprintf("  %-20s  %s%s", "topology (pseudo)",
                          .FmtEss(treeEss), precLabel))
  } else if (treePrec == "skip" && !is.null(diagCheck$treeEss)) {
    out <- c(out, sprintf("  %-20s  %s", "topology (pseudo)",
                          cli::col_silver(formatC("skip", width = 6))))
  }

  out <- c(out, "", paste0(
    "  ESS: ",
    cli::col_green("\u2265 200"), "  ",
    cli::col_yellow("100\u2013199"), "  ",
    cli::col_red("< 100")
  ))
  if (hasRhat) {
    out <- c(out, paste0(
      "  Rhat: \u2264 1.01 OK  ",
      cli::col_yellow("1.01\u20131.05"), "  ",
      cli::col_red("> 1.05")
    ))
  }

  nLines <- length(out)

  # On dynamic terminals, erase the previous table before printing the new one
  if (prevLines > 0L && cli::is_dynamic_tty()) {
    cat(sprintf("\x1b[%dA\x1b[0J", prevLines))
  }
  cat(paste(out, collapse = "\n"), "\n", sep = "")
  invisible(nLines)
}


#' Build the full ticker page sequence for the progress bar
#'
#' Returns a character vector of page content strings (without the
#' `logP:` prefix, which the caller prepends).  Summary pages
#' (minESS/R-hat) are interleaved with detail pages that show 2
#' parameters each with their full names and colour-coded ESS.
#'
#' Colour matches the table conventions: red < 100, yellow 100--199,
#' plain >= 200.  Non-finite ESS values (e.g. `rate_loss` when no
#' neomorphic characters are present) are silently dropped.
#'
#' @param diagCheck Return value of [.CheckConvergence()].
#' @return Character vector of page strings.
#' @keywords internal
.BuildTickerPages <- function(diagCheck, etaStr = NULL) {
  # Single page: minESS (+ R-hat when multi-run) + ETA if available.
  # Per-parameter detail removed (M-139): live trace + ESS panel
  # in the plot callback provides richer information.
  s <- .TickerSummaryStr(diagCheck)
  if (!is.null(etaStr)) {
    s <- paste0(s, " \u2502 ETA: ", cli::col_silver(etaStr))
  }
  s
}


#' Build headline summary string for progress ticker
#'
#' Produces `"minESS: 42"` (single run) or
#' `"minESS: 42 | Rhat: 1.003"` (multi-run) with colour matching
#' the table conventions.  Used on the dominant ticker page (M-097).
#'
#' @param diagCheck Return value of `.CheckConvergence()`.
#' @return Single string.
#' @keywords internal
.TickerSummaryStr <- function(diagCheck) {
  minEss <- diagCheck$minEss
  if (!is.finite(minEss)) {
    essStr <- "?"
  } else {
    rval <- round(minEss)
    sval <- as.character(rval)
    essStr <- if (rval < 100) cli::col_red(sval)
              else if (rval < 200) cli::col_yellow(sval)
              else cli::col_green(sval)
  }
  s <- paste0("minESS: ", essStr)

  maxRhat <- diagCheck$maxRhat
  if (!is.na(maxRhat) && is.finite(maxRhat)) {
    rhatFmt <- sprintf("%.3f", maxRhat)
    rhatStr <- if (maxRhat > 1.05) cli::col_red(rhatFmt)
               else if (maxRhat > 1.01) cli::col_yellow(rhatFmt)
               else cli::col_green(rhatFmt)
    s <- paste0(s, " \u2502 Rhat: ", rhatStr)
  }

  treeEss <- diagCheck$treeEss
  if (!is.null(treeEss) && !is.na(treeEss) && is.finite(treeEss)) {
    tval <- round(treeEss)
    tstr <- as.character(tval)
    tstr <- if (tval < 100) cli::col_red(tstr)
            else if (tval < 200) cli::col_yellow(tstr)
            else cli::col_green(tstr)
    precSuffix <- if (identical(diagCheck$treeEssPrecision, "coarse")) "~"
                  else ""
    s <- paste0(s, " \u2502 treeESS: ", precSuffix, tstr)
  }
  s
}


# Choose the criterion the ETA should be projected against.
#
# Whichever of the scalar-ESS and tree-ESS targets has the worse
# current/target ratio is the binding constraint, so it governs the estimate.
# Either may be unconfigured, in which case the other is the only criterion
# there is; both unconfigured (or not yet computable) yields NULL, which
# .EstimateEta() renders as no ETA rather than a wrong one.
#
# Defaulting the target to `mcmc$minEss` is what broke this: with only
# `minTreeEss` set, the target was NULL and the tree branch that should have
# supplied the fallback was itself gated on `minEss` being set.
.EtaCriterion <- function(diagCheck, mcmc) {
  scalarOk <- !is.null(mcmc$minEss) && isTRUE(is.finite(diagCheck$minEss))
  treeOk <- !is.null(mcmc$minTreeEss) && isTRUE(is.finite(diagCheck$treeEss))

  out <- list(current = NULL, target = NULL)
  if (scalarOk) {
    out <- list(current = diagCheck$minEss, target = mcmc$minEss)
  }
  if (treeOk && (!scalarOk ||
                 diagCheck$treeEss / mcmc$minTreeEss <
                   diagCheck$minEss / mcmc$minEss)) {
    out <- list(current = diagCheck$treeEss, target = mcmc$minTreeEss)
  }
  out
}


# Seconds of sampling that the pooled ESS of parallel runs was bought with,
# per run still sampling: pooled ESS grows with the runs' summed sampling time,
# so this is the `elapsedSampleSec` that .EstimateEta() projects the pool from.
# `starts` is NA for a run not yet sampling; `ends` is NA for one still running.
.SampleElapsed <- function(starts, ends, now) {
  spent <- ifelse(is.na(ends), now, ends) - starts
  spent[is.na(spent)] <- 0
  # Return:
  sum(pmax(spent, 0)) / max(1L, sum(is.na(ends)))
}


#' Estimate remaining wall-clock time to reach target minESS (M-141).
#'
#' Uses a conservative linear extrapolation: ESS grows roughly linearly with
#' samples, so `remainingTime = elapsed * (target / current - 1) * safetyFactor`.
#' Returns a human-readable string, or `NULL` if estimation is not possible.
#'
#' @param currentMinEss Current minimum ESS across scalar parameters.
#' @param targetMinEss Target minimum ESS for convergence.
#' @param elapsedSampleSec Wall-clock seconds since the start of the sample
#'   phase.
#' @param safetyFactor Multiplier for conservative estimate (default 1.5).
#' @return Character string like `"~12min"`, or `NULL`.
#' @keywords internal
.EstimateEta <- function(currentMinEss, targetMinEss, elapsedSampleSec,
                         safetyFactor = 1.5) {
  if (is.null(currentMinEss) || is.null(targetMinEss) ||
      !is.finite(currentMinEss) || currentMinEss <= 0 ||
      !is.finite(targetMinEss) ||
      targetMinEss <= 0 || !is.finite(elapsedSampleSec) ||
      elapsedSampleSec <= 0) {
    return(NULL)
  }
  if (currentMinEss >= targetMinEss) return("now")
  ratio <- targetMinEss / currentMinEss - 1
  remainSec <- elapsedSampleSec * ratio * safetyFactor
  # Format as human-readable
  if (remainSec < 60) {
    paste0("~", round(remainSec), "s")
  } else if (remainSec < 3600) {
    paste0("~", round(remainSec / 60, 1), "min")
  } else {
    paste0("~", round(remainSec / 3600, 1), "h")
  }
}


# Compute topology ESS from sampled trees using TreeESS() + TreeDist RF.
# Returns named numeric vector (frechetCorrelationESS, medianPseudoESS)
# as the minimum across runs (conservative), or NULL if skipped or failed.
#
# When frechet = FALSE (default), only the median pseudo-ESS is computed
# using a cross-distance matrix (maxRows x n), which is much cheaper than
# the full n x n pairwise matrix required for Frechet ESS.
.ComputeTreeEss <- function(pb, trees, frechet = FALSE) {
  if (isFALSE(trees)) return(NULL)
  if (!requireNamespace("TreeDist", quietly = TRUE)) return(NULL)

  # Build per-run tree lists (post-burnin)
  perRunTrees <- if (!is.null(pb$per_run)) {
    lapply(pb$per_run, `[[`, "trees")
  } else {
    list(pb$trees)
  }
  runIdx <- which(lengths(perRunTrees) >= 5L)
  perRunTrees <- perRunTrees[runIdx]
  if (length(perRunTrees) == 0L) return(NULL)

  # Subsample each run to at most 1000 trees
  maxPerRun <- 1000L
  totalTrees <- sum(vapply(perRunTrees, length, integer(1L)))
  if (any(vapply(perRunTrees, length, integer(1L)) > maxPerRun)) {
    if (interactive()) {
      .AlertInfo(
        "Tree ESS: subsampling to {maxPerRun} trees/run \\
         ({totalTrees} total available)."
      )
    }
    perRunTrees <- lapply(perRunTrees, function(tr) {
      n <- length(tr)
      if (n > maxPerRun) tr[round(seq(1, n, length.out = maxPerRun))] else tr
    })
  }

  if (interactive() && .Loud()) {
    cli::cli_progress_message("Computing tree ESS\u2026")
  }

  tryCatch({
    chainRows <- lapply(perRunTrees, function(chain) {
      TreeESS(chain, dist_fn = TreeDist::RobinsonFoulds,
              frechet = frechet)
    })
    essMat <- do.call(rbind, chainRows)
    # A run without a pseudo-ESS must not leave the minimum to the runs that
    # moved. Runs that all settled on one shared topology agree (#195).
    stuck <- runIdx[is.na(essMat[, "medianPseudoESS"])]
    firstTrees <- structure(lapply(perRunTrees, `[[`, 1L), class = "multiPhylo")
    agree <- length(perRunTrees) > 1L && length(stuck) == length(runIdx) &&
      all(TreeDist::RobinsonFoulds(firstTrees[[1]], firstTrees) == 0)
    if (length(stuck) > 0L && !agree) {
      # Character, so that cli pluralises on the count of runs, not a value.
      stuckRuns <- as.character(stuck)
      cli::cli_warn(c(
        "Tree ESS cannot be assessed: run{?s} {stuckRuns} {?has/have} no
         pseudo-ESS, having sampled a single topology or too few trees.",
        i = "One run cannot tell a stuck chain from a posterior concentrated
             on one topology."
      ))
    }
    # Minimum across runs -- conservative multi-chain estimate.
    apply(essMat, 2, .MinOrNA, dropNA = FALSE)
  }, error = function(e) {
    cli::cli_warn("Tree ESS computation failed: {conditionMessage(e)}")
    NULL
  })
}
