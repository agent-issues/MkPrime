# Live progress plots for MkPrime MCMC
#
# Phase 6: PlotDuringMCMC trace plots and PNG output.

# --- Stateful history for live trace plots ---
.tracePlotEnv <- new.env(parent = emptyenv())
.tracePlotEnv$essHistory <- NULL   # list of named numeric vectors
.tracePlotEnv$iterHistory <- NULL  # integer vector (iter at each snapshot)
.tracePlotEnv$lastIter <- 0L
.tracePlotEnv$warmupLogPost <- NULL  # list of numeric vectors (one per run)
.tracePlotEnv$warmupIter    <- NULL  # integer vector of warmup iters
.tracePlotEnv$jobStart      <- NULL  # `proc.time()` at which the job began

#' Reset the ESS history used by [MkpTracePlot()]
#'
#' Clears ESS snapshots and iteration history. Does **not** reset warmup
#' log-posterior accumulation — that is handled separately to avoid
#' wiping warmup trace data on every non-sample callback.
#' @keywords internal
.ResetEssHistory <- function() {
  .tracePlotEnv$essHistory    <- list()
  .tracePlotEnv$iterHistory   <- integer(0)
}

#' Reset warmup log-posterior trace data
#' @keywords internal
.ResetWarmupHistory <- function() {
  .tracePlotEnv$warmupLogPost <- NULL
  .tracePlotEnv$warmupIter    <- NULL
}


#' Per-parameter color palette
#'
#' Returns a named character vector of colors for key parameters.
#' @keywords internal
.ParamColors <- function(params) {
  # Fixed palette: visually distinct, legible on white background
  palette <- c(
    log_posterior = "#2166AC",   # blue
    tree_length   = "#B2182B",  # red
    rate_loss     = "#762A83",  # purple
    rate_log_sd   = "#1B7837",  # green
    rate_neo      = "#E08214",  # orange
    p             = "#D6604D",  # salmon
    beta_scale    = "#4393C3"   # light blue
  )
  matched <- palette[intersect(params, names(palette))]
  # Fall back to hcl.colors for any unknown params
  unknown <- setdiff(params, names(palette))
  if (length(unknown)) {
    extra <- grDevices::hcl.colors(length(unknown), "Dark 3")
    names(extra) <- unknown
    matched <- c(matched, extra)
  }
  matched[params]
}


#' Draw live MCMC trace plots
#'
#' A progress callback that draws multi-panel base-R trace plots showing
#' log-posterior and key parameter values across iterations, plus an
#' ESS-over-time panel showing effective sample size trajectories.
#' Intended to be passed as `progressFn` to [MkPrimeMCMC()], either
#' directly or via the convenience string `"default"`.
#'
#' @param info A named list produced by the MCMC loop, containing:
#'   \describe{
#'     \item{iter}{Current iteration number.}
#'     \item{nIter}{Total iterations.}
#'     \item{warmup}{Number of warmup iterations.}
#'     \item{inWarmup}{Logical; `TRUE` if still in warmup.}
#'     \item{nRuns}{Number of independent runs.}
#'     \item{nChains}{Number of chains per run.}
#'     \item{runSamples}{List of per-run sample matrices (may contain
#'       `NULL` if no post-warmup samples yet).}
#'     \item{currentState}{List of per-run cold chain state lists.}
#'     \item{recentAcceptance}{Rolling acceptance rate.}
#'     \item{elapsed}{Elapsed wall-clock seconds.}
#'     \item{paramNames}{Column names of the sample matrix.}
#'     \item{recentTrees}{Optional list (or `multiPhylo`) of recent
#'       posterior trees; when present, a topology panel is drawn.}
#'     \item{treeEss}{Optional numeric tree ESS; when finite, it is added
#'       to the ESS panel.}
#'   }
#'
#' @details
#' During warmup (before post-warmup samples exist), a single-panel
#' log-posterior trace is drawn from `currentState` values accumulated
#' by the callback itself. After warmup, multi-panel traces show
#' log-posterior plus key model parameters from the saved samples, with
#' each parameter in a distinct color. A final panel shows ESS over time
#' for all tracked parameters, using matching colors.
#'
#' If `info$recentTrees` is supplied, a further panel shows the majority-rule
#' consensus of the last 12 trees, pruned of rogue taxa where \pkg{Rogue} is
#' installed.
#'
#' When `nRuns > 1`, trace panels use per-run colors (from
#' [grDevices::hcl.colors()] with the `"Set 2"` palette) while the
#' ESS panel uses per-parameter colors with a legend.
#'
#' @return Called for its side effect (drawing a plot). Returns `info`
#'   invisibly.
#' @family progress monitoring
#' @export
MkpTracePlot <- function(info) {
  nRuns <- info$nRuns

  # Determine which parameters to plot from saved samples
  hasSamples <- !is.null(info$runSamples[[1]])
  if (hasSamples) {
    cnames <- colnames(info$runSamples[[1]])
    keyParams <- intersect(
      c("log_posterior", "tree_length", "rate_loss", "rate_log_sd",
        "rate_neo", "p"),
      cnames
    )
  } else {
    keyParams <- "log_posterior"
  }

  paramColors <- .ParamColors(keyParams)
  essColors <- c(paramColors, tree_ess = "grey30")
  hasTrees <- length(info$recentTrees) > 0L

  showEss <- hasSamples


  # Reset ESS history during non-sample phases or on new run
  inNonSample <- info$inWarmup ||
    identical(info$phase, "Warmup") ||
    identical(info$phase, "Tuning")
  newRunDetected <- info$iter <= .tracePlotEnv$lastIter
  # A later job may first report at a higher iteration, so also compare start
  # times, allowing for delay between measuring `elapsed` and drawing
  jobStart <- proc.time()[["elapsed"]] - info$elapsed
  newJob <- isTRUE(jobStart > .tracePlotEnv$jobStart + 5)
  .tracePlotEnv$jobStart <- jobStart
  if (inNonSample || newRunDetected || newJob) {
    .ResetEssHistory()
  }
  # Warmup trace accumulates across callbacks; only reset on new run
  if (newRunDetected || newJob) {
    .ResetWarmupHistory()
  }

  # Compute and store ESS snapshot.
  # Cap input to last maxEssSamples rows to keep computation fast as
  # the sample matrix grows into the tens of thousands.
  maxEssSamples <- 5000L
  if (showEss) {
    combined <- do.call(rbind, info$runSamples)
    nCombined <- nrow(combined)
    if (nCombined > maxEssSamples) {
      combined <- combined[(nCombined - maxEssSamples + 1L):nCombined, ,
                           drop = FALSE]
    }
    essSnap <- vapply(keyParams, function(p) {
      col <- combined[, p]
      s <- sd(col, na.rm = TRUE)
      if (is.na(s) || s == 0) return(NA_real_)
      .EssVector(col)
    }, numeric(1))
    treeEss <- info$treeEss
    treeEssVal <- if (is.numeric(treeEss) && length(treeEss) == 1L &&
                      is.finite(treeEss)) unname(treeEss) else NA_real_
    essSnap <- c(essSnap, tree_ess = treeEssVal)
    .tracePlotEnv$essHistory  <- c(.tracePlotEnv$essHistory, list(essSnap))
    .tracePlotEnv$iterHistory <- c(.tracePlotEnv$iterHistory, info$iter)
  }
  # Track last iteration for new-run detection (even outside showEss)
  .tracePlotEnv$lastIter <- info$iter

  # Panel layout: trace panels + ESS panel (if applicable)
  nPanels <- length(keyParams) + if (showEss) 1L else 0L
  if (hasTrees) nPanels <- nPanels + 1L
  nCol <- min(3L, nPanels)
  nRow <- ceiling(nPanels / nCol)

  runColors <- if (nRuns > 1L) {
    grDevices::hcl.colors(nRuns, palette = "Set 2")
  } else {
    NULL  # single-run: use per-parameter color
  }

  oldpar <- par(mfrow = c(nRow, nCol),
                mar = c(3, 3.5, 2.5, 1),
                mgp = c(2, 0.6, 0),
                oma = c(0, 0, 1.5, 0))
  on.exit(par(oldpar))

  elapsedStr <- .FormatElapsed(info$elapsed)
  accStr <- if (is.na(info$recentAcceptance)) {
    NULL
  } else {
    format(round(info$recentAcceptance, 3), nsmall = 3)
  }

  for (param in keyParams) {
    if (hasSamples) {
      traceCol <- if (is.null(runColors)) paramColors[param] else runColors
      .PlotTracePanel(param, info$runSamples, nRuns, traceCol,
                      info$warmup, info$nIter)
    } else {
      # Accumulate warmup log-posterior for a proper trace
      .AccumulateWarmupLogPost(info$currentState, nRuns, info$iter)
      wCol <- if (is.null(runColors)) paramColors[1] else runColors
      .PlotWarmupPanel(nRuns, wCol, info$iter, info$nIter)
    }
  }

  # ESS-over-time panel
  if (showEss && length(.tracePlotEnv$essHistory) > 0L) {
    .PlotEssPanel(.tracePlotEnv$iterHistory,
                  .tracePlotEnv$essHistory,
                  essColors)
  }

  if (hasTrees) {
    tryCatch(.PlotTopologyPanel(info$recentTrees), error = function(e) NULL)
  }

  # Overall title
  iterStr <- if (is.finite(info$nIter)) {
    sprintf("Iter %d / %d", info$iter, info$nIter)
  } else {
    sprintf("Iter %d", info$iter)
  }
  titleText <- if (!is.null(accStr)) {
    sprintf("%s  |  acc: %s  |  %s", iterStr, accStr, elapsedStr)
  } else {
    sprintf("%s  |  %s", iterStr, elapsedStr)
  }
  mtext(titleText, outer = TRUE, line = 0, cex = 0.9)

  invisible(info)
}


#' Plot a single trace panel from saved samples
#'
#' When the number of samples exceeds `maxPlotPoints`, the trace is
#' thinned to keep rendering fast even with tens of thousands of samples.
#' @keywords internal
.LogScaleParams <- c("rate_loss", "rate_neo")

.PlotTracePanel <- function(param, runSamples, nRuns, colors,
                             warmup, nIter,
                             maxPlotPoints = 2000L) {
  # Collect data from all runs for y-axis range
  allVals <- unlist(lapply(runSamples, function(s) {
    if (!is.null(s) && param %in% colnames(s)) s[, param]
  }))

  if (length(allVals) == 0L || all(is.na(allVals))) {
    plot.new()
    title(main = param)
    return(invisible(NULL))
  }

  useLog <- param %in% .LogScaleParams && all(allVals > 0, na.rm = TRUE)
  logArg <- if (useLog) "y" else ""

  ylim <- range(allVals, na.rm = TRUE)
  if (diff(ylim) == 0) {
    ylim <- if (useLog) ylim * c(0.5, 2) else ylim + c(-1, 1)
  }
  xlim <- c(1, max(unlist(lapply(runSamples, nrow))))

  first <- TRUE
  for (run in seq_len(nRuns)) {
    s <- runSamples[[run]]
    if (is.null(s) || !param %in% colnames(s)) next
    vals <- s[, param]
    n <- length(vals)
    if (n == 0) next
    iters <- seq_len(n)

    # Thin for plotting if too many points
    if (n > maxPlotPoints) {
      idx <- round(seq(1, n, length.out = maxPlotPoints))
      iters <- iters[idx]
      vals <- vals[idx]
    }

    col <- if (nRuns > 1L) colors[run] else colors[1]

    if (first) {
      plot(iters, vals, type = "l", col = col, xlim = xlim, ylim = ylim,
           log = logArg,
           main = param, xlab = "sample", ylab = "",
           cex.main = 0.95, las = 1)
      first <- FALSE
    } else {
      lines(iters, vals, col = col)
    }
  }
}


#' Accumulate warmup log-posterior snapshots for trace plotting
#' @keywords internal
.AccumulateWarmupLogPost <- function(currentState, nRuns, iter) {
  logp <- vapply(currentState, function(s) {
    s$log_lik + s$log_prior
  }, numeric(1))

  if (is.null(.tracePlotEnv$warmupLogPost)) {
    .tracePlotEnv$warmupLogPost <- matrix(logp, nrow = 1)
    .tracePlotEnv$warmupIter    <- iter
  } else {
    .tracePlotEnv$warmupLogPost <- rbind(.tracePlotEnv$warmupLogPost, logp)
    .tracePlotEnv$warmupIter    <- c(.tracePlotEnv$warmupIter, iter)
  }
}


#' Plot log-posterior trace during warmup
#' @keywords internal
.PlotWarmupPanel <- function(nRuns, colors, iter, nIter) {
  iters <- .tracePlotEnv$warmupIter
  logpMat <- .tracePlotEnv$warmupLogPost

  if (is.null(iters) || length(iters) == 0L) {
    plot.new()
    title(main = "log_posterior", cex.main = 0.95)
    return(invisible(NULL))
  }

  ylim <- range(logpMat, na.rm = TRUE)
  if (diff(ylim) == 0) ylim <- ylim + c(-1, 1)

  plot(iters, logpMat[, 1], type = "l", col = colors[1],
       ylim = ylim, xlim = c(1, if (is.finite(nIter)) max(iter, nIter) else iter),
       main = "log_posterior", xlab = "iter", ylab = "",
       cex.main = 0.95, las = 1)

  if (nRuns > 1L) {
    for (run in 2:nRuns) {
      lines(iters, logpMat[, run], col = colors[min(run, length(colors))])
    }
  }
}


#' Plot ESS-over-time panel
#'
#' Draws ESS trajectories for all tracked parameters, with a compact
#' legend mapping colors to parameter names.
#' @param iters Integer vector of iteration numbers (x-axis).
#' @param essHistory List of named numeric vectors (one per snapshot).
#' @param paramColors Named character vector of colors per parameter.
#' @keywords internal
.PlotEssPanel <- function(iters, essHistory, paramColors) {
  params <- names(essHistory[[1]])
  nSnap <- length(essHistory)

  # Build matrix: rows = snapshots, cols = params
  essMat <- do.call(rbind, essHistory)

  # y-axis range (ignore NA)
  allEss <- as.numeric(essMat)
  finiteEss <- allEss[is.finite(allEss)]
  if (length(finiteEss) == 0L) {
    plot.new()
    title(main = "ESS", cex.main = 0.95)
    return(invisible(NULL))
  }
  ylim <- c(0, max(finiteEss) * 1.15)

  # Extra right margin for inline labels
  oldMar <- par("mar")
  par(mar = c(oldMar[1:3], max(oldMar[4], 5)))

  plot(iters, essMat[, 1], type = "n", ylim = ylim, xaxt = "n",
       main = "ESS", xlab = "iter", ylab = "",
       cex.main = 0.95, las = 1)
  xTicks <- pretty(iters)
  axis(1, at = xTicks, labels = .FormatIterLabel(xTicks))

  for (p in params) {
    vals <- essMat[, p]
    ok <- is.finite(vals)
    if (any(ok)) {
      lines(iters[ok], vals[ok], col = paramColors[p], lwd = 1.5)
      # Inline label at rightmost point
      lastIdx <- max(which(ok))
      mtext(p, side = 4, at = vals[lastIdx], col = paramColors[p],
            cex = 0.6, las = 1, line = 0.3, adj = 0)
    }
  }

  par(mar = oldMar)
}


#' Format iteration counts with a `k` / `M` suffix
#' @param x Numeric vector of iteration counts.
#' @return Character vector, e.g. `"100k"`, `"1.1M"`.
#' @keywords internal
.FormatIterLabel <- function(x) {
  vapply(x, function(v) {
    if (!is.finite(v)) return(NA_character_)
    if (abs(v) >= 1e6) {
      paste0(format(round(v / 1e6, 2), trim = TRUE), "M")
    } else if (abs(v) >= 1e3) {
      paste0(format(round(v / 1e3, 2), trim = TRUE), "k")
    } else {
      format(v, trim = TRUE)
    }
  }, character(1))
}


#' Majority-rule consensus of the most recent trees
#'
#' @param trees List or `multiPhylo` of trees sharing tip labels.
#' @param nMax Integer giving the number of most recent trees to use.
#' @return A `phylo` object, or `NULL` if no consensus can be formed.
#' @keywords internal
.RecentConsensus <- function(trees, nMax = 12L) {
  nTrees <- length(trees)
  if (nTrees == 0L) return(NULL)
  trees <- trees[seq.int(max(1L, nTrees - nMax + 1L), nTrees)]
  trees <- tryCatch(.DropRogues(trees), error = function(e) trees)
  tryCatch(TreeTools::Consensus(trees, p = 0.5), error = function(e) NULL)
}


#' Drop rogue taxa identified by `Rogue::QuickRogue()`, if available
#' @keywords internal
.DropRogues <- function(trees) {
  if (length(trees) <= 3L || !requireNamespace("Rogue", quietly = TRUE)) {
    return(trees)
  }
  rogues <- Rogue::QuickRogue(trees)
  drop <- rogues$taxon[!is.na(rogues$taxon)]
  if (length(drop) == 0L || length(drop) > TreeTools::NTip(trees[[1]]) - 3L) {
    return(trees)
  }
  trees <- lapply(trees, ape::drop.tip, tip = drop)
  class(trees) <- "multiPhylo"
  trees
}


#' Plot an approximate topology panel
#' @inheritParams .RecentConsensus
#' @keywords internal
.PlotTopologyPanel <- function(trees, nMax = 12L) {
  cons <- .RecentConsensus(trees, nMax)
  oldMar <- par(mar = rep(0, 4))
  on.exit(par(oldMar))
  if (is.null(cons)) {
    plot.new()
    return(invisible(NULL))
  }
  tryCatch(
    plot(cons, cex = 0.7, no.margin = TRUE, edge.width = 1),
    error = function(e) plot.new()
  )
  invisible(NULL)
}


#' Create a PNG-writing progress callback
#'
#' Returns a progress callback function suitable for `progressFn` in
#' [MkPrimeMCMC()]. Each invocation writes a trace-plot PNG and a JSON
#' status file to the specified directory. Files are written atomically
#' (write to temp, then rename) so that external consumers (e.g., a
#' Shiny app) never read a half-written file.
#'
#' @param dir Directory to write progress files to. Created if it does
#'   not exist.
#' @param width,height PNG dimensions in pixels.
#'
#' @return A function with signature `function(info)` suitable for use
#'   as `progressFn`.
#'
#' @details
#' Two files are written on each call:
#' \describe{
#'   \item{`mkp_progress.png`}{Trace plots (same as [MkpTracePlot()]).}
#'   \item{`mkp_progress.json`}{JSON object with fields `iter`, `nIter`,
#'     `warmup`, `inWarmup`, `elapsed`, and `recentAcceptance`.}
#' }
#' @family progress monitoring
#' @export
MkpPngProgress <- function(dir, width = 800, height = 600) {
  force(dir)
  force(width)
  force(height)

  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)

  function(info) {
    tmpPng <- file.path(dir, "mkp_progress_tmp.png")
    finalPng <- file.path(dir, "mkp_progress.png")

    grDevices::png(tmpPng, width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
    MkpTracePlot(info)
    grDevices::dev.off()
    on.exit(NULL)  # dev.off() already called
    file.rename(tmpPng, finalPng)

    .WriteProgressJson(info, file.path(dir, "mkp_progress.json"))
  }
}


#' Write a minimal JSON status file (no jsonlite dependency)
#' @keywords internal
.WriteProgressJson <- function(info, file) {
  nIterJson <- if (is.finite(info$nIter)) info$nIter else "null"
  phaseStr <- info$phase %||% (if (info$inWarmup) "Warmup" else "Sample")
  json <- sprintf(
    paste0('{"iter":%d,"nIter":%s,"warmup":%d,"inWarmup":%s,',
           '"phase":"%s","elapsed":%.1f,"recentAcceptance":%.4f}'),
    info$iter, nIterJson, info$warmup,
    if (info$inWarmup) "true" else "false",
    phaseStr,
    info$elapsed, info$recentAcceptance
  )
  writeLines(json, file)
}


#' Watch a MkPrime log file and draw live trace plots
#'
#' Polls one or more Tracer-compatible log files written by [RunMkPrime()]
#' (when `logFile` is set in [MkPrimeMCMC()]) and redraws trace plots in the
#' active graphics device at each interval. Intended to be run interactively
#' while a `RunMkPrime()` call executes in a background job or another R
#' session.
#'
#' Press **Ctrl+C** (or Escape in RStudio) to stop watching. The last-read
#' sample data is returned invisibly.
#'
#' @param logFiles Character vector of log file paths. For a single run,
#'   supply the value of `mcmc$logFile` directly. For multiple runs, supply
#'   the resolved per-run paths (e.g. `"run_1.log"`, `"run_2.log"`), or use
#'   [MkLogPaths()] to expand a base name.
#' @param interval Seconds between poll–redraw cycles. Default `2`.
#' @param params Character vector of parameter names to plot. Default
#'   `NULL` auto-selects key scalar parameters (`log_posterior`,
#'   `tree_length`, `rate_loss`, `rate_log_sd`, `p`, plus up to three
#'   `kPrime_*` columns). Branch lengths and `log_likelihood` are excluded.
#' @param maxSamples Maximum rows to read per file (tail of file). Set lower
#'   for faster redraws on large logs. Default `2000`.
#' @param warmup Integer. If supplied, draws a vertical dashed line at this
#'   sample index to mark the warmup boundary. Note that log files only
#'   contain post-warmup samples by default, so this is rarely needed.
#'   Default `NULL`.
#'
#' @return The last-read sample data, invisibly. For a single run, a numeric
#'   matrix (as returned by [ReadMkLog()]). For multiple runs, a named list
#'   of such matrices.
#'
#' @details
#' The function waits up to 30 seconds for `logFiles[1]` to appear on disk
#' (useful when called immediately after launching a background MCMC job).
#' If the file still does not exist after 30 seconds, the function aborts.
#'
#' @seealso [ReadMkLog()] to read a log file after the run has finished.
#'   [MkpTracePlot()] for the in-memory callback-based alternative.
#'
#' @family progress monitoring
#' @export
MkpWatchLog <- function(logFiles,
                         interval   = 2,
                         params     = NULL,
                         maxSamples = 2000L,
                         warmup     = NULL) {
  .MkpWatchLogImpl(logFiles, interval, params, maxSamples, warmup,
                   maxUpdates = Inf)
}


# Internal implementation with maxUpdates for testability.
# @keywords internal
.MkpWatchLogImpl <- function(logFiles, interval, params, maxSamples, warmup,
                              maxUpdates = Inf) {
  logFiles <- as.character(logFiles)
  if (length(logFiles) == 0L)
    cli::cli_abort("{.arg logFiles} must be a non-empty character vector.")

  # Wait up to 30 s for the first file to appear
  waited <- 0L
  while (!file.exists(logFiles[1L])) {
    if (waited == 0L)
      .AlertInfo("Waiting for {.file {logFiles[1L]}} to appear\u2026")
    Sys.sleep(1)
    waited <- waited + 1L
    if (waited >= 30L)
      cli::cli_abort("Log file {.file {logFiles[1L]}} did not appear after 30 s.")
  }

  lastData <- NULL
  nUpdates <- 0L

  tryCatch(
    repeat {
      nUpdates <- nUpdates + 1L

      # Read each file (skip silently if it doesn't exist yet)
      matList <- lapply(logFiles, function(f) {
        if (!file.exists(f)) return(NULL)
        tryCatch({
          m <- ReadMkLog(f)
          n <- nrow(m)
          if (n > maxSamples)
            m <- m[(n - maxSamples + 1L):n, , drop = FALSE]
          m
        }, error = function(e) NULL)  # file may be mid-write
      })
      matList <- Filter(Negate(is.null), matList)

      if (length(matList) > 0L) {
        lastData <- if (length(matList) == 1L) matList[[1L]] else matList
        .WatchLogPlot(matList, params, warmup)
      }

      if (nUpdates >= maxUpdates) break
      Sys.sleep(interval)
    },
    interrupt = function(e) {
      nSamples <- if (!is.null(lastData)) {
        if (is.list(lastData)) sum(vapply(lastData, nrow, integer(1L)))
        else nrow(lastData)
      } else 0L
      .AlertInfo(
        "Stopped watching. {nSamples} sample{?s} read."
      )
    }
  )

  invisible(lastData)
}


#' Draw trace panels from log file data
#'
#' Internal helper called by [MkpWatchLog()]. Takes a list of sample matrices
#' (one per run, as returned by [ReadMkLog()]) and draws multi-panel trace
#' plots.
#'
#' @param matList Named list of numeric matrices (one per run).
#' @param params Character vector of parameters to plot, or `NULL` for
#'   auto-selection.
#' @param warmup Integer sample index at which to draw a warmup boundary
#'   line, or `NULL` to skip.
#' @keywords internal
.WatchLogPlot <- function(matList, params = NULL, warmup = NULL) {
  nRuns <- length(matList)
  # Use column names from the first non-null matrix
  cnames <- colnames(matList[[1L]])

  # Auto-select parameters if not specified
  if (is.null(params)) {
    scalars <- intersect(
      c("log_posterior", "tree_length", "rate_loss", "rate_log_sd", "p"),
      cnames
    )
    kpCols <- grep("^kPrime_", cnames, value = TRUE)
    if (length(kpCols) > 3L) kpCols <- kpCols[seq_len(3L)]
    params <- c(scalars, kpCols)
  }
  params <- intersect(params, cnames)
  if (length(params) == 0L) return(invisible(NULL))

  nPanels <- length(params)
  nCol    <- min(3L, nPanels)
  nRow    <- ceiling(nPanels / nCol)
  colors  <- if (nRuns > 1L) {
    grDevices::hcl.colors(nRuns, palette = "Set 2")
  } else {
    "steelblue"
  }

  oldpar <- par(mfrow = c(nRow, nCol),
                mar   = c(3, 3.5, 2.5, 1),
                mgp   = c(2, 0.6, 0),
                oma   = c(0, 0, 2, 0))
  on.exit(par(oldpar))

  # Compute total samples and last iteration for the title
  totalSamples <- sum(vapply(matList, nrow, integer(1L)))
  xList <- lapply(matList, function(m) {
    iters <- suppressWarnings(as.numeric(rownames(m)))
    if (all(is.na(iters))) seq_len(nrow(m)) else iters
  })
  allIters <- unlist(xList)
  if (length(allIters) == 0L) return(invisible(NULL))
  xlim <- range(allIters, na.rm = TRUE)
  lastIter <- xlim[[2]]

  for (param in params) {
    # Collect all values for y-axis range
    allVals <- unlist(lapply(matList, function(m) {
      if (param %in% colnames(m)) m[, param] else NULL
    }))
    if (length(allVals) == 0L || all(is.na(allVals))) {
      plot.new(); title(main = param, cex.main = 0.95); next
    }
    ylim <- range(allVals, na.rm = TRUE)
    if (diff(ylim) == 0) ylim <- ylim + c(-1, 1)

    first <- TRUE
    for (run in seq_len(nRuns)) {
      m <- matList[[run]]
      if (!param %in% colnames(m) || nrow(m) == 0L) next
      vals <- m[, param]
      iters <- xList[[run]]

      col <- if (nRuns > 1L) colors[run] else colors[1L]
      if (first) {
        plot(iters, vals, type = "l", col = col, xlim = xlim, ylim = ylim,
             main = param, xlab = "iter", ylab = "",
             cex.main = 0.95, las = 1)
        if (!is.null(warmup) && warmup > xlim[[1]])
          abline(v = warmup, lty = 2, col = "grey60")
        first <- FALSE
      } else {
        lines(iters, vals, col = col)
      }
    }
  }

  # Overall title
  mtext(
    sprintf("iter %s  |  %d sample%s  |  %s",
            format(lastIter, big.mark = ",", scientific = FALSE),
            totalSamples,
            if (totalSamples == 1L) "" else "s",
            format(Sys.time(), "%H:%M:%S")),
    outer = TRUE, line = 0.5, cex = 0.9
  )
  invisible(NULL)
}


#' Expand a base log file name to per-run paths
#'
#' Given a base log file name and a number of runs, returns the resolved
#' per-run file paths that [RunMkPrime()] would create (e.g. `"run.log"` →
#' `c("run_1.log", "run_2.log")`). Useful when constructing the `logFiles`
#' argument to [MkpWatchLog()].
#'
#' @param logFile Character. Base log file name as passed to [MkPrimeMCMC()].
#' @param nRuns Integer. Number of runs.
#' @return Character vector of length `nRuns`.
#' @family posterior logs
#' @export
MkLogPaths <- function(logFile, nRuns) {
  .LogFilePaths(logFile, as.integer(nRuns))
}


#' Construct the cancel-signal file path for a job directory
#'
#' Returns the conventional cancel-file path used by [RunMkPrime()] when
#' `cancelFile` is set. Passing a directory rather than a full path keeps
#' the cancel file alongside the log files in one place.
#'
#' @param jobDir Character. Directory that contains the log files for the run.
#' @return Character(1). Full path to the cancel-signal file
#'   (`<jobDir>/mkp_cancel.signal`).
#' @seealso [MkLogPaths()], [MkPrimeMCMC()]
#' @family posterior logs
#' @export
MkCancelPath <- function(jobDir) {
  file.path(jobDir, "mkp_cancel.signal")
}


#' Format elapsed seconds as human-readable string
#' @keywords internal
.FormatElapsed <- function(seconds) {
  if (seconds < 60) {
    sprintf("%.0fs", seconds)
  } else if (seconds < 3600) {
    sprintf("%.1fmin", seconds / 60)
  } else {
    sprintf("%.1fh", seconds / 3600)
  }
}
