# Batch-streaming output helpers for MkPrime MCMC
#
# These functions implement the flush-buffer design: scalar MCMC samples
# accumulate in a small in-memory buffer; when the buffer is full it is
# appended to a Tracer-compatible tab-separated log file.  A separate
# circular convergence window keeps recent samples available for R-hat/ESS
# checks without re-reading the file.
#
# None of these functions are exported.  See ReadMkLog() for the
# user-facing counterpart.


# Compute convergence window size from MCMC config.
# The window must be large enough for at least one full checkEvery interval.
# @keywords internal
.ComputeConvWindowSize <- function(mcmc) {
  checkEveryThin <- if (!is.null(mcmc$checkEvery) && mcmc$thin > 0L) {
    max(1L, as.integer(mcmc$checkEvery) %/% mcmc$thin)
  } else {
    100L
  }
  max(mcmc$bufferSize, 4L * checkEveryThin)
}


# Resolve log file paths for nRuns runs.
# Single run: path unchanged.  Multiple runs: "base.log" → "base_1.log", ...
# @keywords internal
.LogFilePaths <- function(logFile, nRuns) {
  if (nRuns == 1L) return(logFile)
  ext  <- tools::file_ext(logFile)
  base <- tools::file_path_sans_ext(logFile)
  if (nzchar(ext)) {
    paste0(base, "_", seq_len(nRuns), ".", ext)
  } else {
    paste0(base, "_", seq_len(nRuns))
  }
}


# Resolve tree file paths for nRuns runs (mirrors .LogFilePaths exactly).
# Single run: path unchanged.  Multiple runs: "base.nwk" -> "base_1.nwk", ...
# Each run gets its own newick stream so cross-run R-hat / diagnostics can be
# computed on tree-derived statistics without de-interleaving.
# @keywords internal
.TreeFilePaths <- function(treeFile, nRuns) {
  if (is.null(treeFile)) return(NULL)
  if (nRuns == 1L) return(treeFile)
  ext  <- tools::file_ext(treeFile)
  base <- tools::file_path_sans_ext(treeFile)
  if (nzchar(ext)) {
    paste0(base, "_", seq_len(nRuns), ".", ext)
  } else {
    paste0(base, "_", seq_len(nRuns))
  }
}


# Resolve checkpoint file paths for nRuns runs (mirrors .TreeFilePaths).
# Single run: path unchanged.  Multiple runs: "base.ckp" -> "base_1.ckp", ...
# Each parallel worker writes its own checkpoint so SIGKILL/walltime overrun
# leaves usable per-run state on disk; ResumeMkPrime() synthesises the master
# checkpoint from these per-run files when the parent has died abnormally.
# @keywords internal
.CkpFilePaths <- function(checkpointFile, nRuns) {
  if (is.null(checkpointFile)) return(NULL)
  if (nRuns == 1L) return(checkpointFile)
  ext  <- tools::file_ext(checkpointFile)
  base <- tools::file_path_sans_ext(checkpointFile)
  if (nzchar(ext)) {
    paste0(base, "_", seq_len(nRuns), ".", ext)
  } else {
    paste0(base, "_", seq_len(nRuns))
  }
}


# Create log file(s) and write the tab-separated header line.
# Returns character vector of resolved paths (length nRuns).
# @keywords internal
.OpenLogFiles <- function(logFile, paramNames, nRuns) {
  paths  <- .LogFilePaths(logFile, nRuns)
  header <- paste(c("Sample", paramNames), collapse = "\t")
  for (p in paths) writeLines(header, p)
  paths
}


# Initialize streaming buffers for one run.
# Returns a named list to be merged into runs[[r]].
# @keywords internal
.InitStreamBuffers <- function(nParams, paramNames, bufferSize, convWindowSize) {
  list(
    flush_buf   = matrix(NA_real_, nrow = bufferSize, ncol = nParams,
                         dimnames = list(NULL, paramNames)),
    flush_iter  = integer(bufferSize),  # MCMC iteration for the Sample column
    flush_idx   = 0L,
    flushed     = FALSE,  # set TRUE when a flush fires; reset after checkpoint
    conv_window = matrix(NA_real_, nrow = convWindowSize, ncol = nParams,
                         dimnames = list(NULL, paramNames)),
    conv_head   = 0L,   # next write position in the circular window
    conv_filled = FALSE # TRUE once the window has wrapped around once
  )
}


# Flush nRows rows of the buffer to logFile (tab-separated append).
# @keywords internal
.FlushBuffer <- function(buffer, nRows, iterNums, logFile) {
  if (nRows == 0L) return(invisible(NULL))
  rows  <- buffer[seq_len(nRows), , drop = FALSE]
  lines <- vapply(seq_len(nRows), function(i) {
    paste(c(iterNums[i], rows[i, ]), collapse = "\t")
  }, character(1L))
  cat(paste(lines, collapse = "\n"), "\n", file = logFile, append = TRUE, sep = "")
  invisible(NULL)
}


# Add one sample row to the flush buffer and convergence window.
# Flushes the buffer to logFile when full.  Returns modified run list r.
# @keywords internal
.AddToStreamBuffer <- function(r, row, iterNum, logFile, bufferSize) {
  # --- flush buffer ---
  r$flush_idx <- r$flush_idx + 1L
  r$flush_buf[r$flush_idx, ] <- row
  r$flush_iter[r$flush_idx]  <- iterNum
  if (r$flush_idx == bufferSize) {
    .FlushBuffer(r$flush_buf, r$flush_idx, r$flush_iter, logFile)
    r$flush_idx <- 0L
    r$flushed   <- TRUE
  }

  # --- convergence window (circular buffer) ---
  convWindowSize <- nrow(r$conv_window)
  r$conv_head <- (r$conv_head %% convWindowSize) + 1L
  r$conv_window[r$conv_head, ] <- row
  if (!r$conv_filled && r$conv_head == convWindowSize) r$conv_filled <- TRUE

  r
}


# Extract the currently valid rows from a circular convergence window, in
# chronological order.  Returns NULL if fewer than minRows rows are
# available.
# @keywords internal
.ConvWindowRows <- function(r, minRows = 10L) {
  nRows <- if (r$conv_filled) nrow(r$conv_window) else r$conv_head
  if (nRows < minRows) return(NULL)
  if (r$conv_filled) {
    idx <- c(seq_len(nRows - r$conv_head) + r$conv_head, seq_len(r$conv_head))
    r$conv_window[idx, , drop = FALSE]
  } else {
    r$conv_window[seq_len(nRows), , drop = FALSE]
  }
}


# Enlarge a full convergence window that falls short of `targetEss`, so that
# at the ESS per row it has shown it could hold `targetEss`; a window's ESS
# is bounded by its length, so a fixed window can make `minEss` unreachable.
# Existing rows are kept in chronological order and new samples fill the
# extra space; the window grows again only once that space has filled, and
# by at most `maxGrowth` times per step so that one noisy estimate cannot
# balloon it.
# @keywords internal
.GrowConvWindow <- function(r, observedEss, targetEss, maxGrowth = 4) {
  if (!isTRUE(r$conv_filled) || !isTRUE(is.finite(observedEss)) ||
      observedEss <= 0 || observedEss >= targetEss) {
    return(r)
  }
  nRows <- nrow(r$conv_window)
  newSize <- as.integer(ceiling(
    nRows * min(maxGrowth, 1.1 * targetEss / observedEss)
  ))
  if (newSize <= nRows) return(r)
  rows <- .ConvWindowRows(r, minRows = 1L)
  r$conv_window <- rbind(rows, matrix(NA_real_, nrow = newSize - nRows,
                                      ncol = ncol(rows)))
  r$conv_head   <- nRows
  r$conv_filled <- FALSE
  r
}


# Truncate a newick tree file to exactly nTrees complete tree lines.
# Used on resume to discard trees written after the last checkpoint
# (and to drop a trailing partial line if SIGKILL hit mid-`cat()`).
# A "complete" tree line is non-blank and ends with ");" optionally
# followed by whitespace -- cheap parse-free check that catches the
# common torn-write case.  Treats `nTrees == 0` as "empty the file".
#
# Sync invariant: after this function returns successfully, the number of
# valid trees on disk equals nTrees, and (nTrees * treeEvery) <= saved_idx
# (every tree has a corresponding param row in the log file).  If either
# invariant cannot be established the function aborts -- the user's framing
# is "never end up with a tree from that gen with no corresponding param
# row", so we fail loudly rather than silently rewriting the log to match.
#
# @param treeFile Path to newick file (or NULL / nonexistent -> no-op).
# @param nTrees   Number of valid trees the chain *thinks* are on disk
#                 (typically `run$tree_saved_idx`).
# @param logFilePath Optional companion log path for the sync-invariant
#                    cross-check.  When NULL the invariant is skipped.
# @param saved_idx Number of param rows the chain has recorded
#                  (`run$saved_idx`).  NA_integer_ skips the invariant.
# @param treeEvery Ratio `mcmc$treeThin / mcmc$thin` (>= 1L).
# @keywords internal
.TruncateTreeToN <- function(treeFile, nTrees,
                             logFilePath = NULL,
                             saved_idx   = NA_integer_,
                             treeEvery   = 1L) {
  if (is.null(treeFile) || !file.exists(treeFile)) return(invisible(NULL))
  lines <- readLines(treeFile, warn = FALSE)
  isTree <- nzchar(trimws(lines)) &
            grepl("\\);\\s*$", lines, perl = TRUE)
  treeIdx <- which(isTree)
  nAvail <- length(treeIdx)

  if (nTrees == 0L) {
    if (nAvail > 0L) {
      .AlertInfo(
        "Rewinding {.file {treeFile}}: discarding {nAvail} post-checkpoint tree{?s}."
      )
    }
    writeLines(character(0), treeFile)
  } else if (nAvail > nTrees) {
    # Post-checkpoint trees written before SIGKILL: drop them.
    nDropped <- nAvail - nTrees
    .AlertInfo(
      "Rewinding {.file {treeFile}}: discarding {nDropped} post-checkpoint tree{?s}."
    )
    writeLines(lines[treeIdx[seq_len(nTrees)]], treeFile)
  } else if (nAvail == nTrees && length(lines) > nAvail) {
    # File has the expected number of valid trees but also trailing junk
    # (typically a torn final write).  Rewrite so the file is clean.
    writeLines(lines[treeIdx], treeFile)
  } else if (nAvail < nTrees) {
    # Desync: the chain's checkpoint thinks there are more trees on disk than
    # actually exist.  The user's instruction is explicit -- "never end up
    # with a tree from that gen with no corresponding param row" -- which
    # implies the inverse: never end up with a param row whose corresponding
    # tree was lost.  We refuse to silently rewrite the log to match.  Abort.
    cli::cli_abort(c(
      "Tree/log desync detected in {.file {treeFile}}.",
      "x" = "Found {nAvail} valid tree{?s} on disk, but the checkpoint \\
             recorded {nTrees}.",
      "i" = "The chain's param log has rows for trees that are no longer \\
             on disk; resuming would produce a permanently inconsistent \\
             output.  Restore the tree file from backup or restart the run."
    ))
  }

  # Sync invariant: every tree has a corresponding param row.
  # tree_saved_idx * treeEvery is the saved_idx at which the last tree was
  # written, which must not exceed the total saved_idx.
  if (!is.null(logFilePath) && !is.na(saved_idx) && nTrees > 0L) {
    needed <- as.integer(nTrees) * as.integer(treeEvery)
    if (needed > as.integer(saved_idx)) {
      cli::cli_abort(c(
        "Tree/log desync detected for {.file {treeFile}}.",
        "x" = "{nTrees} tree{?s} on disk require >= {needed} param row{?s}, \\
               but the log records only {saved_idx}.",
        "i" = "Companion log: {.file {logFilePath}}.",
        "i" = "The log was truncated below the trees that reference it; \\
               restore from backup or restart the run."
      ))
    }
  }
  invisible(NULL)
}


# Bytes after the last newline: a row cut short when a process was killed
# mid-write. Every row the writers produce ends in a newline.
.TornTailBytes <- function(file) {
  size <- file.size(file)
  if (is.na(size) || size == 0) return(0)
  con <- file(file, "rb")
  on.exit(close(con))
  seek(con, size - 1)
  if (identical(readBin(con, "raw", 1L), as.raw(10L))) return(0)
  seek(con, 0)
  newline <- which(readBin(con, "raw", size) == as.raw(10L))
  # Return:
  size - if (length(newline)) max(newline) else 0
}


# Remove an incomplete final row, so that the next append starts a new line
# rather than extending the torn one.
.DropTornRow <- function(file) {
  torn <- .TornTailBytes(file)
  if (torn > 0) {
    keep <- file.size(file) - torn
    writeBin(readBin(file, "raw", keep), file)
    cli::cli_warn(c(
      "Dropped an incomplete final row ({torn} byte{?s}) from {.file {file}}.",
      "i" = "The write was interrupted, e.g. by a job time limit."
    ))
  }
  invisible(torn)
}


# Truncate a log file to exactly nDataRows data lines (plus header).
# Used on resume to discard samples written after the last checkpoint.
# @keywords internal
.TruncateLogToN <- function(logFile, nDataRows) {
  .DropTornRow(logFile)
  lines <- readLines(logFile, warn = FALSE)
  # Separate header/comment lines from data rows.
  # Move-weight log entries start with "#"; the header starts with "Sample".
  isData <- !startsWith(lines, "#") & !startsWith(lines, "Sample\t")
  dataIdx <- which(isData)
  nData <- length(dataIdx)

  if (nData > nDataRows) {
    # Keep header + comments + first nDataRows data lines
    keepIdx <- c(which(!isData), dataIdx[seq_len(nDataRows)])
    keepIdx <- sort(keepIdx)
    nDropped <- nData - nDataRows
    .AlertInfo(
      "Rewinding {.file {logFile}}: discarding {nDropped} post-checkpoint sample{?s}."
    )
    writeLines(lines[keepIdx], logFile)
  } else if (nData < nDataRows) {
    cli::cli_warn(c(
      "Log file {.file {logFile}} has fewer rows than expected.",
      "i" = "Found {nData} data row{?s}, checkpoint recorded {nDataRows}."
    ))
  }
}


#' Recover partial results from an interrupted run
#'
#' When [RunMkPrime()] is interrupted (e.g. by pressing Escape or Ctrl-C),
#' samples already flushed to disk are preserved in a log file.
#' Call `MkPrimeRecover()` to load those samples into an `MkPosterior`
#' object.
#'
#' With no arguments, `MkPrimeRecover()` looks for temporary log files
#' from the most recent interrupted run in the current session.  Pass
#' `logFile` to recover from named log files (e.g. after restarting R).
#'
#' @param logFile Character.  Base path of the log file(s) written by
#'   [RunMkPrime()].  For multi-run analyses, pass the base name
#'   (e.g. `"hyoliths.log"`); the per-run files `hyoliths_1.log`,
#'   `hyoliths_2.log`, etc. are discovered automatically.  A single
#'   file path is also accepted.
#' @param checkpointFile Character.  Path to the `.ckp` checkpoint file.
#'   If `NULL` (default), derived from `logFile` by replacing the
#'   extension with `.ckp`.  The checkpoint supplies `model` and `mcmc`
#'   metadata; recovery still works without it, but the returned object
#'   will have less metadata.
#'
#' @return An [MkPosterior] object containing the partial samples, or
#'   `NULL` (with a message) if no data is available.
#'
#' @seealso [RunMkPrime()], [ReadMkLog()]
#' @family posterior logs
#' @export
MkPrimeRecover <- function(logFile = NULL, checkpointFile = NULL) {

  # --- Path 1: recover from named log file(s) on disk ---
  if (!is.null(logFile)) {
    logPaths <- if (length(logFile) > 1L) {
      logFile[file.exists(logFile)]
    } else {
      .DiscoverLogFiles(logFile)
    }
    if (!length(logPaths)) {
      .AlertDanger("No log files found for {.file {logFile}}.")
      return(invisible(NULL))
    }

    samples <- tryCatch(
      ReadMkLog(logPaths),
      error = function(e) {
        .AlertDanger(
          "Failed to read log file{?s}: {conditionMessage(e)}"
        )
        return(NULL)
      }
    )

    if (is.null(samples) || nrow(samples) == 0L) {
      nLP <- length(logPaths)
      .AlertWarning(
        "Log {cli::qty(nLP)}file{?s} contain{?s/} no samples \\
         (run may have been interrupted before any were flushed)."
      )
      return(invisible(NULL))
    }

    # Try to load metadata from checkpoint
    ckpFile <- checkpointFile %||% .DerivedCkpFile(logPaths[1])
    ckp <- NULL
    if (file.exists(ckpFile)) {
      ckp <- tryCatch(readRDS(ckpFile), error = function(e) NULL)
    }

    model <- ckp$model
    mcmc  <- ckp$mcmc

    # Trees: prefer the checkpoint's record of where they went; otherwise
    # derive the paths as MkPrimeMCMC() and .TreeFilePaths() would, relative
    # to the log files rather than the run's working directory.
    treeFiles <- ckp$treeFilePaths
    if (is.null(treeFiles) || !all(file.exists(treeFiles))) {
      treeBase <- if (length(logPaths) > 1L) {
        sub("(_\\d+)?\\.[^.]+$", "_trees.nwk", logPaths[1])
      } else {
        sub("\\.[^.]+$", "_trees.nwk", logPaths)
      }
      treeFiles <- .TreeFilePaths(treeBase, length(logPaths))
    }
    runTrees <- lapply(treeFiles, .ReadTreeFile, mcmc$tipLabels)
    trees <- unlist(runTrees, recursive = FALSE) %||% list()
    runThins <- .RecoveredThins(ckp$runs, mcmc, length(logPaths))

    result <- MkPosterior(
      samples    = samples,
      trees      = trees,
      acceptance = numeric(0),
      model      = model,
      data       = NULL,
      mcmc       = mcmc,
      warmup     = mcmc$warmup %||% 0L,
      tuning     = NULL
    )
    result$partial     <- TRUE
    result$nSamples    <- nrow(samples)
    result$stop_reason <- "recovered"
    result$logFile     <- logPaths
    result <- .AddRecoveredRuns(result, logPaths, runTrees, runThins)

    .AlertSuccess(
      "Recovered {nrow(samples)} sample{?s} from \\
       {length(logPaths)} log file{?s}."
    )
    return(result)
  }

  # --- Path 2: recover from session-local temp logs (existing behaviour) ---
  rec <- .mkp_env$recovery
  if (is.null(rec)) {
    .AlertInfo(
      "No interrupted run to recover.
       {.emph Tip: pass {.arg logFile} to recover from a named log file.}"
    )
    return(invisible(NULL))
  }

  # Check that the temp log files still exist
  nFiles <- length(rec$logFiles)
  missing <- !file.exists(rec$logFiles)
  tempFiles <- rec$tempFiles %||% rec$logFiles
  if (all(missing)) {
    .AlertDanger(
      "Temporary log {cli::qty(nFiles)}file{?s} no longer exist{?s/}. \\
       Cannot recover."
    )
    .mkp_env$recovery <- NULL
    return(invisible(NULL))
  }

  if (any(missing)) {
    .AlertWarning(
      "Some log files are missing; recovering from {sum(!missing)} of \\
       {nFiles} run{?s}."
    )
    rec$logFiles <- rec$logFiles[!missing]
  }

  # In-memory trees are in the checkpoint written on interrupt.
  ckpFile <- rec$mcmc$checkpointFile
  ckp <- if (!is.null(ckpFile) && file.exists(ckpFile)) {
    tryCatch(readRDS(ckpFile), error = function(e) NULL)
  }
  runTrees <- lapply(seq_len(nFiles), function(i) {
    run <- if (length(ckp$runs) >= i) ckp$runs[[i]]
    treeFile <- if (length(ckp$treeFilePaths) >= i) ckp$treeFilePaths[[i]]
    trees <- if (is.null(run$tree_samples) && !is.null(treeFile)) {
      .ReadTreeFile(treeFile, rownames(rec$data$matrix))
    } else {
      run$tree_samples[seq_len(run$tree_saved_idx %||% 0L)]
    }
    Filter(Negate(is.null), trees)
  })[!missing]
  runThins <- .RecoveredThins(ckp$runs, rec$mcmc, nFiles)[!missing]

  # Read samples
  samples <- tryCatch(
    ReadMkLog(rec$logFiles),
    error = function(e) {
      .AlertDanger(
        "Failed to read log file{?s}: {conditionMessage(e)}"
      )
      return(NULL)
    }
  )

  if (is.null(samples) || nrow(samples) == 0L) {
    .AlertWarning(
      "Log {cli::qty(length(rec$logFiles))}file{?s} contain{?s/} no samples \\
       (run may have been interrupted before any were flushed)."
    )
    if (isTRUE(rec$isTempLog)) .CleanupTempLogs(tempFiles)
    return(invisible(NULL))
  }

  # Build a minimal MkPosterior
  result <- MkPosterior(
    samples    = samples,
    trees      = unlist(runTrees, recursive = FALSE) %||% list(),
    acceptance = numeric(0),
    model      = rec$model,
    data       = rec$data,
    mcmc       = rec$mcmc,
    warmup     = rec$mcmc$warmup,
    tuning     = NULL
  )
  result$partial    <- TRUE
  result$nSamples   <- nrow(samples)
  result$stop_reason <- "interrupted"
  result <- .AddRecoveredRuns(result, rec$logFiles, runTrees, runThins)

  # A log the user named, or one a checkpoint still needs, is not ours to delete.
  if (isTRUE(rec$isTempLog)) .CleanupTempLogs(tempFiles)

  .AlertSuccess(
    "Recovered {nrow(samples)} sample{?s} from interrupted run."
  )
  result
}


# The checkpoint for a log: `x.ckp` for `x.log` or `x_1.log`, and also for the
# `x_mkp_run.log` or `x_mkp_run_1.log` that RunMkPrime() writes beside a
# checkpoint the user named.
.DerivedCkpFile <- function(logPath) {
  beside <- sub("_mkp_run(_\\d+)?\\.log$", ".ckp", logPath)
  if (beside != logPath && file.exists(beside)) return(beside)
  sub("(_\\d+)?\\.[^.]+$", ".ckp", logPath)
}


# Each run's thin and treeThin, which adapt per run; the job's where the
# checkpoint holds no run.
.RecoveredThins <- function(ckpRuns, mcmc, nRuns) {
  lapply(seq_len(nRuns), function(i) {
    run <- if (length(ckpRuns) >= i) ckpRuns[[i]]
    list(thin = run[["thin"]] %||% mcmc[["thin"]],
         treeThin = run[["treeThin"]] %||% mcmc[["treeThin"]])
  })
}


# Per-run thin metadata and, for more than one run with samples, `per_run`.
.AddRecoveredRuns <- function(result, logPaths, runTrees, runThins) {
  result$thin     <- runThins[[1]]$thin
  result$treeThin <- runThins[[1]]$treeThin
  if (length(logPaths) < 2L) return(result)
  perRun <- lapply(seq_along(logPaths), function(i) {
    s <- tryCatch(ReadMkLog(logPaths[i]), error = function(e) {
      matrix(numeric(0), nrow = 0, ncol = ncol(result$samples))
    })
    c(list(samples = s, trees = runTrees[[i]] %||% list(),
           acceptance = numeric(0), saved_idx = nrow(s)),
      runThins[[i]])
  })
  # Drop runs with no samples (e.g. stale log from a prior attempt)
  hasData <- vapply(perRun, function(r) nrow(r$samples) > 0L, logical(1))
  perRun <- perRun[hasData]
  if (length(perRun) > 1L) {
    result$nRuns   <- length(perRun)
    result$per_run <- perRun
  }
  # Return:
  result
}


# Trees from one Newick stream; an empty list when the file is missing or
# unreadable. `tipLabels` are the names of the run's taxa, which the file may
# hold in altered form.
.ReadTreeFile <- function(treeFile, tipLabels = NULL) {
  if (!file.exists(treeFile)) return(list())
  treeLines <- readLines(treeFile, warn = FALSE)
  treeLines <- treeLines[nzchar(trimws(treeLines))]
  written <- if (!is.null(tipLabels)) .WrittenLabels(tipLabels)
  tryCatch({
    numbered <- .NumberTips(treeLines, written)
    lapply(seq_along(numbered$lines), function(i) {
      tree <- ape::read.tree(text = numbered$lines[i])
      # A torn line parses to NULL.
      if (numbered$known[i] && !is.null(tree)) {
        tree$tip.label <- tipLabels[as.integer(tree$tip.label)]
      }
      tree
    })
  },
    error = function(e) {
      .AlertWarning(
        "Could not parse tree file {.file {treeFile}}: {conditionMessage(e)}"
      )
      list()
    }
  )
}


# Replace each tip label in lines of Newick with its index in `written`, the
# labels from .WrittenLabels().
# Substituting before parsing matters: `ape::read.tree()` drops bracketed text
# and pairs apostrophes across labels. `ape::write.tree()` leaves no structural
# character in a label, so what stands between them is a whole label. A line
# whose labels are not those in `written` is returned as it is, and not
# `known`.
.NumberTips <- function(treeLines, written) {
  if (is.null(written) || !length(treeLines)) {
    return(list(lines = treeLines, known = logical(length(treeLines))))
  }
  at <- gregexpr("(?<=[(,])[^(),:;]+", treeLines, perl = TRUE)
  index <- lapply(regmatches(treeLines, at), match, written)
  known <- lengths(index) == length(written) &
    !vapply(index, anyNA, logical(1))
  numbered <- treeLines
  regmatches(numbered, at) <- lapply(index, as.character)
  # Return:
  list(lines = ifelse(known, numbered, treeLines), known = known)
}

# Taxon names as `ape::write.tree()` writes them. Names that it writes alike,
# or not at all, could not be told apart on reading.
.WrittenLabels <- function(tipLabels) {
  written <- ape::checkLabel(tipLabels)
  alike <- !nzchar(written) | written %in% written[duplicated(written)]
  if (any(alike)) {
    alike <- which(alike)[order(written[alike])]
    cli::cli_abort(c(
      "Some taxon names are lost once written to a Newick tree file.",
      "x" = "Not told apart: {.val {tipLabels[alike]}}.",
      "i" = "Newick files cannot hold spaces, commas, colons, semicolons or \\
             parentheses in names. Rename these taxa, or start a run \\
             with {.code treeFile = FALSE}.",
      "i" = "{.fn ReadMkLog} reads the samples of a run that has finished."
    ))
  }
  # Return:
  written
}


#' Discover per-run log files from a base log path
#'
#' Tries the `_N.log` multi-run naming convention first, then falls back
#' to the exact path.  Returns `NULL` if no files are found.
#' @keywords internal
.DiscoverLogFiles <- function(logFile) {
  # Try multi-run pattern: base_1.ext, base_2.ext, ...
  ext  <- tools::file_ext(logFile)
  base <- tools::file_path_sans_ext(logFile)
  first <- if (nzchar(ext)) paste0(base, "_1.", ext) else paste0(base, "_1")

  if (file.exists(first)) {
    paths <- first
    n <- 2L
    repeat {
      nxt <- if (nzchar(ext)) {
        paste0(base, "_", n, ".", ext)
      } else {
        paste0(base, "_", n)
      }
      if (!file.exists(nxt)) break
      paths <- c(paths, nxt)
      n <- n + 1L
    }
    return(paths)
  }

  # Fall back to exact file
  if (file.exists(logFile)) return(logFile)

  NULL
}


#' Read a MkPrime streaming log file
#'
#' Loads the tab-separated parameter log written by [RunMkPrime()] when
#' `logFile` is set in [MkPrimeMCMC()].  The returned matrix has the same
#' column layout as `MkPosterior$samples` and can be assigned directly:
#'
#' ```r
#' result$samples <- ReadMkLog(result$logFile)
#' summary(result)
#' ```
#'
#' @param logFile Character.  Path to one or more log files.  If a vector of
#'   paths is supplied (e.g. the `$logFile` field of an `MkPosterior` from a
#'   multi-run streaming analysis), the samples are combined row-wise.
#'
#' @return A named numeric matrix with one row per thinned sample.  Column
#'   names match those of `MkPosterior$samples`.  The `Sample` column (MCMC
#'   iteration numbers) is stored as the row-names attribute and is not
#'   included as a data column.
#'
#' @family posterior logs
#' @export
ReadMkLog <- function(logFile) {
  if (length(logFile) > 1L) {
    mats <- lapply(logFile, ReadMkLog)
    return(do.call(rbind, mats))
  }

  if (!file.exists(logFile)) {
    cli::cli_abort("Log file not found: {.file {logFile}}")
  }

  input <- list(file = logFile)
  if (.TornTailBytes(logFile) > 0) {
    cli::cli_warn(c(
      "Ignoring an incomplete final row in {.file {logFile}}.",
      "i" = "The write was interrupted, e.g. by a job time limit."
    ))
    lines <- readLines(logFile, warn = FALSE)
    input <- list(text = lines[-length(lines)])
  }
  dat <- do.call(utils::read.table, c(input, list(
    header = TRUE, sep = "\t", check.names = FALSE, comment.char = "#"
  )))

  if (!"Sample" %in% names(dat)) {
    cli::cli_abort(
      "Log file {.file {logFile}} does not contain a {.col Sample} column."
    )
  }

  samples <- dat[["Sample"]]
  if (any(diff(samples) <= 0)) {
    cli::cli_warn(
      "The {.col Sample} column in {.file {logFile}} is not strictly increasing."
    )
  }

  mat <- as.matrix(dat[, setdiff(names(dat), "Sample"), drop = FALSE])
  rownames(mat) <- as.character(samples)
  mat
}
