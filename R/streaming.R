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


# Every log is named `<base>.log`, and its job's other files after `<base>`,
# so that jobs with different logs share no file. Were any other extension
# dropped, "beta0.5" and "beta0.7" would both give "beta0.ckp".
.LogName <- function(logFile) {
  if (endsWith(logFile, ".log")) logFile else paste0(logFile, ".log")
}

.LogBase <- function(logFile) sub("\\.log$", "", logFile)


# The log, tree and checkpoint files of the job that `logFile` names.
# Earlier versions wrote a log to any name with a dot in it as it stood, and
# dropped its last extension to name the other files. A job that has a
# checkpoint under those names keeps them, so that it can be resumed.
.JobFiles <- function(logFile, checkpointFile = NULL, treeFile = NULL,
                      nRuns = 1L) {
  base <- .LogBase(logFile)
  files <- list(log = .LogName(logFile), tree = paste0(base, "_trees.nwk"),
                ckp = paste0(base, ".ckp"))
  old <- list(log = logFile, tree = .OldName(logFile, "_trees.nwk"),
              ckp = .OldName(logFile, ".ckp"))
  started <- file.exists(files$ckp) &&
    .CkpLog(files$ckp) %in% c(NA, .FileKey(files$log))
  if (files$log != logFile && old$ckp != logFile && !started &&
      !identical(checkpointFile, FALSE)) {
    ckpFile <- checkpointFile %||% old$ckp
    # A resume can rebuild an unreadable checkpoint from those of each run.
    ckpFiles <- c(ckpFile, .CkpFilePaths(ckpFile, max(2L, nRuns)))
    if (file.exists(ckpFile) &&
        .FileKey(logFile) %in% vapply(ckpFiles, .CkpLog, character(1))) {
      .AlertInfo("Using the file names an earlier version of MkPrime gave \\
                  this job: log {.file {old$log}}, checkpoint \\
                  {.file {ckpFile}}.")
      return(old)
    }
    if (any(.IsFile(c(logFile, .LogFilePaths(logFile, 2L))))) {
      cli::cli_warn(c(
        "Not continuing the log {.file {logFile}}, which an earlier version \\
         of MkPrime wrote.",
        "x" = "Found no checkpoint of its job at {.file {ckpFile}}.",
        "i" = "This job will write to {.file {files$log}}."
      ))
    }
  }
  .RefuseSharedFiles(list(
    log = files$log,
    ckp = if (is.null(checkpointFile)) files$ckp,
    tree = if (is.null(treeFile)) files$tree
  ), nRuns)
  # Return:
  files
}


# Stop if the checkpoints beside a job's files show that any is another job's:
# `rep.log` with two runs writes the `rep_1.log` of a job so named, and
# earlier versions gave `beta0.5` the checkpoint of `beta0.log`. `files` holds
# the job's `log`, and its `ckp` and `tree` where they are to be checked.
.RefuseSharedFiles <- function(files, nRuns) {
  logs <- .LogFilePaths(files$log, nRuns)
  runCkps <- if (nRuns > 1L) .CkpFilePaths(files$ckp, nRuns)
  ckps <- as.character(c(files$ckp, runCkps))
  writes <- .FileKey(c(logs, .TreeFilePaths(files$tree, nRuns)))
  bases <- .LogBase(c(files$log, logs))
  beside <- c(paste0(c(bases, sub("_\\d+$", "", bases)), ".ckp"), runCkps)
  for (f in unique(beside)) {
    if (.CkpLog(f) %in% c(NA, .FileKey(files$log))) next
    ckp <- .ReadCkp(f)
    # A run of whatever job last used the checkpoint this one is to replace.
    if (f %in% runCkps && .IsRunCkp(ckp, files$ckp)) next
    taken <- c(ckp$logFilePaths, ckp$treeFilePaths)
    taken <- unique(c(if (any(.SamePath(f, ckps))) f,
                      taken[.FileKey(taken) %in% writes]))
    if (length(taken)) {
      cli::cli_abort(c(
        "{.arg logFile} {.file {files$log}} would overwrite another job's \\
         files.",
        "x" = "{.file {taken}} belong{?s/} to the job that logs to \\
               {.file {ckp$mcmc$logFile}}.",
        "i" = "Choose another {.arg logFile}, or first move that job's files \\
               elsewhere."
      ))
    }
  }
}


# Whether a checkpoint is that of one run of the job whose own is `master`,
# rather than of another job, or a copy of the job's own.
.IsRunCkp <- function(ckp, master) {
  recorded <- ckp$mcmc$checkpointFile
  !is.null(ckp) && length(ckp$runs) < 2L && !isTRUE(ckp$mcmc$nRuns == 1L) &&
    (is.null(recorded) || .FileKey(recorded) == .FileKey(master))
}


# Stop if the checkpoints that parallel runs are to write would replace any
# that is not a run's.
.RefuseTakenRunCkps <- function(mcmc) {
  if (mcmc$nRuns < 2L || !isTRUE(mcmc$nCore > 1L)) return(invisible())
  files <- .CkpFilePaths(mcmc$checkpointFile, mcmc$nRuns)
  taken <- vapply(files, function(f) {
    ckp <- .ReadCkp(f)
    !is.null(ckp) && !.IsRunCkp(ckp, mcmc$checkpointFile)
  }, logical(1))
  if (any(taken)) {
    cli::cli_abort(c(
      "This job's runs would overwrite {.file {files[taken]}}.",
      "x" = "{cli::qty(sum(taken))}{?It is/They are} not from a run of the \
             job that checkpoints to {.file {mcmc$checkpointFile}}.",
      "i" = "Move {cli::qty(sum(taken))}{?it/them} elsewhere, or set \
             {.code nCore = 1}."
    ))
  }
}


# The files that exist beside `file` under the names of numbered runs.
.NumberedFiles <- function(file) {
  if (is.null(file)) return(character(0))
  ext <- tools::file_ext(file)
  base <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1",
               tools::file_path_sans_ext(basename(file)))
  found <- list.files(
    dirname(file),
    paste0("^", base, "_\\d+", if (nzchar(ext)) paste0("\\.", ext), "$")
  )
  run <- as.numeric(sub(".*_(\\d+)(\\.[^.]*)?$", "\\1", found))
  # Return:
  file.path(rep(dirname(file), length(found)), found[order(run)])
}


# Whether a log or tree file holds more than the header a job starts it with.
.HoldsResults <- function(file) {
  if (!.IsFile(file)) return(FALSE)
  lines <- trimws(readLines(file, n = 1000L, warn = FALSE), "right")
  any(nzchar(lines) & !startsWith(lines, "#") & !startsWith(lines, "Sample\t"))
}


# The checkpoint that goes with a job's log, whether or not this job is to
# write one.
.JobCkp <- function(mcmc) {
  mcmc$checkpointFile %||% paste0(.LogBase(mcmc$logFile), ".ckp")
}


# The first sample in a log, which tells its job's from another's; `NA` if
# there is none.
.FirstRow <- function(logFile) {
  lines <- tryCatch(suppressWarnings(readLines(logFile, n = 1000L)),
                    error = function(e) character(0))
  lines[nzchar(lines) & !startsWith(lines, "#") &
          !startsWith(lines, "Sample\t")][1]
}


# Stop if a job that is to start afresh would write over earlier results.
.RefuseOldResults <- function(mcmc, files) {
  kept <- files[vapply(files, .HoldsResults, logical(1))]
  ckpFile <- .JobCkp(mcmc)
  resumable <- .IsFile(ckpFile) &&
    (!is.null(mcmc$checkpointFile) ||
       .CkpLog(ckpFile) %in% .FileKey(mcmc$logFile))
  kept <- c(kept, if (resumable) ckpFile)
  if (length(kept)) {
    cli::cli_abort(c(
      "Starting this job would overwrite the results in {.file {kept}}.",
      "i" = if (resumable || length(.NumberedFiles(ckpFile))) {
        "To continue that job, use {.code ResumeMkPrime(\"{ckpFile}\")}."
      },
      "i" = "To keep {cli::qty(length(kept))}{?it/them}, give this job other \\
             file names. To replace {cli::qty(length(kept))}{?it/them}, set \\
             {.code overwrite = TRUE}."
    ))
  }
}


# Whether each of `files` is among those that `ckp`, read from `ckpFile`,
# records as its job's.
.ListedIn <- function(files, ckp, ckpFile,
                      set = c(ckp$logFilePaths, ckp$treeFilePaths)) {
  startDir <- .RunDirectory(ckp$mcmc$checkpointFile, ckpFile)
  set <- .ForwardSlashes(.AbsolutePath(as.character(set), startDir))
  vapply(files, function(f) any(.SamePath(f, set)), logical(1))
}


# Stop if `overwrite = TRUE` would replace results that are evidently not
# those of the job being replaced, whose checkpoint is `old`.
.RefuseOthersResults <- function(mcmc, writes, old, ckpFile) {
  mine <- .ListedIn(writes, old, ckpFile)
  full <- writes[!mine & vapply(writes, .HoldsResults, logical(1))]

  # A job that keeps its checkpoint where one with this log would by default.
  byName <- paste0(.LogBase(mcmc$logFile), ".ckp")
  other <- if (!.SamePath(byName, ckpFile)) .ReadCkp(byName)
  its <- full[.ListedIn(full, other, byName)]
  # A job starts all of its runs' logs together.
  logs <- .LogFilePaths(mcmc$logFile, mcmc$nRuns)
  first <- .IsFile(utils::head(logs, 2L))
  lone <- if (sum(first) < length(first)) intersect(full, logs[first])

  taken <- c(its, lone)
  if (length(taken)) {
    cli::cli_abort(c(
      "{.code overwrite = TRUE} would replace another job's results in \\
       {.file {unique(taken)}}.",
      "x" = if (length(its)) {
        "That job checkpoints to {.file {byName}}, not {.file {ckpFile}}."
      } else {
        "A job with several runs would also have left \\
         {.file {logs[!first]}}."
      },
      "i" = "Give this job other file names, or first move those files \\
             elsewhere."
    ))
  }
}


# Clear away what is left of the job that this one replaces: its extra runs'
# files, and the checkpoints that could otherwise be merged into this job's.
# Only files that its checkpoint shows to be its own are deleted: any other
# under such a name may be the work of another job.
.DiscardOldJob <- function(mcmc, writes, locks) {
  ckpFile <- .JobCkp(mcmc)
  old <- .ReadCkp(ckpFile)
  keepsCkp <- !is.null(mcmc$checkpointFile)
  if (!keepsCkp &&
      !.ListedIn(mcmc$logFile, old, ckpFile, old$mcmc$logFile)) {
    old <- NULL
  }
  .RefuseOthersResults(mcmc, writes, old, ckpFile)

  logs <- c(mcmc$logFile, .NumberedFiles(mcmc$logFile))
  extra <- c(logs, mcmc$treeFile, .NumberedFiles(mcmc$treeFile))
  extra <- extra[.IsFile(extra)]
  extra <- extra[!vapply(extra, function(f) any(.SamePath(f, writes)),
                         logical(1))]
  itsLog <- vapply(sprintf("%s.ckp", .LogBase(extra)), .CkpLog, character(1))
  own <- itsLog %in% c(NA, .FileKey(mcmc$logFile)) &
    .ListedIn(extra, old, ckpFile)

  # Nothing goes until every lock is held.
  .Lock(extra[own], locks)
  .ClearObeyedCancelFile(mcmc$cancelFile, old$runs)
  if (keepsCkp || !is.null(old)) {
    oldNRuns <- old$mcmc$nRuns %||% 0L
    runCkps <- .CkpFilePaths(ckpFile, max(2L, mcmc$nRuns, oldNRuns))
    ownCkp <- vapply(seq_along(runCkps), function(i) {
      ckp <- .ReadCkp(runCkps[i])
      if (is.null(ckp$mcmc$checkpointFile)) {
        i <= oldNRuns
      } else {
        .IsRunCkp(ckp, ckpFile)
      }
    }, logical(1))
    unlink(c(if (!keepsCkp) ckpFile, runCkps[ownCkp],
             paste0(c(ckpFile, runCkps[ownCkp]), ".tmp")))
  }
  unlink(extra[own])
  if (any(!own)) {
    .AlertInfo("Left {.file {extra[!own]}} in place: no checkpoint shows that \\
                {cli::qty(sum(!own))}{?it belongs/they belong} to the job \\
                being replaced.")
  }
  invisible()
}


# The name of the log that a checkpoint's job was given; `NA` if none can be
# read.
.CkpLog <- function(ckpFile) {
  logFile <- .ReadCkp(ckpFile)$mcmc$logFile
  if (is.null(logFile)) NA_character_ else .FileKey(logFile)
}

# `logFile` with its last extension, whatever it is, replaced by `suffix`;
# unchanged if it has none.
.OldName <- function(logFile, suffix) sub("\\.[^./\\\\]+$", suffix, logFile)

.IsFile <- function(path) file.exists(path) & !dir.exists(path)

# A file's name without its directory, for comparison with the names that a
# checkpoint recorded, perhaps on another system.
.FileKey <- function(path) {
  key <- basename(.ForwardSlashes(as.character(path)))
  if (.Platform$OS.type == "windows") tolower(key) else key
}

# A checkpoint's contents, or `NULL` if it cannot be read.
.ReadCkp <- function(ckpFile) {
  if (!.IsFile(ckpFile)) return(NULL)
  tryCatch(as.list(suppressWarnings(readRDS(ckpFile))),
           error = function(e) NULL)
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
  .AppendText(paste0(lines, "\n", collapse = ""), logFile)
}


# Seconds to wait between attempts to write to a file that another program,
# such as a spreadsheet or a sync client, has locked.
.kWriteWaits <- c(0.1, 0.4, 1, 2, 4, 8)

# Append `text` to `file`, which must exist. An attempt that fails may still
# have written some of it, so the next writes only the rest; how much is
# judged from the file's size, and nothing is written while that is unknown.
.AppendText <- function(text, file, waits = .kWriteWaits,
                        Write = .AppendBytes) {
  bytes <- charToRaw(enc2native(text))
  start <- NA
  Written <- function() {
    size <- file.size(file)
    if (is.na(start)) start <<- size
    size - start
  }
  for (wait in c(0, waits)) {
    Sys.sleep(wait)
    written <- Written()
    if (is.na(written)) next
    if (written < 0) break
    if (written < length(bytes)) {
      rest <- bytes[seq.int(written + 1, length(bytes))]
      tryCatch(suppressWarnings(Write(rest, file)), error = function(e) NULL)
      written <- Written()
    }
    if (!is.na(written) && written >= length(bytes)) return(invisible())
  }
  cli::cli_abort(c(
    "Could not write to {.file {file}}.",
    "i" = "Another program may have it open or have changed it, or the disk \\
           may be full.",
    "i" = "The job's last checkpoint, if it keeps one, is sound: resume from \\
           it once the file can be written."
  ))
}

.AppendBytes <- function(bytes, file) {
  con <- file(file, "ab")
  on.exit(close(con))
  writeBin(bytes, con)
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
# @param rewind   If `FALSE`, only check the file.
# @keywords internal
.TruncateTreeToN <- function(treeFile, nTrees,
                             logFilePath = NULL,
                             saved_idx   = NA_integer_,
                             treeEvery   = 1L,
                             rewind      = TRUE) {
  if (is.null(treeFile) || !file.exists(treeFile)) return(invisible(NULL))
  lines <- readLines(treeFile, warn = FALSE)
  isTree <- nzchar(trimws(lines)) &
            grepl("\\);\\s*$", lines, perl = TRUE)
  treeIdx <- which(isTree)
  nAvail <- length(treeIdx)

  if (nAvail < nTrees) {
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

  # Drop post-checkpoint trees, and any torn final write.
  if (rewind && (length(lines) > nTrees || .TornTailBytes(treeFile) > 0)) {
    nDropped <- nAvail - nTrees
    if (nDropped > 0L) {
      .AlertInfo("Rewinding {.file {treeFile}}: discarding {nDropped} \\
                  post-checkpoint tree{?s}.")
    }
    .ReplaceFile(treeFile, lines[treeIdx[seq_len(nTrees)]])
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


# Replace the contents of `file` with `content`: lines, or raw bytes. The new
# version is complete on disk before it takes the old one's place, so a
# process killed at any point leaves one or the other.
.ReplaceFile <- function(file, content) {
  # Renaming over a symbolic link would replace the link, not its target.
  file <- normalizePath(file, "/")
  tmpFile <- paste0(file, ".tmp")
  # A full disk need not raise an error, so check the size.
  written <- tryCatch(suppressWarnings({
    if (is.raw(content)) {
      size <- length(content)
      writeBin(content, tmpFile)
    } else {
      size <- sum(nchar(content, "bytes") + 1)
      con <- file(tmpFile, "wb")
      tryCatch(writeLines(content, con, useBytes = TRUE),
               finally = close(con))
    }
    file.size(tmpFile) == size
  }), error = function(e) FALSE)
  # On Windows a program that is reading the file, perhaps only for a moment,
  # blocks the rename.
  for (wait in if (written) c(0, 0.1, 0.5, 1)) {
    Sys.sleep(wait)
    if (suppressWarnings(file.rename(tmpFile, file))) return(invisible())
  }
  unlink(tmpFile)
  cli::cli_abort(c(
    "Could not replace {.file {file}}, which is unchanged.",
    "i" = "Check that its directory can be written to and has space, and \\
           that no other program has the file open."
  ))
}


.WarnTornRow <- function(file, torn) {
  cli::cli_warn(c(
    "Dropped an incomplete final row ({torn} byte{?s}) from {.file {file}}.",
    "i" = "The write was interrupted, e.g. by a job time limit."
  ))
}

# Remove an incomplete final row, so that the next append starts a new line
# rather than extending the torn one.
.DropTornRow <- function(file) {
  torn <- .TornTailBytes(file)
  if (torn > 0) {
    .ReplaceFile(file, readBin(file, "raw", file.size(file) - torn))
    .WarnTornRow(file, torn)
  }
  invisible(torn)
}


# Truncate a log file to exactly nDataRows data lines (plus header).
# Used on resume to discard samples written after the last checkpoint. A log
# with fewer has lost samples the checkpoint counts, and is left as it is.
#
# A run logs its move weights as it starts sampling, so one whose checkpoint
# predates that (`sampling = FALSE`) will log them again. `header` is given to
# a log that has lost its own. `rewind = FALSE` only checks the log, whose
# first sample must be `firstRow`, if that was recorded.
# @keywords internal
.TruncateLogToN <- function(logFile, nDataRows, sampling = TRUE,
                            header = NULL, rewind = TRUE,
                            firstRow = NULL) {
  torn <- .TornTailBytes(logFile)
  lines <- readLines(logFile, warn = FALSE)
  if (torn > 0) lines <- lines[-length(lines)]
  # Move-weight log entries start with "#"; the header starts with "Sample".
  isNote <- startsWith(lines, "#")
  isHeader <- startsWith(lines, "Sample\t")
  isData <- !isNote & !isHeader
  nData <- sum(isData)

  if (nData > 0L && !is.null(firstRow) &&
      !identical(lines[isData][1], firstRow)) {
    cli::cli_abort(c(
      "The samples in {.file {logFile}} are not this job's.",
      "x" = "The first differs from the one that the checkpoint recorded: \\
             another job may have replaced the file.",
      "i" = "Restore the file. Or, to continue from the checkpoint without \\
             its earlier samples, move the file elsewhere."
    ))
  }
  if (nData < nDataRows) {
    cli::cli_abort(c(
      "Log file {.file {logFile}} has lost samples.",
      "x" = "Found {nData} row{?s}, but the checkpoint recorded {nDataRows}.",
      "i" = "Restore the file. Or, to continue from the checkpoint without \\
             its earlier samples, move the file elsewhere."
    ))
  }
  if (!rewind) return(invisible())

  nDropped <- nData - nDataRows
  if (nDropped > 0) {
    .AlertInfo("Rewinding {.file {logFile}}: discarding {nDropped} \\
                post-checkpoint sample{?s}.")
  }
  keep <- (!isData | cumsum(isData) <= nDataRows) &
    (!isNote | sampling | nDataRows > 0)
  if (any(isHeader)) header <- NULL
  if (torn > 0 || !all(keep) || !is.null(header)) {
    .ReplaceFile(logFile, c(header, lines[keep]))
  }
  if (torn > 0) .WarnTornRow(logFile, torn)
  invisible()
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
#'   If `NULL` (default), the checkpoint named after `logFile` is used,
#'   if it lists the logs being read.  The checkpoint supplies `model` and
#'   `mcmc` metadata; recovery still works without it, but the returned
#'   object will have less metadata.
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
      .DiscoverLogFiles(logFile, checkpointFile)
    }
    if (!length(logPaths)) {
      .AlertDanger("No log files found for {.file {logFile}}.")
      return(invisible(NULL))
    }

    # Try to load metadata from checkpoint
    ckpFile <- checkpointFile %||% .DerivedCkpFile(logPaths[1], function(f) {
      ckp <- .ReadCkp(f)
      !is.null(ckp) && !anyNA(.CkpRunIndex(ckp, logPaths))
    })
    ckp <- .ReadCkp(ckpFile)
    if (is.null(checkpointFile) && anyNA(.CkpRunIndex(ckp, logPaths))) {
      ckp <- NULL
    }
    model <- ckp$model
    mcmc  <- ckp$mcmc
    if (length(logFile) == 1L) .NoteOtherLogs(logFile, logPaths, ckp)

    # Pair each log with its trees and thin before dropping any run.
    treeFiles <- .RecoveredTreeFiles(logPaths, ckp, ckpFile)
    runThins <- .RecoveredThins(ckp$runs[.CkpRunIndex(ckp, logPaths)], mcmc,
                                length(logPaths))
    runSamples <- .ReadRunLogs(logPaths)
    read <- !vapply(runSamples, is.null, logical(1))
    logPaths <- logPaths[read]
    treeFiles <- treeFiles[read]
    runThins <- runThins[read]
    runSamples <- runSamples[read]

    samples <- .PoolSamples(runSamples)
    if (is.null(samples)) return(invisible(NULL))
    if (nrow(samples) == 0L) {
      nLP <- length(logPaths)
      .AlertWarning(
        "Log {cli::qty(nLP)}file{?s} contain{?s/} no samples \\
         (run may have been interrupted before any were flushed)."
      )
      return(invisible(NULL))
    }

    runTrees <- lapply(treeFiles, .ReadTreeFile, mcmc$tipLabels)
    trees <- unlist(runTrees, recursive = FALSE) %||% list()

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
    result <- .AddRecoveredRuns(result, runSamples, runTrees, runThins)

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
    treeFiles <- ckp$treeFilePaths %||% rec$treeFiles
    treeFile <- if (length(treeFiles) >= i) treeFiles[[i]]
    trees <- if (is.null(run$tree_samples) && !is.null(treeFile)) {
      .ReadTreeFile(treeFile, rownames(rec$data$matrix))
    } else {
      run$tree_samples[seq_len(run$tree_saved_idx %||% 0L)]
    }
    Filter(Negate(is.null), trees)
  })[!missing]
  runThins <- .RecoveredThins(ckp$runs, rec$mcmc, nFiles)[!missing]

  # Read samples
  runSamples <- .ReadRunLogs(rec$logFiles)
  read <- !vapply(runSamples, is.null, logical(1))
  # A log that holds something we cannot read is kept, for the user to repair.
  tempFiles <- setdiff(tempFiles,
                       rec$logFiles[!read & file.size(rec$logFiles) > 0])
  runTrees <- runTrees[read]
  runThins <- runThins[read]
  runSamples <- runSamples[read]

  samples <- .PoolSamples(runSamples)
  if (is.null(samples)) return(invisible(NULL))
  if (nrow(samples) == 0L) {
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
  result <- .AddRecoveredRuns(result, runSamples, runTrees, runThins)

  # A log the user named, or one a checkpoint still needs, is not ours to delete.
  if (isTRUE(rec$isTempLog)) .CleanupTempLogs(tempFiles)

  .AlertSuccess(
    "Recovered {nrow(samples)} sample{?s} from interrupted run."
  )
  result
}


# The checkpoint for a log: the first to satisfy `Is` among `x.ckp` for
# `x.log`; `x_1.ckp` and `x.ckp` for `x_1.log`; and `x.ckp` for the
# `x_mkp_run.log` or `x_mkp_run_1.log` that RunMkPrime() writes beside a
# checkpoint the user named.
.DerivedCkpFile <- function(logPath, Is = file.exists) {
  base <- .LogBase(logPath)
  job <- paste0(sub("_\\d+$", "", base), ".ckp")
  options <- c(
    sub("_mkp_run(_\\d+)?$", ".ckp", base),
    paste0(base, ".ckp"),
    job,
    if (base == logPath) {
      .OldName(c(logPath, sub("_\\d+(\\.[^.]+)$", "\\1", logPath)), ".ckp")
    }
  )
  # Return:
  Find(Is, options[endsWith(options, ".ckp")]) %||% job
}


# Each log's position among a checkpoint's runs; `NA` if it is not listed, or
# if logs of one name from several directories leave it unclear which is. A
# checkpoint that lists no logs has only its name to go by.
.CkpRunIndex <- function(ckp, logPaths) {
  if (is.null(ckp$logFilePaths)) return(seq_along(logPaths))
  run <- match(.FileKey(logPaths), .FileKey(ckp$logFilePaths))
  run[run %in% run[duplicated(run)]] <- NA
  run
}


# The file holding the trees that go with each log; "" where there is none.
# A checkpoint records where its job wrote. A log found elsewhere is from a
# copy of the job, or one that has moved, and so must its trees be: those at
# the recorded place may belong to a run that has gone further.
.RecoveredTreeFiles <- function(logPaths, ckp, ckpFile) {
  run <- .CkpRunIndex(ckp, logPaths)
  if (is.null(ckp$mcmc) || anyNA(run)) {
    return(vapply(logPaths, .DerivedTreeFile, character(1),
                  isRun = length(logPaths) > 1L, USE.NAMES = FALSE))
  }
  logs <- ckp$logFilePaths %||% logPaths
  trees <- ckp$treeFilePaths %||%
    .TreeFilePaths(ckp$mcmc$treeFile, length(logs))
  if (is.null(trees)) return(character(length(logPaths)))

  runDir <- .RunDirectory(ckp$mcmc$checkpointFile, ckpFile)
  Recorded <- function(path) .ForwardSlashes(.AbsolutePath(path, runDir))
  logs <- Recorded(logs)[run]
  trees <- Recorded(trees)[run]
  # Where a file went if it was copied along with the checkpoint.
  WithCkp <- function(path) {
    if (is.null(ckp$mcmc$checkpointFile)) return(path)
    .RebasePath(path, dirname(Recorded(ckp$mcmc$checkpointFile)),
                dirname(.AbsolutePath(ckpFile)))
  }
  found <- trees
  for (i in which(!.SamePath(logs, logPaths))) {
    beside <- c(
      .RebasePath(trees[i], dirname(logs[i]),
                  dirname(.AbsolutePath(logPaths[i]))),
      if (.SamePath(WithCkp(logs[i]), logPaths[i])) WithCkp(trees[i])
    )
    own <- file.exists(beside) & !.SamePath(beside, trees[i])
    found[i] <- c(beside[own], "")[1]
  }
  lost <- !nzchar(found)
  if (any(lost)) {
    cli::cli_warn(c(
      "Recovering {.file {logPaths[lost]}} without trees.",
      "x" = "Found no copy of {.file {trees[lost]}} beside \\
             {cli::qty(sum(lost))}{?it/them}."
    ))
  }
  # Return:
  found
}


# The tree file that goes with a log, going by its name alone: for `x_1.log`,
# `x_trees_1.nwk` if it is one run of the job `x`, or `x_1_trees.nwk`.
.DerivedTreeFile <- function(logPath, isRun) {
  base <- .LogBase(logPath)
  options <- c(paste0(base, "_trees.nwk"),
               if (grepl("_\\d+$", base)) {
                 sub("_(\\d+)$", "_trees_\\1.nwk", base)
               })
  if (isRun) options <- rev(options)
  found <- options[file.exists(options)]
  if (length(found)) return(found[1])

  # Earlier versions could give two jobs the same tree file.
  old <- c(.OldName(logPath, "_trees.nwk"),
           sub("_(\\d+)\\.[^.]+$", "_trees_\\1.nwk", logPath))
  old <- old[base == logPath & old != logPath & file.exists(old)]
  if (length(old)) {
    cli::cli_warn(c(
      "Recovering {.file {logPath}} without trees.",
      "x" = "Without its checkpoint, {.file {old}} cannot be told from \\
             another job's trees."
    ))
  }
  # Return:
  ""
}


# Each log's samples; `NULL`, with a warning, for one that cannot be read.
.ReadRunLogs <- function(logPaths) {
  lapply(logPaths, function(f) {
    tryCatch(ReadMkLog(f), error = function(e) {
      cli::cli_warn(c("Could not read log file {.file {f}}.",
                      "x" = "{conditionMessage(e)}"))
      NULL
    })
  })
}


.PoolSamples <- function(runSamples) {
  tryCatch(do.call(rbind, runSamples), error = function(e) {
    .AlertDanger("Failed to read log files as one job: {conditionMessage(e)}")
    NULL
  })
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
.AddRecoveredRuns <- function(result, runSamples, runTrees, runThins) {
  result$thin     <- runThins[[1]]$thin
  result$treeThin <- runThins[[1]]$treeThin
  if (length(runSamples) < 2L) return(result)
  perRun <- lapply(seq_along(runSamples), function(i) {
    s <- runSamples[[i]]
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


# The logs that `logFile` could name, by group: that file, as given or with
# the `.log` that MkPrimeMCMC() adds, then the numbered logs of up to `nRuns`
# runs.
.LogsNamed <- function(logFile, nRuns = 1L) {
  lapply(unique(c(logFile, .LogName(logFile))), function(f) {
    c(f, .LogFilePaths(f, max(2L, nRuns)))
  })
}


#' Discover the log files of the job named by a base log path
#'
#' Prefers the logs that the job's checkpoint lists, then the exact path, then
#' the `_N.log` multi-run naming convention.  Returns `NULL` if no files are
#' found.
#' @keywords internal
.DiscoverLogFiles <- function(logFile, checkpointFile = NULL) {
  Listed <- function(ckpFile) {
    ckp <- .ReadCkp(ckpFile)
    nRuns <- max(length(ckp$logFilePaths), ckp$mcmc$nRuns)
    logs <- unlist(.LogsNamed(logFile, nRuns))
    logs[.FileKey(logs) %in% .FileKey(ckp$logFilePaths) & .IsFile(logs)]
  }
  for (name in unique(c(logFile, .LogName(logFile)))) {
    logs <- Listed(checkpointFile %||% .DerivedCkpFile(name, function(f) {
      length(Listed(f)) > 0L
    }))
    if (length(logs)) return(logs)
  }

  for (logs in .LogsNamed(logFile)) {
    if (.IsFile(logs[1])) return(logs[1])
    nRuns <- 2L
    while (.IsFile(.LogFilePaths(logs[1], nRuns)[nRuns])) nRuns <- nRuns + 1L
    numbered <- .LogFilePaths(logs[1], nRuns)
    numbered <- numbered[.IsFile(numbered)]
    if (length(numbered)) return(numbered)
  }
  NULL
}


# Say which logs of the same name are being passed over, and which of the
# job's are lost.
.NoteOtherLogs <- function(logFile, logPaths, ckp) {
  key <- .FileKey(logPaths)
  lost <- ckp$logFilePaths[!.FileKey(ckp$logFilePaths) %in% key]
  if (length(lost) && !any(.FileKey(c(logFile, .LogName(logFile))) %in% key)) {
    cli::cli_warn(c(
      "Recovering only {length(logPaths)} of the job's \\
       {length(ckp$logFilePaths)} runs.",
      "x" = "Cannot find {.file {basename(lost)}} beside \\
             {.file {logPaths[1]}}."
    ))
  }
  logs <- unlist(.LogsNamed(logFile))
  others <- setdiff(logs[.IsFile(logs)], logPaths)
  if (length(others)) {
    .AlertInfo("Reading {.file {logPaths}}, not {.file {others}}. To read \\
                other files, list them in {.arg logFile}.")
  }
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
