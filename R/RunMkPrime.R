# Main MCMC entry point for MkPrime
#
# Phase 3: single chain, fixed topology, R-side loop.
# Phase 4: topology moves (NNI, SPR) via mutable state$tree.
# Phase 5: parallel tempering, independent runs, convergence, stopping.

#' Run Bayesian MCMC under the MkPrime model
#'
#' Metropolis-Hastings MCMC sampling tree topology, branch lengths, model
#' parameters, and per-character k' (for transformational characters).
#' Supports parallel tempering with a geometric temperature ladder,
#' multiple independent runs, convergence monitoring, and early stopping.
#'
#' @param data A `phyDat` object or `MkPrimeData` object.
#' @param tree `phylo` object giving the starting tree, or `NULL` to start
#'   from `TreeSearch::AdditionTree()` (a neighbour-joining tree if
#'   \pkg{TreeSearch} is absent); polytomies are resolved at random, with a
#'   warning, and missing edge lengths are set equal, summing to three times
#'   `expSteps` (see [MkPrimeModel()]) but no shorter than 0.1 each.
#' @param neomorphic,knownStates Passed to [MkPrimeData()] if `data` is
#'   a `phyDat` object.
#' @param model An `MkPrimeModel` object, or `NULL` for defaults.
#' @param mcmc An `MkPrimeMCMC` object, or `NULL` for defaults.
#'   When `NULL`, any additional arguments in `...` are forwarded to
#'   [MkPrimeMCMC()], so MCMC options can be passed inline without
#'   constructing a separate object.
#' @param fixTopology Logical. If `TRUE`, tree topology is fixed (Phase 3
#'   behaviour). Default `FALSE` enables NNI and SPR topology proposals.
#' @param overwrite Logical. If `FALSE` (the default) and
#'   `mcmc$checkpointFile` points to an existing file, the run is
#'   automatically resumed from that checkpoint, with any `mcmc` or `...`
#'   options passed on to [ResumeMkPrime()].
#'   Without a checkpoint, a log or tree file that already holds results is
#'   an error. Set to `TRUE` to discard the existing job and start fresh.
#' @param partition Optional integer vector of length `mkd$nChar` (after
#'   invariant-character drop, but before `coding = "informative"` drops
#'   uninformative characters) assigning each character to a user class.
#'   Values must form a contiguous range `1:nClasses`. `NULL` (the default)
#'   routes through the unchanged legacy code path; see the §7a bit-identity
#'   contract in `NOTES/partition-api-plan.md`.
#'   With neomorphic characters, `rate_neo` sets the neomorphic share of the
#'   rate exactly as without a partition, and class rates act on top of it,
#'   rescaled so that the rate averaged over characters remains 1.
#'   `rate_neo` is held at 1 unless the data contain both neomorphic and
#'   other characters, as it cannot then affect the likelihood.
#' @param initValues Named list giving starting values for any of
#'   `tree_length`, `rel_br_lengths` (one per row of `tree$edge`),
#'   `rate_loss`, `rate_log_sd`, `rate_neo` and `kPrime`, applied to every
#'   chain of every run; `NULL` uses the defaults, and a resume ignores
#'   them, with a warning.
#' @param unlink Character vector of model-component tokens to unlink
#'   across classes. Layer 1 honours `"shape"` (per-class `rate_log_sd`) and
#'   `"ratemultiplier"` (char-weighted mean-1 Dirichlet on class rates).
#'   Layer 2 will add `"brlens"` (per-class branch lengths under a shared
#'   topology). Tokens match case-insensitively with partial-prefix
#'   resolution (warns on prefix; errors on ambiguous prefix or unknown
#'   token with an `agrep`-driven "did you mean" suggestion). Ignored, with
#'   a warning, when `partition` is `NULL` or `nClasses == 1`.
#' @param verbosity Integer from `0` (silent) to `2` (tuning diagnostics)
#'   controlling console output for the duration of the call; see
#'   [MkPrimeVerbosity()].
#' @param ... Additional arguments forwarded to [MkPrimeMCMC()]. Allows
#'   passing MCMC configuration inline (e.g. `nIter`, `logFile`, `nChains`)
#'   without constructing a separate object. Cannot be combined with an
#'   explicit `mcmc` argument.
#'
#' @return An `MkPosterior` object. Each run adapts its move schedule
#'   independently, so `$moveWeights` holds run 1's frozen schedule;
#'   `$runMoveWeights` lists every run's. `$stop_reason` says why the job
#'   stopped; with `nRuns > 1`, each `$per_run` entry's `stop_reason` says why
#'   that run did, and is `"cancelled"` for a parallel run stopped by the
#'   job's own decision. A run stops with `"too_short"`, and a warning, when
#'   a tuning round cannot end before `nIter`, and with `"single_topology"`
#'   when stuck on one topology (see [MkPrimeMCMC()]); a parallel job stops
#'   with `"too_few_runs"` when so many workers have failed that `maxRhat`
#'   cannot be judged and nothing else would end it. `$dropped_runs` lists the
#'   runs missing from the result, and why. `$acceptance`, and with
#'   `nChains > 1` `$chain_acceptance`, give each move's acceptance rate over
#'   the Sample phase alone.
#'
#' @section Inline MCMC options:
#'
#' For quick runs, pass MCMC options directly:
#'
#' ```r
#' result <- RunMkPrime(data, nIter = 10000, nRuns = 1L)
#' ```
#'
#' For complex configurations, construct the object explicitly:
#'
#' ```r
#' mcmc <- MkPrimeMCMC(nRuns = 2, nChains = 4, minEss = 200)
#' result <- RunMkPrime(data, mcmc = mcmc)
#' ```
#'
#' @section Parallel independent runs:
#'
#' Set `nCore` (in [MkPrimeMCMC()]) to dispatch multiple independent runs
#' as parallel background R processes via [callr::r_bg()].
#'
#' ```r
#' # Workstation: 4 cores, 4 independent runs
#' result <- RunMkPrime(data, tree, nRuns = 4L, nCore = 4L)
#'
#' # Or set via global option (TreeDist-style):
#' options(mc.cores = 4L)
#' result <- RunMkPrime(data, tree, nRuns = 4L)
#' ```
#'
#' With `maxRhat` and more runs than cores, runs take turns: one that has
#' sampled for its turn (at least five `pollInterval`s) returns to the queue,
#' so that every run can be compared.
#'
#' If a worker fails, its run is dropped with a warning, and convergence is
#' judged on the runs that remain. `maxRhat` needs two: with fewer, the job
#' carries on to `nIter` or `maxTime`, or stops if it has neither. A resume
#' launches dropped runs again.
#'
#' ## HPC usage
#'
#' Submit one R job per node from your scheduler (SLURM/PBS/LSF) and set
#' `nCore` to the number of cores allocated per node. R-side dispatch to a
#' remote scheduler is not supported.
#'
#' For long runs, set `checkpointFile` so the job can be resumed if it
#' times out, and set `logFile` to a path on the local node's filesystem.
#'
#' @section Locks:
#'
#' While a job runs, a folder such as `run.log.lock` beside each log, tree file
#' and checkpoint that it was asked to write keeps other processes from writing
#' to that file. One left by a process that was killed is replaced, with a
#' message, by the next call on the same computer. Another computer cannot tell
#' whether that process has ended, so a cluster job requeued on another node
#' stops with an error that names the folders to delete.
#'
#' @seealso Summarise and diagnose with [ConvergenceDiagnostics()], [AutoBurnin()],
#'   [SetBurnin()] and [TreeESS()]; read streamed logs with [ReadMkLog()] and
#'   [MkPrimeRecover()]; plot with [MkpTracePlot()]; estimate marginal
#'   likelihood with [mkp_stepping_stone()]; continue a run with
#'   [ResumeMkPrime()].
#' @family running analyses
#' @export
RunMkPrime <- function(data, tree = NULL,
                       neomorphic = integer(0),
                       knownStates = integer(0),
                       model = NULL,
                       mcmc = NULL,
                       fixTopology = FALSE,
                       overwrite = FALSE,
                       partition = NULL,
                       initValues = NULL,
                       unlink = character(0),
                       verbosity = MkPrimeVerbosity(),
                       ...) {

  oldOpts <- options(MkPrime.verbosity = .CheckVerbosity(verbosity))
  on.exit(options(oldOpts), add = TRUE)

  # --- Build or validate MCMC config ---
  dots <- list(...)
  if (length(dots) > 0L && !is.null(mcmc)) {
    cli::cli_abort(c(
      "Supply MCMC options via {.arg mcmc} or {.code ...}, not both.",
      "i" = "Either pass {.code mcmc = MkPrimeMCMC(...)}, or pass \\
            MCMC arguments directly (e.g. {.code nIter = 50000})."
    ))
  }
  requested <- if (!is.null(mcmc)) mcmc
  if (is.null(mcmc)) {
    mcmc <- do.call(MkPrimeMCMC, dots)
    mcmcArgs <- names(formals(MkPrimeMCMC))
    requested <- mcmc[mcmcArgs[pmatch(names(dots), mcmcArgs)]]
  }

  # A saved `mcmc`, or one made in another directory, was not checked against
  # the files that are there now; one whose `logFile` was set by hand names no
  # checkpoint, though the user has not refused one.
  if (!is.null(mcmc$logFile)) {
    if (!isTRUE(mcmc$noCheckpoint)) mcmc$checkpointFile <- .JobCkp(mcmc)
    .RefuseSharedFiles(list(log = mcmc$logFile, ckp = mcmc$checkpointFile,
                            tree = mcmc$treeFile), mcmc$nRuns)
  }

  # --- Auto-resume from checkpoint ---
  cpFile <- mcmc$checkpointFile
  if (!overwrite && !is.null(cpFile) && file.exists(cpFile)) {
    .AlertInfo("Resuming from checkpoint {.file {cpFile}}.")
    .WarnIgnoredResumeArgs(cpFile, data, neomorphic, knownStates, partition,
                           unlink, fixTopology, initValues)
    return(ResumeMkPrime(
      checkpointFile = cpFile,
      data = data,
      tree = tree,
      neomorphic = neomorphic,
      knownStates = knownStates,
      model = model,
      mcmc = requested
    ))
  }

  # Discard any temp logs from a previously interrupted run that the

  # user chose not to recover.
  .CleanupStaleTempLogs()

  # --- Input processing ---
  if (inherits(data, "MkPrimeData")) {
    mkd <- data
  } else {
    mkd <- MkPrimeData(data, neomorphic = neomorphic,
                       knownStates = knownStates)
  }
  if (identical(model$coding, "informative")) {
    if (!is.null(partition)) {
      partition <- .SubsetInformativePartition(partition, mkd)
    }
    mkd <- .DropUninformable(mkd)
  }

  # --- Partition API (Layer 1 plumbing; see NOTES/partition-api-plan.md) ---
  # Validation and silent coercion happen here so any error is raised before
  # the expensive tree/MCMC setup runs. When partition is NULL (the default)
  # the next call is a no-op and execution falls through to the unchanged
  # legacy code path (§7a bit-identity contract).
  partitionSpec <- .ValidatePartitionArgs(partition, unlink, mkd)
  .RequirePartitionImplemented(partitionSpec)
  .RequireMarginalKSupported(model, mkd, partitionSpec)
  .WarnConfoundedRateNeo(partitionSpec, mkd)

  # Persisted with the checkpoint, so a resume rebuilds the move set the run
  # was using rather than the default one. `mcmc` is what .SaveCheckpoint()
  # writes wholesale, which reaches every save site without an extra argument.
  mcmc$fixTopology <- isTRUE(fixTopology)
  mcmc$initValues <- initValues
  mcmc$partitionSpec <- partitionSpec
  mcmc$dataFingerprint <- .DataFingerprint(mkd)
  mcmc$tipLabels <- rownames(mkd$matrix)

  # When a user partition is supplied, rebuild mkd$partitions with classIdx
  # populated for each PartInfo. The C++ McmcData uses classIdx to map each
  # partition to its user class; without this, nClasses stays 1 regardless.
  # When partition = NULL, mkd$partitions is left unchanged (§7a contract).
  if (!is.null(partitionSpec$partition)) {
    mkd$partitions <- .BuildPartitions(mkd, partition = partitionSpec$partition)
  }

  if (is.null(model)) model <- MkPrimeModel()
  # mcmc already defaulted above (before auto-resume check)

  model <- .FinalizeModel(model, NULL, mkd)

  if (is.null(tree)) {
    startInput <- if (inherits(data, "phyDat")) data else mkd$phyDat
    if (requireNamespace("TreeSearch", quietly = TRUE)) {
      tree <- TreeSearch::AdditionTree(startInput)
      .AlertInfo(
        "No starting tree supplied; using greedy parsimony addition tree.")
    } else {
      tree <- TreeTools::NJTree(startInput)
      .AlertInfo(c(
        "No starting tree supplied; using neighbour-joining tree.",
        "i" = "Install {.pkg TreeSearch} to use the preferred parsimony \\
               addition tree."))
    }
  }

  relGiven <- is.list(initValues) && !is.null(initValues$rel_br_lengths)
  if (relGiven && inherits(tree, "phylo")) {
    tree <- .WithRelBrLengths(tree, initValues$rel_br_lengths, model$expSteps)
  }
  tree <- .PrepareStartTree(tree, mkd, model$expSteps)
  # Read back in the prepared edge order, which every run's start shares.
  if (relGiven) {
    initValues$rel_br_lengths <- tree$edge.length / sum(tree$edge.length)
  }
  nEdge <- nrow(tree$edge)
  tipLabels <- rownames(mkd$matrix)
  if (!is.null(mcmc$treeFile)) .WrittenLabels(tipLabels)

  hasNeo <- any(mkd$type == "neomorphic")
  transIdx <- which(mkd$type == "transformational")
  nTrans <- length(transIdx)

  qHet <- isTRUE(model$qHeterogeneity)
  moves <- .BuildMovesPartitioned(nEdge, nTrans, hasNeo, mcmc,
                       partitionSpec = partitionSpec,
                       fixTopology = fixTopology,
                       kPrimePrior = model$kPrimePrior %||% "geometric",
                       qHeterogeneity = qHet,
                       joint2d = isTRUE(mcmc$joint2d),
                       priorOnClassRateLogSd =
                         model$priorOnClassRateLogSd,
                       likelihoodMode = model$likelihoodMode %||% "sampled_k",
                       rateNeoLive = .RateNeoLive(mkd))
  moves <- .WithExtensionMoves(moves, model)
  .CheckPinNames(mcmc$moveWeights, moves)

  # Fail before any run starts, rather than inside each one.
  initialWeights <- vapply(moves, `[[`, numeric(1), "weight")
  names(initialWeights) <- vapply(moves, `[[`, character(1), "name")
  .SchedulePins(
    initialWeights / sum(initialWeights),
    vapply(moves, `[[`, character(1), "type"),
    mcmc$moveWeights[intersect(names(mcmc$moveWeights), names(initialWeights))]
  )

  mcmc$thinWasAuto <- identical(mcmc$thin, "auto")
  if (mcmc$thinWasAuto) {
    mcmc$thin <- length(moves)
  }
  # Resolve treeThin: NULL -> same as thin; validate multiple-of-thin
  mcmc$treeThinWasAuto <- is.null(mcmc$treeThin)
  if (mcmc$treeThinWasAuto) {
    mcmc$treeThin <- mcmc$thin
  }
  if (mcmc$treeThin %% mcmc$thin != 0L) {
    cli::cli_abort(
      "{.arg treeThin} ({mcmc$treeThin}) must be a multiple of \\
       {.arg thin} ({mcmc$thin})."
    )
  }
  treeEvery <- as.integer(mcmc$treeThin / mcmc$thin)

  nRuns <- mcmc$nRuns

  # --- Initialize per-run state ---
  runs <- vector("list", nRuns)
  for (run in seq_len(nRuns)) {
    startTree <- if (run == 1L) tree else {
      .PerturbStart(tree, topology = !mcmc$fixTopology)
    }
    runs[[run]] <- .InitRun(startTree, mkd, model, mcmc, moves,
                            partitionSpec = partitionSpec,
                            initValues = initValues)
    runs[[run]]$run_index <- run
  }

  paramNames  <- .ParamNamesPartitioned(mkd, nEdge, partitionSpec,
                             kPrimePrior = model$kPrimePrior %||% "geometric",
                             qHeterogeneity = qHet,
                             priorOnClassRateLogSd =
                               model$priorOnClassRateLogSd)
  paramNames <- c(paramNames, .ExtensionColumns(model))

  # Plan §7.4: under marginal_k mode kPrime_i is pinned to kObs_i throughout
  # the chain -- emitting those columns bloats the trace and misleads readers.
  if (identical(model$likelihoodMode, "marginal_k")) {
    paramNames <- paramNames[!grepl("^kPrime_", paramNames)]
  }
  mcmc$fixedCols <- .FixedCols(paramNames, moves)

  # --- Log file setup ---
  # Always stream to a log file for interrupt recovery.  When the user
  # didn't supply logFile, write to a temp file and load samples into
  # memory on clean completion.
  userLogFile <- mcmc$logFile
  # Capture user-supplied checkpointFile before auto-derivation from temp log.
  # If the user (or MkPrimeMCMC auto-derive from logFile) set it, preserve it.
  userCkpFile <- mcmc$checkpointFile
  isTempLog   <- is.null(userLogFile)
  # A checkpoint the user keeps needs its log to outlive the session, which
  # deletes tempdir() on exit.
  isTempCkp   <- isTempLog && is.null(userCkpFile)
  if (isTempLog) {
    mcmc$logFile <- if (isTempCkp) {
      tempfile("mkp_run_", fileext = ".log")
    } else {
      .CkpLogFile(userCkpFile)
    }
  }
  # A run whose log is temporary checkpoints beside it, so that it can be
  # resumed within the session.
  if (isTempCkp) {
    mcmc$checkpointFile <- sub("\\.[^.]+$", ".ckp", mcmc$logFile)
  }
  # The checkpoint records these, and a resume may run from another directory.
  for (f in c("logFile", "treeFile", "checkpointFile")) {
    mcmc[f] <- list(.AbsolutePath(mcmc[[f]]))
  }
  isStreaming     <- TRUE
  convWindowSize  <- .ComputeConvWindowSize(mcmc)
  .RequireChecks(mcmc)
  .WarnUnreachableCriteria(mcmc)

  # Per-run tree files (mirrors per-run log convention).  Each run writes
  # to its own newick stream so cross-run convergence diagnostics can be
  # computed on tree-derived statistics without interleaving.
  treeFilePaths <- .TreeFilePaths(mcmc$treeFile, nRuns)
  writes <- c(.LogFilePaths(mcmc$logFile, nRuns), treeFilePaths)

  # Until the locks are held, another process may be changing these files, so
  # what they hold is judged only then.
  locks <- .NewLocks()
  on.exit(.Unlock(locks), add = TRUE)
  .Lock(
    if (isTempCkp) {
      treeFilePaths
    } else {
      .FilesToLock(mcmc, .LogFilePaths(mcmc$logFile, nRuns), treeFilePaths)
    },
    locks
  )
  .RefuseTakenRunCkps(mcmc)
  if (overwrite) {
    .DiscardOldJob(mcmc, writes, locks)
  } else {
    .RefuseOldResults(mcmc, writes)
  }

  logFilePaths    <- .OpenLogFiles(mcmc$logFile, paramNames, nRuns)
  for (p in treeFilePaths) writeLines(character(0), p)

  # Register temp files so cleanup can find them (crash, new run, etc.).
  # Logs beside a user-supplied checkpoint go only once the run completes: the
  # checkpoint cannot resume without them.
  tempFiles <- if (isTempCkp) {
    .TempRunFiles(logFilePaths, mcmc$checkpointFile, nRuns)
  }
  .mkp_env$active_temp_logs <- tempFiles

  # Clean up temp files on normal exit or error -- but NOT on interrupt,
  # where we want MkPrimeRecover() to find them.
  if (isTempCkp) {
    on.exit(.CleanupTempLogs(tempFiles), add = TRUE)
  }

  # Index of br_1 in the stored layout; .RunMkPrimeSingleRun() maps it onto
  # the raw C++ row. The layout itself lives in .ParamNames().
  brColStart      <- .BrColStart(paramNames)

  # --- Execute MCMC (with interrupt recovery) ---
  execResult <- .RunWithRecovery(
    mkd, model, mcmc, runs, moves, tipLabels, paramNames, nEdge, brColStart,
    logFilePaths, convWindowSize, treeFilePaths, isTempCkp
  )

  # If interrupted, on.exit cleanup is cancelled and we return early
  if (identical(execResult, "interrupted")) {
    # Cancel the temp-log cleanup -- the logs must survive for recovery --
    # but keep restoring the verbosity option and releasing the locks.
    on.exit({
      options(oldOpts)
      .Unlock(locks)
    }, add = FALSE)
    return(invisible(NULL))
  }

  runs         <- execResult$runs
  logFilePaths <- execResult$logFilePaths
  stopReason   <- execResult$stopReason
  actualIter   <- execResult$actualIter
  drops        <- execResult$drops %||% .EmptyDrops()
  launchTimes  <- execResult$launchTimes

  # --- Build result ---
  result <- .BuildResult(runs, model, mkd, mcmc, paramNames, logFilePaths,
                         actualIter, stopReason, isTempLog = isTempLog,
                         drops = drops)

  # Debug-only field: parent-side launch times (numeric POSIXct seconds) for
  # each parallel worker, in run order. NULL for non-parallel runs.
  result$.par_launch_times <- launchTimes

  # For temp-log runs, load samples into memory so the result is
  # self-contained (temp files will be deleted by on.exit). A log beside a
  # user's checkpoint stays: a resume extends it.
  if (isTempLog) result <- .LoadLogSamples(result, logFilePaths)

  result
}


# The log a run writes beside a checkpoint when the user names no log.
# Were any extension dropped, checkpoints "beta0.5" and "beta0.7" would share
# one, as they did in earlier versions (`old`).
.CkpLogFile <- function(checkpointFile, old = FALSE) {
  base <- if (old) {
    tools::file_path_sans_ext(checkpointFile)
  } else {
    sub("[.](ckp|rds)$", "", checkpointFile, ignore.case = TRUE)
  }
  paste0(base, "_mkp_run.log")
}


# Read a result's logs into `samples`, for a run whose logs the user did not
# name.
.LoadLogSamples <- function(result, logFilePaths) {
  if (result$nSamples == 0L) return(result)
  # `.BuildResult` drops runs that never started, so read the logs it kept:
  # `logFilePaths` still has one entry per requested run, and indexing it by
  # a surviving run's new position pairs that run with a dropped run's log.
  keptLogs <- result$logFile %||% logFilePaths
  result$samples <- ReadMkLog(keptLogs)
  # Load per-run samples too (streaming sets them to NULL)
  if (!is.null(result$per_run)) {
    for (i in seq_along(result$per_run)) {
      if (is.null(result$per_run[[i]]$samples) && i <= length(keptLogs)) {
        result$per_run[[i]]$samples <- ReadMkLog(keptLogs[i])
      }
    }
  }
  result$logFile <- NULL
  result
}


# A run that stops for a cancel file records the file's time, so that the same
# file, left in place, does not stop the run that carries on from its
# checkpoint after one batch. Comparing it with the checkpoint's timestamp
# instead fails: the file system's coarse clock can date it earlier.
.ClearObeyedCancelFile <- function(cancelFile, runs) {
  if (is.null(cancelFile) || !file.exists(cancelFile)) return(invisible())
  mtime <- file.mtime(cancelFile)
  Obeyed <- function(r) {
    seen <- if (is.list(r)) r$cancelSeen
    identical(seen$file, cancelFile) &&
      isTRUE(as.numeric(seen$mtime) == as.numeric(mtime))
  }
  if (any(vapply(runs, Obeyed, logical(1)))) {
    unlink(cancelFile)
    .AlertInfo(
      "Removed cancel file {.file {cancelFile}}: the run that wrote the \\
       checkpoint already stopped for it."
    )
  }
  invisible()
}


# --- Interrupt recovery helpers ---

#' Execute MCMC with interrupt recovery
#'
#' Wraps the parallel/sequential execution block in a tryCatch so that
#' Ctrl-C interrupts are caught and partial results are preserved in
#' the temp log files for later retrieval via [MkPrimeRecover()].
#'
#' @return On success, a list with `runs`, `logFilePaths`, `stopReason`,
#'   `actualIter`, `drops` and `launchTimes`; a parallel job's `logFilePaths`
#'   are those of the runs it returns. On interrupt, the string `"interrupted"` (after storing recovery
#'   metadata in `.mkp_env`).
#' @keywords internal
.RunWithRecovery <- function(mkd, model, mcmc, runs, moves, tipLabels,
                              paramNames, nEdge, brColStart, logFilePaths,
                              convWindowSize, treeFilePaths, isTempLog) {
  nRuns <- mcmc$nRuns
  stopReason <- "max_iter"
  actualIter <- if (is.finite(mcmc$nIter)) mcmc$nIter else mcmc$warmup

  # M-149: Shared mutable state for interrupt-safe checkpointing.
  # Inner functions (.RunMkPrimeSingleRun, .RunSerialRuns) update this
  # environment at each batch boundary.  The interrupt handler reads it
  # to save a checkpoint even if the run hasn't completed.
  shared <- new.env(parent = emptyenv())
  shared$runs        <- runs      # initial R-serializable states
  shared$actualIter  <- 0L
  shared$phase       <- "Warmup"
  shared$moveWeights <- NULL
  shared$mcmc        <- mcmc

  # Save an initial checkpoint so the .ckp file always exists, even if

  # the interrupt fires before the first batch boundary update.
  if (!is.null(mcmc$checkpointFile)) {
    initialWeights <- vapply(moves, `[[`, numeric(1), "weight")
    names(initialWeights) <- vapply(moves, `[[`, character(1), "name")
    .SaveCheckpoint(runs, mcmc, 0L, paramNames, mcmc$checkpointFile,
                    moveWeights = initialWeights / sum(initialWeights),
                    phase = "Warmup", model = model)
  }

  tryCatch({
    if (mcmc$nCore > 1L && nRuns > 1L) {
      # Parallel path: shared env is not accessible from callr workers.
      # Each worker writes its own per-run .ckp and per-run .nwk to disk
      # every checkEvery iterations, so on SIGKILL/walltime overrun the
      # state survives.  ResumeMkPrime() synthesises the master from
      # per-run ckps when the parent did not exit cleanly.
      parResult    <- .RunParallelRuns(mkd, model, mcmc, runs, moves,
                                        tipLabels, paramNames, nEdge,
                                        brColStart, treeFilePaths,
                                        TRUE, logFilePaths, convWindowSize)
      runs         <- parResult$runs
      logFilePaths <- parResult$logFilePaths
      stopReason   <- parResult$stopReason
      actualIter   <- parResult$actualIter
      drops        <- parResult$drops
      launchTimes  <- parResult$launchTimes

      # Trees are streamed worker-side to per-run treeFilePaths[run] (no
      # post-completion dump needed).  The master takes each returned run's
      # final state, and a dropped run's own last per-run checkpoint.
      if (!is.null(mcmc$checkpointFile)) {
        launchRuns <- .RecoverDroppedRuns(parResult$launchStates, runs,
                                          mcmc$checkpointFile, launchTimes)
        .SaveCheckpoint(.WithDroppedRuns(runs, launchRuns, drops), mcmc,
                        actualIter, paramNames, mcmc$checkpointFile,
                        model = model,
                        verdict = .JobVerdict(stopReason, runs, mcmc))
      }
    } else if (nRuns >= 2L && !is.null(mcmc$maxRhat)) {
      # M-146: cross-run R-hat convergence orchestrator
      serialResult <- .RunSerialRuns(mkd, model, mcmc, runs, moves,
                                      tipLabels, paramNames, nEdge,
                                      brColStart, logFilePaths,
                                      convWindowSize, treeFilePaths,
                                      shared = shared)
      runs       <- serialResult$runs
      stopReason <- serialResult$stopReason
      actualIter <- serialResult$actualIter
    } else {
      # Simple sequential path (1 run or no maxRhat)
      startTime <- proc.time()["elapsed"]
      runMcmc   <- mcmc
      runMcmc$stuckHandOff <- TRUE
      lastRun   <- nRuns
      for (run in seq_len(nRuns)) {
        # maxTime bounds the job, not each run (#13).
        runMcmc$maxTime <- .RemainingBudget(mcmc$maxTime, startTime)
        if (.BudgetSpent(runMcmc$maxTime, run, nRuns)) {
          lastRun    <- run - 1L
          stopReason <- "max_time"
          break
        }
        runs[[run]] <- .RunMkPrimeSingleRun(
          mkd, model, runMcmc, runs[[run]], moves, tipLabels, run,
          paramNames, nEdge, brColStart,
          logFilePath    = logFilePaths[run],
          cancelFile     = mcmc$cancelFile,
          checkpointFile = mcmc$checkpointFile,
          startIter      = 1L,
          isStreaming     = TRUE,
          convWindowSize = convWindowSize,
          treeFile       = if (is.null(treeFilePaths)) NULL else treeFilePaths[run],
          shared         = shared
        )
        shared$runs[[run]] <- runs[[run]]
        shared$actualIter  <- runs[[run]]$actual_iter
        stopReason <- runs[[run]]$stop_reason
        actualIter <- runs[[run]]$actual_iter
        if (stopReason == "cancelled") break
        if (.BudgetSpentDuring(stopReason, run, nRuns)) {
          lastRun <- run
          break
        }
      }
      # The job converged only if every run did.
      if (!stopReason %in% c("cancelled", "max_time")) {
        runs <- .SingleTopologyStop(runs, mcmc)[["runs"]]
        stopReason <- .WorkersStopReason(
          vapply(runs, function(r) r$stop_reason %||% "max_iter",
                 character(1L)),
          nRuns
        )
      }

      # Unstarted runs stay in the checkpoint, so a resume can run them.
      if (nRuns > 1L && !is.null(mcmc$checkpointFile)) {
        .SaveCheckpoint(runs, mcmc, actualIter, paramNames,
                        mcmc$checkpointFile, model = model)
      }
      runs <- runs[seq_len(lastRun)]
    }

    list(runs         = runs,
         logFilePaths = logFilePaths,
         stopReason   = stopReason,
         actualIter   = actualIter,
         drops        = if (exists("drops")) drops else .EmptyDrops(),
         launchTimes  = if (exists("launchTimes")) launchTimes else NULL)
  },
  interrupt = function(cond) {
    isParallel <- isTRUE(mcmc$nCore > 1L) && isTRUE(mcmc$nRuns > 1L)

    # M-149: Best-effort checkpoint from shared state.
    # Parallel: synthesise master from per-run ckps that workers wrote to
    # disk before they were killed by the on.exit() pool teardown.
    # Serial: use shared$runs / shared$actualIter as before.
    ckpSaved <- FALSE
    ckpIter  <- 0L
    # Flush before saving, so the checkpoint never counts rows the log lacks
    # (serial path only; parallel workers flush on cancel-file detection).
    logged <- TRUE
    if (!isParallel) {
      flushRuns <- if (shared$actualIter > 0L) shared$runs else runs
      for (i in seq_along(logFilePaths)) {
        tryCatch({
          flushRuns[[i]] <- .FlushUnlogged(flushRuns[[i]], logFilePaths[i])
        }, error = function(e) logged <<- FALSE)
      }
      if (shared$actualIter > 0L) shared$runs <- flushRuns
    }
    if (isParallel && !is.null(mcmc$checkpointFile)) {
      synthIter <- tryCatch(
        .SynthesiseMasterFromPerRun(mcmc$checkpointFile, nRuns),
        error = function(e) 0L
      )
      if (synthIter > 0L) {
        ckpSaved <- TRUE
        ckpIter  <- synthIter
      }
    } else if (!is.null(mcmc$checkpointFile) && shared$actualIter > 0L &&
               logged) {
      tryCatch({
        .SaveCheckpoint(shared$runs, mcmc, shared$actualIter,
                        paramNames, mcmc$checkpointFile,
                        moveWeights = shared$moveWeights,
                        phase = shared$phase, model = model,
                        serialPhase = shared$serialPhase)
        ckpSaved <- TRUE
        ckpIter  <- shared$actualIter
      }, error = function(e) NULL)
    }

    # Store recovery metadata so MkPrimeRecover() can reconstruct results.
    .mkp_env$recovery <- list(
      logFiles   = logFilePaths,
      treeFiles  = treeFilePaths,
      paramNames = paramNames,
      model      = model,
      data       = mkd,
      mcmc       = mcmc,
      isTempLog  = isTempLog,
      tempFiles  = if (isTempLog) {
        .TempRunFiles(logFilePaths, mcmc$checkpointFile, nRuns)
      },
      time       = Sys.time()
    )
    .mkp_env$active_temp_logs <- NULL  # prevent on.exit cleanup

    nSaved <- sum(vapply(logFilePaths, function(f) {
      tryCatch(sum(!grepl("^(#|\\s*$)", readLines(f, warn = FALSE)[-1L])),
               error = function(e) 0L)
    }, integer(1L)))

    # A re-run would write a fresh temporary checkpoint, not resume this one.
    resumeHint <- if (isTempLog) {
      "Resume it in this session with \\
       {.code ResumeMkPrime(\"{mcmc$checkpointFile}\")}, or load the \\
       partial samples with {.code MkPrimeRecover()}."
    } else {
      "Re-run the same {.fn RunMkPrime} call to resume."
    }

    # PAR-007: use cli_warn (not cli_alert_warning) so the "!" / "i" /
    # "x" prefix keys in the c(...) vector actually render as bullets
    # instead of being concatenated into the lead line.
    if (isParallel && ckpSaved) {
      cli::cli_warn(c(
        "Parallel run interrupted at iteration {ckpIter}. \\
         {nSaved} sample{?s} saved to log file{?s}.",
        "i" = "Master checkpoint synthesised from per-run ckps and saved \\
               to {.file {mcmc$checkpointFile}}.",
        "i" = resumeHint
      ))
    } else if (isParallel && !is.null(mcmc$checkpointFile)) {
      cli::cli_warn(c(
        "Parallel run interrupted. {nSaved} sample{?s} saved to log file{?s}.",
        "!" = "No per-run checkpoint was found on disk -- workers were \\
               killed before writing their first checkpoint.  \\
               {.fn ResumeMkPrime} will start a fresh run.",
        "i" = "Reduce {.arg checkEvery} for tighter recovery granularity, \\
               or load the partial samples with {.code MkPrimeRecover()}."
      ))
    } else if (ckpSaved) {
      cli::cli_warn(c(
        "Run interrupted at iteration {ckpIter}. \\
         {nSaved} sample{?s} saved to log file{?s}.",
        "i" = "Checkpoint saved to {.file {mcmc$checkpointFile}}.",
        "i" = resumeHint
      ))
    } else {
      cli::cli_warn(c(
        "Run interrupted. {nSaved} sample{?s} saved to log file{?s}.",
        "i" = "Retrieve partial results: {.code posterior <- MkPrimeRecover()}"
      ))
    }

    "interrupted"
  })
}


# `path` resolved against `dir`; an absolute path is returned as given.
.AbsolutePath <- function(path, dir = getwd()) {
  if (is.null(path)) return(NULL)
  path <- path.expand(path)
  relative <- !.IsAbsolutePath(path)
  path[relative] <- file.path(dir, path[relative])
  # Return:
  path
}

.IsAbsolutePath <- function(path) grepl("^([/\\\\~]|[A-Za-z]:)", path)

# The directory a run started in, recovered from where its checkpoint is now
# found (`found`) and the path it recorded for itself (`recorded`). Paths in
# checkpoints that predate absolute paths are relative to it.
.RunDirectory <- function(recorded, found) {
  if (is.null(recorded) || .IsAbsolutePath(recorded)) return(getwd())
  parts <- strsplit(recorded, "[/\\\\]+")[[1]]
  parts <- parts[!parts %in% c("", ".")]
  if (!length(parts) || ".." %in% parts) {
    return(getwd())
  }
  dir <- .AbsolutePath(found)
  for (part in rev(parts)) {
    if (basename(dir) != part) return(getwd())
    dir <- dirname(dir)
  }
  # Return:
  dir
}


# Whether paths name the same file, however each is spelled.
.SamePath <- function(a, b) {
  Key <- function(path) {
    key <- normalizePath(.ForwardSlashes(path.expand(path)), winslash = "/",
                         mustWork = FALSE)
    if (.Platform$OS.type == "windows") tolower(key) else key
  }
  # Return:
  Key(a) == Key(b)
}

# A checkpoint written on Windows may be resumed on another system.
.ForwardSlashes <- function(path) {
  isWindows <- grepl("^([A-Za-z]:|\\\\)", path)
  path[isWindows] <- chartr("\\", "/", path[isWindows])
  # Return:
  path
}

# `path` as it would be had the directory `from` become `to`; a path outside
# `from` is looked for in `to` itself.
.RebasePath <- function(path, from, to) {
  tail <- basename(path)
  dir <- dirname(path)
  while (dir != dirname(dir)) {
    if (.SamePath(dir, from)) return(file.path(to, tail))
    tail <- file.path(basename(dir), tail)
    dir <- dirname(dir)
  }
  # Return:
  file.path(to, basename(path))
}

# Point a checkpoint that is not where it recorded itself -- a copy, or one
# that has moved -- at the log and tree files that came with it. The files it
# recorded may belong to a run that has since gone further, so a resume that
# would need them is refused.
.RebaseCheckpoint <- function(checkpoint, checkpointFile, runDir) {
  mcmc <- checkpoint$mcmc
  if (is.null(mcmc$checkpointFile)) return(checkpoint)
  recorded <- .ForwardSlashes(.AbsolutePath(mcmc$checkpointFile, runDir))
  moved <- !.SamePath(recorded, checkpointFile)
  if (!moved && .IsAbsolutePath(mcmc$checkpointFile)) return(checkpoint)

  to <- dirname(.AbsolutePath(checkpointFile))
  found <- file.path(to, basename(checkpointFile))
  Recorded <- function(paths) .ForwardSlashes(.AbsolutePath(paths, runDir))
  Rebase <- function(paths) {
    vapply(Recorded(paths), .RebasePath, character(1),
           from = dirname(recorded), to = to, USE.NAMES = FALSE)
  }

  logFiles <- checkpoint$logFilePaths
  treeFiles <- checkpoint$treeFilePaths %||%
    .TreeFilePaths(mcmc$treeFile, mcmc$nRuns)
  files <- as.character(c(logFiles, treeFiles))
  beside <- Rebase(files)
  shared <- .SamePath(beside, Recorded(files))
  # A relative path to the checkpoint leads to a copy as well as to the
  # original, so only the files it lists can show which this is.
  apart <- !shared & (file.exists(beside) | file.exists(Recorded(files)))
  if (!moved && !any(apart)) return(checkpoint)

  # Under another name, a checkpoint may sit among another one's files.
  renamed <- moved && !.SamePath(basename(found), basename(recorded))
  taken <- moved & shared
  absent <- !shared & !file.exists(beside)
  if (renamed || any(taken | absent)) {
    cli::cli_abort(c(
      if (moved) {
        "Checkpoint {.file {found}} is not where its run saved it, \\
         {.file {recorded}}."
      } else {
        "Checkpoint {.file {found}} may be a copy: its run's files were saved \\
         elsewhere."
      },
      "x" = if (renamed) {
        "The files beside it may be another checkpoint's: its run named it \\
         {.file {basename(recorded)}}."
      },
      "x" = if (any(taken)) {
        "{.file {beside[taken]}} belong{?s/} to the run saved there."
      },
      "x" = if (any(absent)) "Cannot find {.file {beside[absent]}}.",
      "i" = "Copy or move a run's log and tree files along with its \\
             checkpoint, to a directory of their own, keeping their names; \\
             or put the checkpoint back."
    ))
  }

  if (!is.null(logFiles)) checkpoint$logFilePaths <- Rebase(logFiles)
  if (!is.null(treeFiles)) checkpoint$treeFilePaths <- Rebase(treeFiles)
  for (f in intersect(c("logFile", "treeFile"), names(mcmc))) {
    if (!is.null(mcmc[[f]])) checkpoint$mcmc[[f]] <- Rebase(mcmc[[f]])
  }
  checkpoint$mcmc$checkpointFile <- found
  checkpoint$runs <- lapply(checkpoint$runs, function(r) {
    if (!is.null(r$log_path)) r$log_path <- Rebase(r$log_path)
    if (!is.null(r$tree_path)) r$tree_path <- Rebase(r$tree_path)
    r
  })
  .AlertInfo("Resuming with the log and tree files beside {.file {found}}, \\
              not those its run recorded.")
  # Return:
  checkpoint
}


# Flush the rows an interrupted run still buffers. The state an interrupt
# handler reads was published at a batch end, so a later flush may already
# have written some of them (#419).
.FlushUnlogged <- function(r, logFile) {
  if (is.null(r$flush_buf) || !isTRUE(r$flush_idx > 0L)) return(r)
  .DropTornRow(logFile)
  lines <- readLines(logFile, warn = FALSE)
  rows  <- lines[!startsWith(lines, "#") & !startsWith(lines, "Sample\t")]
  lastIter <- if (length(rows)) {
    as.numeric(sub("\t.*", "", rows[length(rows)]))
  } else {
    -Inf
  }
  new <- which(r$flush_iter[seq_len(r$flush_idx)] > lastIter)
  .FlushBuffer(r$flush_buf[new, , drop = FALSE], length(new),
               r$flush_iter[new], logFile)
  r$flush_idx <- 0L
  r
}


# A temp-log run's files: its logs, and its checkpoints with their part-written
# `.tmp` copies.
.TempRunFiles <- function(logFilePaths, checkpointFile, nRuns) {
  ckpFiles <- unique(c(checkpointFile, .CkpFilePaths(checkpointFile, nRuns)))
  c(logFilePaths, ckpFiles, paste0(ckpFiles, ".tmp"))
}


#' Delete temporary files (logs + checkpoint)
#' @keywords internal
.CleanupTempLogs <- function(tempFiles) {
  for (f in tempFiles) {
    tryCatch(unlink(f), error = function(e) NULL)
  }
  .mkp_env$active_temp_logs <- NULL
  .mkp_env$recovery <- NULL
}


#' Discard stale temp logs from a previously interrupted run
#'
#' Called at the start of RunMkPrime() so that starting a new run
#' cleans up any leftover temp files the user chose not to recover.
#' @keywords internal
.CleanupStaleTempLogs <- function() {
  # Clean up active temp logs from a previous run that was interrupted
  # and never recovered.
  stale <- .mkp_env$active_temp_logs
  if (!is.null(stale)) {
    for (f in stale) tryCatch(unlink(f), error = function(e) NULL)
  }
  .mkp_env$active_temp_logs <- NULL
  .mkp_env$recovery <- NULL
}


# --- Run initialization ---

.CheckTipLabels <- function(tree, mkd) {
  treeTips <- tree$tip.label
  dataTaxa <- rownames(mkd$matrix)
  missing  <- setdiff(dataTaxa, treeTips)
  extra    <- setdiff(treeTips, dataTaxa)
  if (length(missing) > 0L || length(extra) > 0L) {
    msgs <- character(0)
    if (length(missing) > 0L) {
      msgs <- c(msgs,
        "x" = "{length(missing)} taxon{?/a} in data but not in tree: {.val {missing}}.")
    }
    if (length(extra) > 0L) {
      msgs <- c(msgs,
        "x" = "{length(extra)} tip{?s} in tree but not in data: {.val {extra}}.")
    }
    cli::cli_abort(c(
      "Tip labels in {.arg tree} do not match taxa in {.arg data}.",
      msgs,
      "i" = "Every taxon in the data must appear as a tip label in the tree, and vice versa."
    ))
  }
  invisible(tree)
}


# Nodes with more children than a binary tree allows: two per internal node,
# or three at the root of an unrooted tree. NA if a node has a single child,
# which no resolution fixes.
.PolytomyCount <- function(tree) {
  parent <- tree$edge[, 1]
  nChild <- tabulate(parent)
  root <- setdiff(parent, tree$edge[, 2])
  nodes <- unique(parent)
  if (any(nChild[nodes] < 2L)) {
    return(NA_integer_)
  }
  sum(nChild[nodes] > ifelse(nodes == root, 3L, 2L))
}


# The tips below each edge, which identify an edge across resolutions of a
# polytomy.
.CladeKeys <- function(tree) {
  tips <- TreeTools::DescendantTips(tree$edge[, 1], tree$edge[, 2],
                                    edge = seq_len(nrow(tree$edge)))
  apply(tips, 1, function(x) paste(sort(tree$tip.label[x]), collapse = "\r"))
}


# Equal edge lengths for a start tree that has none, summing to three times
# expSteps. Parsimony undercounts changes on saturated data, so the posterior
# tree length can exceed expSteps several-fold; under ACRV a chain that starts
# below it can stick in a short-tree, high rate_log_sd basin (#474). Edges
# never start below 0.1: on many-tip trees shorter edges can underflow the
# start likelihood (#346).
.StartEdgeLengths <- function(nEdge, expSteps) {
  rep(max(3 * expSteps / nEdge, 0.1), nEdge)
}


# initValues$rel_br_lengths follow the edge order of the tree as supplied,
# which .PrepareStartTree() rewrites, so they travel as its edge lengths. The
# total is the one the start tree would have had.
.WithRelBrLengths <- function(tree, rel, expSteps) {
  nEdge <- nrow(tree$edge)
  .CheckRelBrLengths(rel, nEdge)
  edgeLength <- tree$edge.length %||% .StartEdgeLengths(nEdge, expSteps)
  tree$edge.length <- rel / sum(rel) * sum(pmax(edgeLength, 1e-8))
  # Return:
  tree
}

.CheckRelBrLengths <- function(rel, nEdge) {
  if (!is.numeric(rel) || length(rel) != nEdge || any(!is.finite(rel)) ||
      any(rel <= 0)) {
    cli::cli_abort(c(
      "{.code initValues$rel_br_lengths} must hold one positive value per edge.",
      "i" = "The start tree has {nEdge} edges."
    ))
  }
}


# Validates a user or default start tree and returns it as every sampler
# indexes it: tip i is data row i (#224), edges in canonical preorder, which
# all topology proposals maintain.
.PrepareStartTree <- function(tree, mkd, expSteps) {
  if (!inherits(tree, "phylo")) {
    cli::cli_abort("{.arg tree} must be a {.cls phylo} object, or {.val NULL} to use a default starting tree.")
  }
  absent <- setdiff(seq_along(tree$tip.label), tree$edge[, 2])
  if (length(absent)) {
    cli::cli_abort(c(
      "{.arg tree} has tip{?s} {.val {tree$tip.label[absent]}} missing from \\
       its edge matrix.",
      "i" = "{.code ape::unroot()} can drop a tip; \\
             {.code TreeTools::UnrootTree()} does not."
    ))
  }
  if (is.null(tree$edge.length)) {
    tree$edge.length <- .StartEdgeLengths(nrow(tree$edge), expSteps)
  }
  nNeg <- sum(tree$edge.length <= 0)
  if (nNeg > 0L) {
    cli::cli_warn(c(
      "{nNeg} non-positive branch length{?s} clamped to 1e-8.",
      "i" = "Zero or negative lengths arise in NJ trees when taxa are very similar. \\
             They are invalid for likelihood computation."
    ))
    tree$edge.length[tree$edge.length <= 0] <- 1e-8
  }
  nPoly <- .PolytomyCount(tree)
  if (is.na(nPoly)) {
    cli::cli_abort(c(
      "{.arg tree} has an internal node with a single child.",
      "i" = "Remove such nodes with {.code ape::collapse.singles(tree)}."
    ))
  }
  if (nPoly > 0L) {
    binary <- TreeTools::MakeTreeBinary(tree)
    binary$edge.length <- tree$edge.length[
      match(.CladeKeys(binary), .CladeKeys(tree))]
    binary$edge.length[is.na(binary$edge.length)] <- 1e-8
    tree <- binary
    cli::cli_warn(c(
      "{nPoly} polytom{?y/ies} in {.arg tree} resolved at random.",
      "i" = "The tree moves need a binary tree; new edges have length 1e-8."
    ))
  }
  .CheckTipLabels(tree, mkd)
  TreeTools::Preorder(TreeTools::RenumberTips(tree, rownames(mkd$matrix)))
}


#' Initialize state for a single run
#'
#' Returns a fully R-serializable run state: `chains` holds per-chain
#' parameter lists in checkpoint-compatible format; no XPtrs are created here.
#' XPtrs are built inside [.RunMkPrimeSingleRun()] so the state can be sent
#' to `callr` workers without serialisation errors.
#' @keywords internal
.InitRun <- function(tree, mkd, model, mcmc, moves,
                     partitionSpec = NULL, initValues = NULL) {
  nChains <- mcmc$nChains
  betas <- .BuildTemperatureLadder(nChains, mcmc$heat)

  # Determine whether to use the partition-aware state initializer. The
  # partitioned path is active when `partition` is non-NULL (even trivial
  # nClasses == 1): this keeps legacy chains untouched (§7a contract) while
  # routing partition = rep(1L, nChar) through the new C++ path (§7b).
  usePartitioned <- !is.null(partitionSpec) &&
    !is.null(partitionSpec$partition)

  # Build per-chain state as R lists (checkpoint-compatible format).
  chains <- vector("list", nChains)
  for (ch in seq_len(nChains)) {
    if (usePartitioned) {
      s <- .InitStatePartitioned(tree, mkd, model, partitionSpec, initValues)
    } else {
      s <- .InitState(tree, mkd, model, initValues)
    }
    .CheckStartLogLik(s, tree, mkd, model)
    if (!isTRUE(s$log_prior > -Inf)) {
      cli::cli_abort(c(
        "Starting log-prior is {s$log_prior}: the prior excludes the start \\
         state.",
        if (length(initValues)) {
          c("i" = "Check {.arg initValues} against the priors of \\
                   {.arg model}.")
        }
      ))
    }
    ch_list <- list(
      edge           = s$tree$edge,
      rel_br_lengths = s$rel_br_lengths,
      tree_length    = s$tree_length,
      rate_loss      = s$rate_loss,
      rate_log_sd    = s$rate_log_sd,
      rate_neo       = s$rate_neo %||% 1.0,
      p              = s$p %||% 0.5,
      kprime_alpha   = s$kprime_alpha %||% 1.0,
      kprime_beta    = s$kprime_beta %||% 1.0,
      beta_scale     = s$beta_scale %||% 1.0,
      kPrime         = as.integer(s$kPrime),
      log_lik        = s$log_lik,
      log_prior      = s$log_prior,
      log_post       = s$log_post
    )
    if (!is.null(s$ext_params)) ch_list$ext_params <- as.numeric(s$ext_params)
    if (!is.null(s$ext_ints)) ch_list$ext_ints <- as.integer(s$ext_ints)
    # Partition-API extra fields (absent for legacy chains — §7a contract).
    if (usePartitioned) {
      ch_list$class_rate_log_sd <- as.numeric(s$class_rate_log_sd)
      ch_list$class_w           <- as.numeric(s$class_w)
      ch_list$class_rate        <- as.numeric(s$class_rate)
      ch_list$nChar_c           <- as.integer(s$nChar_c)
      ch_list$eta_neo           <- s$eta_neo
      # Hyperprior on σ_c — present only when the pooled hyperprior is
      # active. Detected via the flag stored on `state` by
      # `.InitStatePartitioned`.
      if (isTRUE(s$use_hyperprior_on_sigma)) {
        ch_list$use_hyperprior_on_sigma <- TRUE
        ch_list$hyper_tau               <- as.numeric(s$hyper_tau)
        ch_list$class_rate_log_sd_z     <- as.numeric(s$class_rate_log_sd_z)
      }
    }
    chains[[ch]] <- ch_list
  }

  moveNames <- vapply(moves, `[[`, character(1), "name")
  chainAccept <- chainPropose <- chainTuning <- vector("list", nChains)
  chainTimeNs <- chainSliceExp <- vector("list", nChains)
  for (ch in seq_len(nChains)) {
    chainAccept[[ch]] <- integer(length(moves))
    chainPropose[[ch]] <- integer(length(moves))
    names(chainAccept[[ch]]) <- names(chainPropose[[ch]]) <- moveNames
    chainTimeNs[[ch]] <- numeric(length(moves))
    names(chainTimeNs[[ch]]) <- moveNames
    chainSliceExp[[ch]] <- numeric(length(moves))
    names(chainSliceExp[[ch]]) <- moveNames
    chainTuning[[ch]] <- mcmc$tuning
  }

  swapAccept <- swapPropose <- if (nChains > 1L) {
    integer(nChains - 1L)
  } else {
    integer(0)
  }

  # M-120: Per-chain rho estimates for 2D joint Bactrian (start at 0)
  chainRhos <- vector("list", nChains)
  for (ch in seq_len(nChains)) {
    chainRhos[[ch]] <- list(rho_tl_rls = 0.0, rho_tl_rl = 0.0, rho_tl_rn = 0.0)
  }

  list(
    chains        = chains,
    betas         = betas,
    chain_accept    = chainAccept,
    chain_propose   = chainPropose,
    chain_time_ns   = chainTimeNs,
    chain_slice_exp = chainSliceExp,
    chain_tuning    = chainTuning,
    chain_rhos      = chainRhos,
    swap_accept     = swapAccept,
    swap_propose    = swapPropose
  )
}


# Chain state in the R-serialisable form that .RunMkPrimeSingleRun()
# reconstructs from. Every sampled field must travel: a dropped one is
# silently reset to its `%||%` default on resume and at each epoch boundary.
.SerialiseChain <- function(ptr) {
  s <- get_mcmc_state(ptr)
  ch <- list(
    log_lik        = s$logLik,
    log_prior      = s$logPrior,
    log_post       = s$logPost,
    tree_length    = s$treeLength,
    rel_br_lengths = s$relBrLengths,
    rate_loss      = s$rateLoss,
    rate_log_sd    = s$rateLogSd,
    rate_neo       = s$rateNeo,
    p              = s$p,
    kprime_alpha   = s$kprimeAlpha,
    kprime_beta    = s$kprimeBeta,
    kPrime         = s$kPrime,
    edge           = s$edge,
    beta_scale     = s$betaScale
  )
  if (length(s$extParams)) ch$ext_params <- as.numeric(s$extParams)
  if (length(s$extInts)) ch$ext_ints <- as.integer(s$extInts)
  # Partition-API extras, absent for legacy chains (§7a contract).
  if (isTRUE(s$usePartitioned)) {
    ch$class_rate_log_sd <- as.numeric(s$classRateLogSd)
    ch$class_w           <- as.numeric(s$classW)
    ch$class_rate        <- as.numeric(s$classRate)
    ch$nChar_c           <- as.integer(s$nCharPerClass)
    ch$eta_neo           <- s$etaNeo
    if (isTRUE(s$useHyperpriorOnSigma)) {
      ch$use_hyperprior_on_sigma <- TRUE
      ch$hyper_tau               <- as.numeric(s$hyperTau)
      ch$class_rate_log_sd_z     <- as.numeric(s$classZ)
    }
  }
  ch
}


# Inverse of .SerialiseChain(): a C++ chain state from its R form.
.DeserialiseChain <- function(ch_r) {
  init_mcmc_state(
    ch_r$edge[, 1L], ch_r$edge[, 2L],
    ch_r$rel_br_lengths, ch_r$tree_length,
    ch_r$rate_loss, ch_r$rate_log_sd,
    ch_r$rate_neo %||% 1.0, ch_r$p %||% 0.5,
    as.integer(ch_r$kPrime),
    ch_r$log_lik, ch_r$log_prior,
    ch_r$beta_scale %||% 1.0,
    ch_r$kprime_alpha %||% 1.0,
    ch_r$kprime_beta %||% 1.0,
    classRateLogSd = as.numeric(ch_r$class_rate_log_sd %||% numeric(0)),
    classW         = as.numeric(ch_r$class_w %||% numeric(0)),
    classRate      = as.numeric(ch_r$class_rate %||% numeric(0)),
    nCharPerClass  = as.integer(ch_r$nChar_c %||% integer(0)),
    etaNeo         = ch_r$eta_neo %||% 1.0,
    useHyperpriorOnSigma = isTRUE(ch_r$use_hyperprior_on_sigma),
    hyperTau       = ch_r$hyper_tau %||% 1.0,
    classZ         = as.numeric(ch_r$class_rate_log_sd_z %||% numeric(0)),
    extParams      = as.numeric(ch_r$ext_params %||% numeric(0)),
    extInts        = as.integer(ch_r$ext_ints %||% integer(0))
  )
}


# Moves gated on .RateNeoLive().
.kRateNeoMoves <- c("rate_neo", "slice_rate_neo", "joint_tl_rn")

# Remove the named moves from every per-move counter of a run.
.DropMoveCounts <- function(r, moveNames) {
  for (counter in c("chain_accept", "chain_propose", "chain_time_ns",
                    "chain_slice_exp")) {
    if (!is.null(r[[counter]])) {
      r[[counter]] <- lapply(r[[counter]], function(x) {
        if (is.null(names(x))) x else x[!names(x) %in% moveNames]
      })
    }
  }
  r
}

# Per-move counts from a checkpoint, in the order of the schedule rebuilt on
# resume. Matched by name: added to a count vector of another length, R
# recycles with only a warning and credits each count to the wrong move.
.AlignMoveCounts <- function(counts, moveNames) {
  if (is.null(names(counts)) && length(counts) == length(moveNames)) {
    return(stats::setNames(counts, moveNames))
  }
  if (anyDuplicated(names(counts)) || !setequal(names(counts), moveNames)) {
    added   <- setdiff(moveNames, names(counts))
    dropped <- setdiff(names(counts), moveNames)
    cli::cli_abort(c(
      "Checkpointed move counts do not match the rebuilt move schedule.",
      "i" = if (length(added)) "Not in the checkpoint: {.val {added}}.",
      "i" = if (length(dropped)) "Not in the schedule: {.val {dropped}}.",
      "i" = "Start a fresh run with {.code RunMkPrime(..., overwrite = TRUE)}."
    ))
  }
  counts[moveNames]
}


# Every per-move counter of a run, aligned by .AlignMoveCounts().
.AlignRunCounts <- function(r, moveNames) {
  for (counter in c("chain_accept", "chain_propose", "chain_time_ns",
                    "chain_slice_exp")) {
    if (!is.null(r[[counter]])) {
      r[[counter]] <- lapply(r[[counter]], .AlignMoveCounts, moveNames)
    }
  }
  r
}


# --- Single-run MCMC engine ---

#' Run the complete MCMC batch loop for one independent run
#'
#' Self-contained: accepts only R-serializable inputs (no XPtrs), reconstructs
#' C++ state internally, runs the full `repeat` loop, and returns a serializable
#' updated run state.  Used by the sequential `for (run)` loop in
#' [RunMkPrime()] / [ResumeMkPrime()] and (Phase 10b) by `callr` workers.
#'
#' @param initialState Run list from [.InitRun()] or a checkpoint, with
#'   `chains` in checkpoint-compatible format (no `chainStates`).
#' @param runIdx Integer index of this run (1-based), used for display only.
#' @param startIter First iteration to run (1L for fresh, >1 when resuming).
#' @param essRuns Integer number of runs whose pooled samples meet
#'   `mcmc$minEss`, so the share of it this run must collect when tuning
#'   prices its payback.
#' @param verdictFile Path to which each convergence check writes the run's
#'   `minTreeEss` verdict for a parallel parent, or `NULL`.
#' @keywords internal
.RunMkPrimeSingleRun <- function(mkd, model, mcmc, initialState, moves,
                                  tipLabels, runIdx, paramNames, nEdge,
                                  brColStart, logFilePath, cancelFile,
                                  checkpointFile, startIter = 1L,
                                  isStreaming = FALSE, convWindowSize = 0L,
                                  treeFile = NULL, shared = NULL,
                                  resumeMoveWeights = NULL, essRuns = 1L,
                                  verdictFile = NULL) {
  nChains <- mcmc$nChains
  # Thin adapts within a run, so the value in force travels on the run state;
  # `mcmc` holds the value the job started with.
  # `[[` because `$thin` partially matches `thinAdapted`.
  if (!is.null(initialState[["thin"]])) {
    mcmc$thin     <- initialState[["thin"]]
    mcmc$treeThin <- initialState[["treeThin"]]
  }
  treeEvery <- as.integer(mcmc$treeThin / mcmc$thin)

  # --- Reconstruct C++ XPtrs from R-serializable chain lists ---
  mcmcData <- .InitMcmcData(mkd, model)
  set_branch_bins(mcmcData, mcmc$nBranchBins)
  r <- initialState
  # A run that stopped on its criteria and is carried on was asked for more
  # than it met, so its streak must be earned afresh.
  if (isTRUE(r$stop_reason %in% c("converged", "single_topology"))) {
    r$convStreak <- 0L
  }
  r$stop_reason <- NULL
  r$dropped <- NULL
  r$chainStates <- vector("list", nChains)
  for (ch in seq_len(nChains)) {
    ch_r <- r$chains[[ch]]
    # Partition-API (Layer 1): pass per-class vectors when present in the
    # serialized chain list (set by .InitRun when partitionSpec is non-NULL).
    # Legacy chains (partition = NULL) lack these fields; the default empty
    # vectors in init_mcmc_state leave usePartitioned = FALSE (§7a contract).
    r$chainStates[[ch]] <- .DeserialiseChain(ch_r)
  }
  for (ch in seq_len(nChains)) {
    fill_partition_cache(mcmcData, r$chainStates[[ch]])
    allocate_cl_workspace(mcmcData, r$chainStates[[ch]])
  }

  # --- Sample storage ---
  savedIdx     <- r$saved_idx %||% 0L
  treeSavedIdx <- r$tree_saved_idx %||% 0L
  nSavedPerRun <- if (is.finite(mcmc$nIter)) {
    as.integer((mcmc$nIter - mcmc$warmup) / mcmc$thin)
  } else {
    2000L
  }
  nTreePerRun <- as.integer(ceiling(nSavedPerRun / treeEvery))

  if (isStreaming) {
    convWindowSize <- max(convWindowSize, r$conv_size %||% 0L)
    priorRows <- .PriorWindowRows(r, logFilePath, paramNames, convWindowSize)
    # Clear stale streaming fields before merging fresh buffers (resume path).
    r$flush_idx <- NULL; r$flushed     <- NULL
    r$conv_head <- NULL; r$conv_filled <- NULL
    r$flush_buf <- NULL; r$flush_iter  <- NULL
    r$conv_window <- NULL
    bufs <- .InitStreamBuffers(length(paramNames), paramNames,
                               mcmc$bufferSize, convWindowSize)
    r <- .SeedConvWindow(c(r, bufs), priorRows)
    r$saved_idx      <- savedIdx
    r$tree_saved_idx <- treeSavedIdx
    if (is.null(r$tree_samples)) r$tree_samples <- vector("list", 0L)
  } else {
    if (is.null(r$samples)) {
      # Fresh run
      r$samples <- matrix(NA_real_, nrow = nSavedPerRun,
                          ncol = length(paramNames),
                          dimnames = list(NULL, paramNames))
      r$tree_samples <- vector("list", nTreePerRun)
    } else if (is.finite(mcmc$nIter)) {
      # Resuming: extend matrix if needed
      currentRows <- nrow(r$samples)
      if (currentRows < nSavedPerRun) {
        extra <- matrix(NA_real_, nrow = nSavedPerRun - currentRows,
                        ncol = ncol(r$samples),
                        dimnames = list(NULL, colnames(r$samples)))
        r$samples <- rbind(r$samples, extra)
      }
      if (length(r$tree_samples) < nTreePerRun) {
        r$tree_samples <- c(r$tree_samples,
                            vector("list", nTreePerRun - length(r$tree_samples)))
      }
    }
    r$saved_idx      <- savedIdx
    r$tree_saved_idx <- treeSavedIdx
  }

  # M-126: Rho estimation buffer for 2D joint Bactrian moves.
  # During warmup, C++ saves no samples (nSaved=0), so we accumulate
  # cold-chain state snapshots after each batch instead.
  rhoSampleBuf <- r$rhoSampleBuf
  rhoCols <- intersect(c("tree_length", "rate_log_sd", "rate_loss", "rate_neo"),
                       paramNames)

  # --- Batch loop constants ---
  # Adaptive batch size (M-106): fewer iterations per batch during warmup
  # (for tuning adaptation responsiveness), larger batches during sampling
  # to minimize R<->C++ round-trip overhead (90%+ of CPU at batchSize=200).
  warmupBatch   <- 500L
  tuningBatch   <- 500L
  samplingBatch <- 5000L
  moveNames     <- vapply(moves, `[[`, character(1), "name")
  moveWeights   <- vapply(moves, `[[`, numeric(1), "weight")
  moveWeights   <- moveWeights / sum(moveWeights)
  names(moveWeights) <- moveNames
  r <- .AlignRunCounts(r, moveNames)

  # M-149 #2: restore adapted weights from checkpoint / previous run
  if (!is.null(resumeMoveWeights)) {
    common <- intersect(names(resumeMoveWeights), moveNames)
    if (length(common) > 0L) {
      moveWeights[common] <- resumeMoveWeights[common]
      moveWeights <- moveWeights / sum(moveWeights)
    }
  }

  moveDim       <- vapply(moves, function(m) m$dim %||% 1L, integer(1L))
  names(moveDim) <- moveNames
  # SBC-WARMUP-002: identify scalar-target moves whose adapted weight must
  # not be driven to the global floor by the softmax scheduler. The
  # log(dim) term in the score formula gives multi-parameter moves an
  # arithmetic advantage (e.g. kPrime dim=nTrans ~30 -> +3.4 nats); at
  # temp=0.5 this is enough to crush dim=1 scale moves to wMin even when
  # their acceptance rate is healthy.
  scalarFloorMoves <- .ScalarFloorMoves(moves)
  # M-171: index for warmup-phase sweep frequency reduction (NA = no trans chars)
  gibbsKpIdx <- match("gibbs_kPrime", moveNames)
  moveTypeCodes <- vapply(moves, .MoveTypeCode, integer(1L))
  # Slice param index: 0=treeLength, 1=rateLoss, 2=rateLogSd, 3=rateNeo, 4=betaScale
  sliceParamCodes <- vapply(moves, function(m) m$sliceParamIdx %||% 0L, integer(1L))
  # Per-move integer parameter.
  # nCats: for dirichlet_branch / local_dirichlet (intWalkWindow carries nCats).
  # classIdx: for scale_class_rate_log_sd (1-based index passed via charIdx).
  # dim: for dirichlet_simplex_class_w (intWalkWindow carries nClasses).
  moveIntParams <- vapply(moves, function(m) {
    if (!is.null(m$nCats)) as.integer(m$nCats)
    else if (!is.null(m$classIdx)) as.integer(m$classIdx)
    else if (!is.null(m$type) && m$type == "dirichlet_simplex_class_w")
      as.integer(m$dim %||% 0L)
    else 0L
  }, integer(1L))
  transIdx      <- which(mkd$type == "transformational")
  transIdx0     <- if (length(transIdx) > 0L) transIdx - 1L else integer(0L)
  hasNeo        <- any(mkd$type == "neomorphic")

  # Plan §7.4: under marginal_k mode, kPrime_i columns are pinned to kObs_i
  # and carry no information.  The raw C++ scalar_samples matrix still emits
  # them (C++ is unchanged), so we strip them in R before writing to the
  # trace/buffer.  kPrimeRawIdx is the 1-based column range to drop from the
  # raw C++ row; it is empty under sampled_k or when nTrans == 0.
  marginalK <- identical(model$likelihoodMode, "marginal_k")
  kPrimeRawIdx <- if (marginalK && length(transIdx) > 0L) {
    # Raw layout: ..., topo_hash, kPrime_1..nTrans, br_1..nEdge. `brColStart`
    # indexes the stored (stripped) layout, where br_1 takes kPrime_1's place.
    brColStart - 1L + seq_along(transIdx)
  } else {
    integer(0L)
  }
  rawBrColStart <- brColStart + length(kPrimeRawIdx)

  moveTypes <- vapply(moves, `[[`, character(1), "type")
  phase <- r$phase %||% (if (startIter <= mcmc$warmup) "Warmup" else "Sample")
  gibbsWarmupFactor <- mcmc$gibbsWarmupFactor %||% (1/3)
  # Every warmup batch end caps gibbs_kPrime and extends logPostHistory.
  resumedCapped <- !is.null(resumeMoveWeights) && phase == "Warmup" &&
    length(r$logPostHistory) > 0L
  # Resumed weights may carry the warmup cap on gibbs_kPrime; pins derived
  # from them would shrink by the cap at every resume (#302).
  if (is.null(r$autoPins)) {
    r$autoPins <- moveWeights[moveTypes %in% .kAlwaysAcceptTypes]
    if (resumedCapped && "gibbs_kPrime" %in% names(r$autoPins) &&
        gibbsWarmupFactor < 1) {
      r$autoPins[["gibbs_kPrime"]] <-
        r$autoPins[["gibbs_kPrime"]] / gibbsWarmupFactor
    }
  }
  pinnedWeights <- .SchedulePins(
    moveWeights, moveTypes, .ResolvePinnedWeights(mcmc$moveWeights, moveNames),
    basePins = r$autoPins
  )
  if (!is.null(pinnedWeights)) {
    moveWeights <- .NormalizeMoveWeights(moveWeights, pinnedWeights)
    if (resumedCapped) {
      moveWeights <- .WarmupGibbsCap(moveWeights, pinnedWeights, gibbsKpIdx,
                                     factor = gibbsWarmupFactor)
    }
  }

  # Ensure chain_time_ns exists (may be absent in older checkpoints)
  if (is.null(r$chain_time_ns)) {
    r$chain_time_ns <- vector("list", nChains)
    for (ch in seq_len(nChains)) {
      r$chain_time_ns[[ch]] <- numeric(length(moves))
      names(r$chain_time_ns[[ch]]) <- moveNames
    }
  }

  startTime     <- proc.time()["elapsed"]
  adaptSecBase  <- r$adaptSec %||% 0
  hasProgressFn <- !is.null(mcmc$progressFn) && !is.null(mcmc$plotEvery) &&
    mcmc$plotEvery > 0L

  # --- Three-phase state machine ---
  # Phases: "Warmup" -> "Tuning" -> "Sample"
  # M-141: wall-clock start of sample phase (for ETA estimation)
  sampleWallStart <- if (phase == "Sample") startTime else NA_real_
  etaStr          <- NULL

  # Stabilisation detector state (Warmup phase)
  logPostHistory     <- r$logPostHistory %||% numeric(0)
  nStableConsecutive <- r$nStableConsecutive %||% 0L
  # Anchor iteration for warmup ETA. Fixed at minWarmup initially; only
  # advances when a confirmed stable-check streak resets (prevCount > 0 -> 0),
  # so the displayed ETA doesn't slide forward every batch while the chain is
  # still in the pre-check or non-stabilising phase.
  warmupAnchor       <- r$warmupAnchor %||% mcmc$minWarmup

  # Tuning phase state
  tuningIterUsed   <- r$tuningIterUsed %||% 0L
  tuningRoundsDone <- r$tuningRoundsDone %||% 0L
  tuningBuf        <- NULL
  tuningBufIdx     <- 0L
  tuningTreeBuf    <- list()
  topologyMoves    <- which(.MoveCategory(moveNames) == "Topology")
  # Scored whenever the topology is free, not only under minTreeEss: priced
  # on cost alone, topology moves lose weight they cannot win back (#222).
  tuneWithTreeEss  <- length(topologyMoves) > 0L &&
    requireNamespace("TreeDist", quietly = TRUE)
  tuningWindowSec  <- 0
  bestMinEssPerSec <- -Inf
  bestMinEss       <- NA_real_
  bestFrozen       <- NA
  bestWeights      <- moveWeights
  tuningEverMoved  <- r$tuningEverMoved %||% FALSE
  tuningFreezeStreak <- r$tuningFreezeStreak %||% 0L
  convStreak       <- .ResumedStreak(r, mcmc)
  # A checkpoint that predates the count may hold rows its streak counted.
  checkedIdx       <- min(r$checked_idx %||% savedIdx, savedIdx)
  priorSampleSec   <- r$sample_sec %||% 0
  warnedStuckTopology <- r$warnedStuckTopology %||% FALSE
  tuningCandidates <- list()
  tuningCandIdx    <- 0L
  incumbentRemeasured <- FALSE
  roundStartIter   <- tuningIterUsed
  windowStartIter  <- tuningIterUsed
  # Rho is estimated from the first Tuning window, then frozen for the bandit.
  rhoPending       <- r$rhoPending %||% FALSE
  effectiveTuningBudget <- r$effectiveTuningBudget %||% mcmc$tuningBudget
  nTuningWindows   <- 4L
  tuningWindowSamples <- .TuningWindowSamples(
    effectiveTuningBudget, mcmc$thin, tuningBatch, nTuningWindows
  )

  # M-149: Re-allocate tuning infrastructure on Tuning-phase resume.
  # The tuningBuf is normally allocated at the Warmup->Tuning transition,
  # but that code doesn't re-run on resume.  Without this, the first saved
  # sample during Tuning hits nrow(NULL) -> crash.
  if (phase == "Tuning") {
    tuningBufSize <- as.integer(effectiveTuningBudget / mcmc$thin) + 100L
    tuningBuf <- matrix(NA_real_, nrow = tuningBufSize,
                        ncol = length(paramNames),
                        dimnames = list(NULL, paramNames))
    # A checkpoint taken mid-round holds the candidate then on trial. Resume
    # the round where it stood, so that candidate still has to beat the best
    # so far (#221); only the interrupted window is run again.
    savedRound <- r[["tuningRound"]]
    if (identical(names(savedRound$bestWeights), moveNames)) {
      tuningCandidates    <- savedRound$candidates
      tuningCandIdx       <- savedRound$candIdx
      incumbentRemeasured <- savedRound$remeasured
      roundStartIter      <- savedRound$startIter
      bestMinEssPerSec    <- savedRound$bestRate
      bestMinEss          <- savedRound$bestEss
      bestFrozen          <- savedRound$bestFrozen
      bestWeights         <- savedRound$bestWeights
      window <- r[["tuningWindow"]]
      if (is.null(window)) {
        # A checkpoint that predates `tuningWindow` runs the window again, so
        # its batches are not charged.
        tuningIterUsed   <- savedRound$windowStart %||% tuningIterUsed
        r$tuningIterUsed <- tuningIterUsed
      } else {
        tuningBufIdx <- nrow(window$buf)
        if (tuningBufIdx > nrow(tuningBuf)) tuningBuf <- window$buf
        tuningBuf[seq_len(tuningBufIdx), ] <- window$buf
        tuningTreeBuf   <- window$trees
        tuningWindowSec <- window$sec
      }
      windowStartIter     <- savedRound$windowStart %||% tuningIterUsed
      moveWeights <- if (tuningCandIdx > 0L) {
        tuningCandidates[[tuningCandIdx]]
      } else {
        bestWeights
      }
    } else {
      bestWeights <- moveWeights
      tuningCandidates <- .PerturbMoveWeights(
        moveWeights, pinnedWeights, moveNames, nPerturbations = 3L,
        scalarFloorMoves = scalarFloorMoves
      )
    }
  }

  # The C++ warmup parameter controls when samples are saved.
  # During Warmup: set to Inf so no samples saved.
  # During Tuning: set to 0 so all samples saved (collected into tuning buffer).
  # During Sample: set to 0 so all samples saved (collected into main storage).
  cppWarmup <- if (phase == "Warmup") mcmc$warmup else 0L

  weightsLogged <- phase == "Sample"
  thinAdapted   <- isTRUE(r$thinAdapted)

  # --- Progress bar (M-097 rotating ticker) ---
  coldLogpost    <- {s <- get_mcmc_state(r$chainStates[[1]]); s$logPost}
  recentAcc      <- 0
  batchEnd       <- startIter - 1L
  phaseLabel     <- phase
  progressLabel  <- if (startIter == 1L) "MCMC" else "Resuming MCMC"
  progressTotal  <- if (is.finite(mcmc$nIter)) {
    if (startIter == 1L) mcmc$nIter else mcmc$nIter - startIter + 1L
  } else NA

  tickerPage  <- ""
  tickerPages <- if (phase == "Tuning") {
    "minESS/s: ?"
  } else if (phase == "Warmup") {
    sprintf("warmup: ~%d iter", mcmc$warmup)
  } else {
    "minESS: ?"
  }
  logPWidth   <- 5L

  .ProgressBar(
    progressLabel,
    total  = progressTotal,
    format = "{tickerPage}",
    format_done = "{tickerPage}",
    clear  = FALSE
  )

  stopReason <- "max_iter"
  actualIter <- startIter - 1L

  # Under an orchestrator a save holds every run, so a kill part way through
  # this run resumes the whole job from here; a parallel worker, which has no
  # `shared`, writes its own run to its own file.
  Checkpoint <- function(r) {
    if (is.null(checkpointFile)) return(invisible())
    if (is.null(shared$mcmc)) {
      .SaveCheckpoint(list(r), mcmc, r$actual_iter, paramNames, checkpointFile,
                      moveWeights = r$moveWeights, phase = r$phase,
                      model = model)
    } else {
      allRuns <- shared$runs
      allRuns[[runIdx]] <- r
      iter <- max(vapply(allRuns, function(x) as.numeric(x$actual_iter %||% 0),
                         numeric(1)))
      .SaveCheckpoint(allRuns, shared$mcmc, iter, paramNames, checkpointFile,
                      moveWeights = r$moveWeights, phase = r$phase,
                      model = model, serialPhase = shared$serialPhase)
    }
  }
  # `serialChains` holds the chains at the end of the current batch; nothing
  # between batches advances them.
  serialChains <- NULL
  Publish <- function(r) {
    r$chains      <- serialChains
    r$chainStates <- NULL
    shared$runs[[runIdx]] <- r
  }

  # Callbacks, checks and the cancel file are polled between C++ calls, so a
  # call must end on each plotEvery and checkEvery boundary (#327).
  callEvery <- c(if (isTRUE(mcmc$checkEvery > 0L)) mcmc$checkEvery,
                 if (hasProgressFn) mcmc$plotEvery)
  # Warmup adapts on whole batches: a boundary splits the C++ call, not the
  # batch, so that a display setting cannot change when warmup ends.
  # A checkpoint taken part way through a batch resumes it.
  warmupBatchEnd <- as.integer(min(r$warmupBatchEnd %||% (startIter - 1L),
                                   mcmc$nIter))
  warmupCounts   <- r$warmupCounts
  if (!identical(ncol(warmupCounts$propose_counts), length(moveNames))) {
    warmupCounts <- NULL
  }

  # --- Main batch loop ---
  batchStart <- startIter
  repeat {
    # A resume may start past a lowered nIter, with nothing left to run.
    if (is.finite(mcmc$nIter) && batchStart > mcmc$nIter) break
    # A Tuning round that cannot end before nIter would spend the rest of the
    # run without sampling: stop now, and say so.
    if (phase == "Tuning" && tuningIterUsed == roundStartIter &&
        is.finite(mcmc$nIter)) {
      needIter <- .MinTuningIter(tuningWindowSamples, mcmc$thin, tuningBatch,
                                 nTuningWindows, rhoPending)
      # A Phase 2 epoch ends early, but the round can run on in the next.
      leftIter <- (mcmc$jobNIter %||% mcmc$nIter) - batchStart + 1L
      if (needIter >= leftIter) {
        cli::cli_warn(c(
          "Tuning needs {needIter} more iterations before it can end, but \
           only {leftIter} remain.",
          "!" = "Run {runIdx} stops at iteration {batchStart - 1L} without \
                 sampling.",
          "i" = "Raise {.arg nIter}, or set {.code autoTune = FALSE}."
        ))
        Checkpoint(r)
        stopReason <- "too_short"
        break
      }
    }
    batchPhase <- phase
    # Batch size depends on phase
    batchSize <- switch(phase,
      Warmup  = warmupBatch,
      Tuning  = tuningBatch,
      Sample  = samplingBatch
    )
    batchEnd <- batchStart + batchSize - 1L
    if (is.finite(mcmc$nIter)) batchEnd <- min(batchEnd, mcmc$nIter)
    # Don't straddle the warmup boundary: end at maxWarmup so adaptation fires
    if (phase == "Warmup" && batchEnd > mcmc$warmup)
      batchEnd <- mcmc$warmup
    if (phase == "Warmup") {
      if (warmupBatchEnd < batchStart) warmupBatchEnd <- batchEnd
      batchEnd <- warmupBatchEnd
    }
    batchEnd <- as.integer(min(batchEnd, .NextMultiple(batchStart, callEvery)))
    nBatch   <- batchEnd - batchStart + 1L

    scaleTunings <- .BuildScaleTuningMatrix(r$chain_tuning, moves)
    sliceWidths  <- .BuildSliceWidthMatrix(r$chain_tuning, moves)
    jointRhos    <- .BuildJointRhoMatrix(r$chain_rhos, moves, nChains)
    bsTunings    <- vapply(r$chain_tuning,
                           function(t) t$beta_simplex, numeric(1L))
    iwWins       <- vapply(r$chain_tuning,
                           function(t) .IntWalkWindow(t$int_walk_window),
                           integer(1L))
    blockKpWins  <- vapply(r$chain_tuning,
                           function(t) .IntWalkWindow(t$block_kprime_window),
                           integer(1L))

    .CheckMoveWeights(moveWeights)
    batchClock <- proc.time()[["elapsed"]]
    result <- .RunBatch(
      mcmcData, r$chainStates, r$betas,
      moveTypeCodes, transIdx0, sliceParamCodes, moveWeights,
      scaleTunings, bsTunings, iwWins, moveIntParams,
      sliceWidths, jointRhos,
      nBatch, batchStart, cppWarmup, mcmc$thin,
      hasNeo, nEdge,
      mcmc$cacheBonus, blockKpWins, r$pt_carry
    )
    r$pt_carry <- result$pt_carry
    # A tuning window is charged for its batches alone: checkpoints and
    # progress callbacks between them would fall on fixed slots (#220).
    batchSec <- proc.time()[["elapsed"]] - batchClock
    if (phase != "Sample") {
      r$adaptSec <- adaptSecBase + proc.time()[["elapsed"]] - startTime
    }

    # Accept/propose counts, timing (M-092), and slice expansion counts
    for (ch in seq_len(nChains)) {
      r$chain_accept[[ch]]  <- r$chain_accept[[ch]]  +
        as.integer(result$accept_counts[ch, ])
      r$chain_propose[[ch]] <- r$chain_propose[[ch]] +
        as.integer(result$propose_counts[ch, ])
      r$chain_time_ns[[ch]] <- r$chain_time_ns[[ch]] +
        as.numeric(result$move_time_ns[ch, ])
      r$chain_slice_exp[[ch]] <- r$chain_slice_exp[[ch]] +
        as.numeric(result$slice_expansions[ch, ])
    }
    if (nChains > 1L) {
      r$swap_accept  <- r$swap_accept  + result$swap_accept
      r$swap_propose <- r$swap_propose + result$swap_propose
      # PT-RT-001: accumulate round-trip count (canonical PT mixing diagnostic).
      r$round_trip_count <- (r$round_trip_count %||% 0L) +
                            (result$round_trip_count %||% 0L)
    }

    if (phase == "Warmup") {
      warmupCounts <- .AddCounts(warmupCounts, result[
        c("accept_counts", "propose_counts", "slice_expansions")])
    }

    # --- Sample handling depends on phase ---
    nSaved <- result$n_saved
    if (phase == "Sample" && nSaved > 0L) {
      # C++ keeps every iteration that is a multiple of `thin`. Counting rows
      # back from `saved_idx` instead would re-date them all once thin adapts.
      firstIter   <- mcmc$thin * ceiling(batchStart / mcmc$thin)
      sampleIters <- seq.int(firstIter, by = mcmc$thin, length.out = nSaved)
      stopifnot(sampleIters[nSaved] <= batchEnd,
                sampleIters[nSaved] + mcmc$thin > batchEnd)
      # Save to main storage (posterior samples)
      for (i in seq_len(nSaved)) {
        r$saved_idx <- r$saved_idx + 1L
        row <- result$scalar_samples[i, ]
        # Plan §7.4: strip no-op kPrime_ columns before writing to the trace.
        # Keep the raw `row` intact below for tree reconstruction (via
        # rawBrColStart).
        bufRow <- if (length(kPrimeRawIdx) > 0L) row[-kPrimeRawIdx] else row

        if (isStreaming) {
          r <- .AddToStreamBuffer(r, bufRow, sampleIters[i], logFilePath,
                                  mcmc$bufferSize)
        } else {
          if (r$saved_idx > nrow(r$samples)) {
            n <- nrow(r$samples)
            extra <- matrix(NA_real_, nrow = n, ncol = ncol(r$samples),
                            dimnames = list(NULL, colnames(r$samples)))
            r$samples <- rbind(r$samples, extra)
          }
          r$samples[r$saved_idx, ] <- bufRow
        }

        # Tree storage: only on treeThin boundary
        if (r$saved_idx %% treeEvery == 0L) {
          r$tree_saved_idx <- r$tree_saved_idx + 1L
          if (r$tree_saved_idx > length(r$tree_samples)) {
            n <- max(length(r$tree_samples), 1L)
            r$tree_samples <- c(r$tree_samples, vector("list", n))
          }
          tl    <- row[3L]
          relBr <- row[rawBrColStart:(rawBrColStart + nEdge - 1L)]
          curTree <- .EdgeToTree(result$edge_samples[[i]], tl * relBr,
                                 tipLabels)
          r$tree_samples[[r$tree_saved_idx]] <- curTree
          if (!is.null(treeFile))
            .AppendText(paste0(ape::write.tree(curTree), "\n"), treeFile)
        }
      }
    } else if (phase == "Tuning" && nSaved > 0L) {
      # Collect into tuning buffer (discarded after tuning)
      for (i in seq_len(nSaved)) {
        tuningBufIdx <- tuningBufIdx + 1L
        if (tuningBufIdx > nrow(tuningBuf)) {
          extra <- matrix(NA_real_, nrow = nrow(tuningBuf),
                          ncol = ncol(tuningBuf),
                          dimnames = list(NULL, colnames(tuningBuf)))
          tuningBuf <- rbind(tuningBuf, extra)
        }
        {
          rawRow <- result$scalar_samples[i, ]
          tuningBuf[tuningBufIdx, ] <- if (length(kPrimeRawIdx) > 0L) {
            rawRow[-kPrimeRawIdx]
          } else {
            rawRow
          }
        }

        # Store trees during tuning for tree-ESS-aware bandit
        if (tuneWithTreeEss) {
          row <- result$scalar_samples[i, ]
          tl    <- row[3L]
          relBr <- row[rawBrColStart:(rawBrColStart + nEdge - 1L)]
          tuningTreeBuf[[tuningBufIdx]] <- .EdgeToTree(
            result$edge_samples[[i]], tl * relBr, tipLabels
          )
        }
      }
    }

    # ===== PHASE-SPECIFIC LOGIC =====

    # Cold-chain state (reused for rho estimation + progress bar)
    s <- get_mcmc_state(r$chainStates[[1]])
    coldLogpost <- s$logPost

    if (phase == "Warmup" && batchEnd == warmupBatchEnd) {
      # --- Warmup: adapt tuning, temperatures, and move weights ---
      # Step sizes and slice widths read the counts since their last
      # update: a cumulative rate is dominated by steps already replaced, so
      # a multiplicative update driven by it keeps correcting an error that
      # has gone (#79). Move weights keep the cumulative counts.
      for (ch in seq_len(nChains)) {
        batchAccept <- stats::setNames(
          as.integer(warmupCounts$accept_counts[ch, ]), moveNames)
        batchPropose <- stats::setNames(
          as.integer(warmupCounts$propose_counts[ch, ]), moveNames)
        batchSliceExp <- stats::setNames(
          as.numeric(warmupCounts$slice_expansions[ch, ]), moveNames)
        r$chain_tuning[[ch]] <- .AdaptTuning(
          r$chain_tuning[[ch]], batchAccept, batchPropose, moves
        )
        r$chain_tuning[[ch]] <- .AdaptSliceWidths(
          r$chain_tuning[[ch]], batchPropose, batchSliceExp, moves
        )
        spent <- .TuningWindowSpent(batchPropose, moves)
        for (counts in names(warmupCounts)) {
          warmupCounts[[counts]][ch, spent] <- 0L
        }
      }
      if (nChains > 1L) {
        oldBetas <- r$betas
        r$betas <- .AdaptTemperatures(r$betas, r$swap_accept, r$swap_propose,
                                      heatMax = mcmc$heatMax %||% 0.5)
        # Swap rates are measured on the current ladder alone, so they
        # restart whenever it moves; result$swap_rates then reports the
        # ladder that Sample ran on (#306).
        if (!identical(as.numeric(r$betas), as.numeric(oldBetas))) {
          r$swap_accept[]  <- 0L
          r$swap_propose[] <- 0L
        }
        # PT-RT-001: surface ladder-too-coarse warning at most once per run.
        lw <- attr(r$betas, "ladder_warning")
        if (!is.null(lw) && !isTRUE(r$ladder_warning_emitted)) {
          cli::cli_warn(c("!" = lw))
          r$ladder_warning_emitted <- TRUE
        }
      }
      # Adaptive move weight scheduling (M-092): acceptances per wall-clock
      # second.
      # Anneal softmax temperature relative to an adaptive warmup horizon:
      # the projected total warmup length based on remaining stabilisation
      # checks.  Monotonic: as iterations grow and stability accumulates,
      # warmupProgress only increases.
      nStableRequired <- 3L
      # Anchor-based horizon: does not slide with batchEnd while the chain is
      # in a non-stabilising streak. stabCheckPeriod matches the windowSize=10
      # hardcoded in .CheckStabilisation() x warmupBatch (actual check interval).
      stabCheckPeriod <- 10L * warmupBatch
      warmupHorizon <- max(mcmc$minWarmup,
                           warmupAnchor + nStableRequired * stabCheckPeriod)
      warmupHorizon <- min(warmupHorizon, mcmc$warmup)  # cap at maxWarmup
      moveWeights <- .AdaptMoveWeights(
        moveWeights, r$chain_accept[[1L]], r$chain_propose[[1L]],
        r$chain_time_ns[[1L]], moveNames, moveDim = moveDim,
        pinnedWeights = pinnedWeights,
        scalarFloorMoves = scalarFloorMoves,
        warmupProgress = min(1, batchEnd / warmupHorizon)
      )

      # M-171: Reduce Gibbs kPrime sweep frequency during warmup.
      # The sweep costs ~200 ms/call and pinned at weight prop. nTrans; calling
      # it at 1/3 weight cuts warmup sweep overhead ~3x while int_walk and
      # block_shift moves maintain k' exploration between sweeps. Full weight
      # is restored at the Warmup->Tuning/Sample transition below.
      moveWeights <- .WarmupGibbsCap(moveWeights, pinnedWeights, gibbsKpIdx,
                                      factor = gibbsWarmupFactor)

      tickerPages <- sprintf("warmup: ~%d iter", max(warmupHorizon, batchEnd))

      # M-126: Accumulate cold-chain state snapshots for rho estimation.
      # C++ saves no samples during warmup, so we use the chain state
      # after each batch (already queried for the progress bar above).
      rhoSampleBuf <- .AccumulateRhoSnapshot(rhoSampleBuf, s, hasNeo, rhoCols)
      r$rhoSampleBuf <- rhoSampleBuf
      newRhos <- .EstimateJointRhos(rhoSampleBuf, hasNeo,
                                    prior = r$chain_rhos[[1L]])
      for (ch in seq_len(nChains)) {
        r$chain_rhos[[ch]] <- newRhos
      }

      # Stabilisation detection
      logPostHistory <- c(logPostHistory, coldLogpost)
      r$logPostHistory <- logPostHistory
      if (batchEnd >= mcmc$minWarmup) {
        stabResult <- .CheckStabilisation(
          logPostHistory, nStableConsecutive
        )
        prevNStableConsecutive <- nStableConsecutive
        nStableConsecutive <- stabResult$nStableConsecutive
        r$nStableConsecutive <- nStableConsecutive
        # Advance anchor only when a confirmed streak resets: prevCount > 0 -> 0.
        # Early-exit zeros (not enough data yet) don't advance the anchor.
        if (nStableConsecutive == 0L && prevNStableConsecutive > 0L) {
          warmupAnchor   <- batchEnd
          r$warmupAnchor <- warmupAnchor
        }

        if (stabResult$stable || batchEnd >= mcmc$warmup) {
          # M-171: Restore gibbs_kPrime to full pinned weight before Tuning/Sample.
          moveWeights <- .RestoreGibbsCap(moveWeights, pinnedWeights, gibbsKpIdx)
          r$rhoSampleBuf <- NULL

          # Transition: Warmup -> Tuning (or Sample if autoTune = FALSE)
          if (batchEnd >= mcmc$warmup && !stabResult$stable) {
            cli::cli_warn(
              "Warmup reached {.arg maxWarmup} ({mcmc$warmup}) without stabilisation."
            )
          } else {
            .AlertSuccess(
              "Chain stabilised at iteration {batchEnd}."
            )
          }

          if (mcmc$autoTune) {
            phase      <- "Tuning"
            r$phase    <- phase
            phaseLabel <- "Tuning"
            cppWarmup  <- 0L
            # Scale tuning budget: ensure each candidate window has enough
            # samples for meaningful ESS. 4 windows per round (current + 3
            # perturbations), ~100 samples each.
            scaledBudget <- as.integer(
              mcmc$thin * .kTuningWindowSamples * nTuningWindows
            )
            # On a finite run, size windows to half the iterations left.
            effectiveTuningBudget <- max(mcmc$tuningBudget, scaledBudget)
            if (is.finite(mcmc$nIter)) {
              effectiveTuningBudget <- min(effectiveTuningBudget,
                                           (mcmc$nIter - batchEnd) %/% 2L)
            }
            r$effectiveTuningBudget <- effectiveTuningBudget
            tuningWindowSamples <- .TuningWindowSamples(
              effectiveTuningBudget, mcmc$thin, tuningBatch, nTuningWindows
            )
            # Allocate tuning buffer
            tuningBufSize <- as.integer(effectiveTuningBudget / mcmc$thin) + 100L
            tuningBuf <- matrix(NA_real_, nrow = tuningBufSize,
                                ncol = length(paramNames),
                                dimnames = list(NULL, paramNames))
            tuningBufIdx     <- 0L
            tuningTreeBuf    <- list()
            tuningWindowSec  <- 0
            # Reset acceptance/timing counters for clean tuning measurement
            for (ch in seq_len(nChains)) {
              r$chain_accept[[ch]][]    <- 0L
              r$chain_propose[[ch]][]   <- 0L
              r$chain_time_ns[[ch]][]   <- 0
              r$chain_slice_exp[[ch]][] <- 0
            }
            bestMinEssPerSec <- -Inf
            bestMinEss       <- NA_real_
            bestFrozen       <- NA
            bestWeights      <- moveWeights
            tuningFreezeStreak <- 0L
            tuningCandidates <- .PerturbMoveWeights(
              moveWeights, pinnedWeights, moveNames,
              nPerturbations = 3L, scalarFloorMoves = scalarFloorMoves
            )
            tuningCandIdx    <- 0L
            incumbentRemeasured <- FALSE
            roundStartIter   <- tuningIterUsed
            windowStartIter  <- tuningIterUsed
            # Warmup snapshots rho's inputs once a batch, too sparsely to
            # estimate it in under 50 batches (#301).
            rhoPending       <- any(moveTypes == "joint_2d")
            r$rhoPending     <- rhoPending
            tickerPages      <- "minESS/s: ?"
          } else {
            # Skip tuning, go straight to Sample
            phase      <- "Sample"
            r$phase    <- phase
            phaseLabel <- "Sample"
            cppWarmup  <- 0L
            # Warmup snapshots rho's inputs once a batch, too sparsely to
            # estimate it in under 50 batches, so the first Sample rows do.
            rhoPending   <- any(moveTypes == "joint_2d") &&
              NROW(rhoSampleBuf) < 50L
            r$rhoPending <- rhoPending
            rhoSampleBuf <- NULL
            # Acceptance is reported for the Sample phase alone.
            for (ch in seq_len(nChains)) {
              r$chain_accept[[ch]][]    <- 0L
              r$chain_propose[[ch]][]   <- 0L
              r$chain_time_ns[[ch]][]   <- 0
              r$chain_slice_exp[[ch]][] <- 0
            }
            sampleWallStart <- proc.time()["elapsed"]
            if (isStreaming && !is.null(logFilePath))
              .LogMoveWeights(moveWeights, moveNames, logFilePath)
            .PrintMoveWeights(moveWeights, moveNames)
            weightsLogged <- TRUE
            tickerPages   <- "minESS: ?"
          }
        }
      }
    } else if (phase == "Tuning") {
      # --- Tuning: min-ESS/s perturbation bandit ---
      tuningIterUsed <- tuningIterUsed + nBatch
      r$tuningIterUsed <- tuningIterUsed
      tuningWindowSec <- tuningWindowSec + batchSec

      # Fix the proposal geometry before the bandit scores any window: rho
      # moving under it would confound candidates with the correlation (#83).
      if (rhoPending && tuningBufIdx >= max(tuningWindowSamples, 50L)) {
        newRhos <- .EstimateJointRhos(
          tuningBuf[seq_len(tuningBufIdx), , drop = FALSE], hasNeo,
          prior = r$chain_rhos[[1L]]
        )
        for (ch in seq_len(nChains)) {
          r$chain_rhos[[ch]] <- newRhos
          r$chain_accept[[ch]][]    <- 0L
          r$chain_propose[[ch]][]   <- 0L
          r$chain_time_ns[[ch]][]   <- 0
          r$chain_slice_exp[[ch]][] <- 0
        }
        rhoPending      <- FALSE
        r$rhoPending    <- FALSE
        tuningBufIdx    <- 0L
        tuningTreeBuf   <- list()
        tuningWindowSec <- 0
        roundStartIter  <- tuningIterUsed
        windowStartIter <- tuningIterUsed
      }

      # Evaluate current weight vector after each tuning window
      if (!rhoPending && tuningBufIdx >= tuningWindowSamples) {
        currentRate <- .MinEssRate(
          tuningBuf[seq_len(tuningBufIdx), , drop = FALSE],
          tuningWindowSec,
          tuningTrees = if (tuneWithTreeEss && tuningBufIdx >= 20L) {
            tuningTreeBuf[seq_len(tuningBufIdx)]
          },
          fixedCols = mcmc$fixedCols
        )
        currentEssPerSec <- currentRate[["rate"]]

        if (!is.na(currentEssPerSec)) {
          tickerPages <- sprintf("minESS/s: %.2f", currentEssPerSec)
          topologyCut <- sum(moveWeights[topologyMoves]) <
            sum(bestWeights[topologyMoves]) * (1 - sqrt(.Machine$double.eps))
          if (.BeatsIncumbent(currentEssPerSec, currentRate[["ess"]],
                              bestMinEssPerSec, bestMinEss,
                              candFrozen = currentRate[["frozen"]],
                              bestFrozen = bestFrozen,
                              topologyCut = topologyCut,
                              everMoved = tuningEverMoved)) {
            bestMinEssPerSec <- currentEssPerSec
            bestMinEss       <- currentRate[["ess"]]
            bestFrozen       <- currentRate[["frozen"]]
            bestWeights      <- moveWeights
            if (isFALSE(bestFrozen)) {
              tuningEverMoved <- TRUE
              r$tuningEverMoved <- TRUE
            }
          }
        }

        # A re-measured incumbent adds a window that the start-of-round
        # check did not count.
        remeasureFits <- .TuningWindowsFit(
          length(tuningCandidates) + !incumbentRemeasured, mcmc, batchEnd,
          tuningWindowSamples, tuningBatch
        )
        # Move to next candidate or next round
        nextIdx <- .NextTuningWindow(
          tuningCandIdx, currentEssPerSec, length(tuningCandidates),
          remeasured = incumbentRemeasured,
          budgetLeft = tuningIterUsed < effectiveTuningBudget && remeasureFits
        )
        if (nextIdx == 0L) incumbentRemeasured <- TRUE
        tuningCandIdx <- nextIdx
        if (tuningCandIdx <= length(tuningCandidates)) {
          # Try next perturbation candidate, or re-measure the incumbent
          if (tuningCandIdx > 0L) {
            moveWeights <- tuningCandidates[[tuningCandIdx]]
          }
          windowStartIter   <- tuningIterUsed
          tuningBufIdx      <- 0L
          tuningTreeBuf     <- list()
          tuningWindowSec   <- 0
          # Reset counters for clean measurement
          for (ch in seq_len(nChains)) {
            r$chain_accept[[ch]][]    <- 0L
            r$chain_propose[[ch]][]   <- 0L
            r$chain_time_ns[[ch]][]   <- 0
            r$chain_slice_exp[[ch]][] <- 0
          }
        } else {
          # End of round: adopt best weights, start new round
          tuningRoundsDone <- tuningRoundsDone + 1L
          r$tuningRoundsDone <- tuningRoundsDone
          moveWeights <- bestWeights

          payback <- .TuningPayback(
            tuningFreezeStreak,
            adaptSecBase + proc.time()[["elapsed"]] - startTime,
            bestMinEssPerSec, mcmc$minEss, essRuns,
            frozen = isTRUE(bestFrozen)
          )
          tuningFreezeStreak <- payback[["streak"]]
          r$tuningFreezeStreak <- tuningFreezeStreak

          # A round now spans ~100 samples a window, so start another only if
          # one as long as this still fits the budget.
          if (tuningRoundsDone >= mcmc$tuningRounds ||
              2 * tuningIterUsed - roundStartIter > effectiveTuningBudget ||
              payback[["freeze"]]) {
            # Transition: Tuning -> Sample
            phase      <- "Sample"
            r$phase    <- phase
            phaseLabel <- "Sample"
            for (ch in seq_len(nChains)) {
              r$chain_accept[[ch]][]    <- 0L
              r$chain_propose[[ch]][]   <- 0L
              r$chain_time_ns[[ch]][]   <- 0
              r$chain_slice_exp[[ch]][] <- 0
            }
            sampleWallStart <- proc.time()["elapsed"]
            if (isStreaming && !is.null(logFilePath))
              .LogMoveWeights(moveWeights, moveNames, logFilePath)
            .PrintMoveWeights(moveWeights, moveNames)
            if (bestMinEssPerSec > 0) {
              .AlertInfo(
                "Tuning complete ({tuningRoundsDone} round{?s}). Best minESS/s: {sprintf('%.2f', bestMinEssPerSec)}"
              )
            }
            weightsLogged <- TRUE
            tickerPages   <- "minESS: ?"
          } else {
            # Start new round with fresh perturbations
            tuningCandidates <- .PerturbMoveWeights(
              moveWeights, pinnedWeights, moveNames,
              nPerturbations = 3L, scalarFloorMoves = scalarFloorMoves
            )
            tuningCandIdx     <- 0L
            incumbentRemeasured <- FALSE
            roundStartIter    <- tuningIterUsed
            windowStartIter   <- tuningIterUsed
            tuningBufIdx      <- 0L
            tuningTreeBuf     <- list()
            tuningWindowSec   <- 0
            bestMinEssPerSec  <- -Inf
            bestMinEss        <- NA_real_
            bestFrozen        <- NA
            for (ch in seq_len(nChains)) {
              r$chain_accept[[ch]][]    <- 0L
              r$chain_propose[[ch]][]   <- 0L
              r$chain_time_ns[[ch]][]   <- 0
              r$chain_slice_exp[[ch]][] <- 0
            }
          }
        }
      }
    } else if (phase == "Sample" && rhoPending && nSaved > 0L) {
      rows <- result$scalar_samples[seq_len(nSaved), , drop = FALSE]
      if (length(kPrimeRawIdx) > 0L) rows <- rows[, -kPrimeRawIdx, drop = FALSE]
      colnames(rows) <- paramNames
      rhoSampleBuf <- rbind(rhoSampleBuf, rows[, rhoCols, drop = FALSE])
      r$rhoSampleBuf <- rhoSampleBuf
      if (nrow(rhoSampleBuf) >= 50L) {
        newRhos <- .EstimateJointRhos(rhoSampleBuf, hasNeo,
                                      prior = r$chain_rhos[[1L]])
        for (ch in seq_len(nChains)) {
          r$chain_rhos[[ch]] <- newRhos
        }
        rhoPending     <- FALSE
        r$rhoPending   <- FALSE
        r$rhoSampleBuf <- NULL
      }
    }

    r$tuningRound <- if (phase == "Tuning") {
      list(candidates = tuningCandidates, candIdx = tuningCandIdx,
           remeasured = incumbentRemeasured, startIter = roundStartIter,
           bestRate = bestMinEssPerSec, bestEss = bestMinEss,
           bestFrozen = bestFrozen, bestWeights = bestWeights,
           windowStart = windowStartIter)
    }

    # Persist move weights in run state so checkpoints capture them (M-149 #2).
    r$moveWeights <- moveWeights
    r$warmupBatchEnd <- if (phase == "Warmup") warmupBatchEnd
    r$warmupCounts   <- if (phase == "Warmup") warmupCounts
    r$tuningWindow   <- if (phase == "Tuning") {
      list(buf = tuningBuf[seq_len(tuningBufIdx), , drop = FALSE],
           trees = tuningTreeBuf[seq_len(min(tuningBufIdx,
                                             length(tuningTreeBuf)))],
           sec = tuningWindowSec)
    }

    # This run's own position, so a checkpoint taken mid-run resumes it here
    # rather than at the job-wide maximum -- which for a run that lagged
    # behind is a sibling's iteration, past `warmup`, with no warmup at all.
    r$actual_iter <- batchEnd
    r$phase       <- phase

    # Streaming checkpoint: fire when buffer was flushed this batch (Sample)
    if (phase == "Sample" && isStreaming &&
        !is.null(checkpointFile) && isTRUE(r$flushed)) {
      if (r$flush_idx > 0L) {
        .FlushBuffer(r$flush_buf, r$flush_idx, r$flush_iter, logFilePath)
        r$flush_idx <- 0L
      }
      r$flushed <- FALSE
      Checkpoint(r)
    }

    # Warmup/tuning checkpoint at checkEvery intervals so long warmups
    # are recoverable.  No samples to flush -- just save chain state.
    if (phase != "Sample" && !is.null(checkpointFile) &&
        !is.null(mcmc$checkEvery) && mcmc$checkEvery > 0L &&
        (batchEnd %/% mcmc$checkEvery) >
          ((batchStart - 1L) %/% mcmc$checkEvery)) {
      Checkpoint(r)
    }

    # Update shared state for interrupt-safe checkpointing (M-149).
    # The interrupt handler in .RunWithRecovery() reads from this env.
    # The chains are copied, not referenced: the next batch advances them in
    # place, and an interrupt part way through it would save them ahead of
    # this batch's iteration and counts.
    if (!is.null(shared)) {
      serialChains <- lapply(r$chainStates, .SerialiseChain)
      Publish(r)
      shared$actualIter     <- max(shared$actualIter, batchEnd)
      shared$phase          <- phase
      shared$moveWeights    <- moveWeights
    }

    # Progress update (M-097 rotating ticker)
    batchAcc  <- sum(result$accept_counts[1L, ])
    batchProp <- sum(result$propose_counts[1L, ])
    if (batchProp > 0L) recentAcc <- batchAcc / batchProp

    # Fixed-width logP: ratchet width up as magnitude grows, never shrink
    logPRaw   <- format(round(coldLogpost, 1), nsmall = 1)
    logPWidth <- max(logPWidth, nchar(logPRaw))
    logPStr   <- formatC(round(coldLogpost, 1), width = logPWidth,
                         format = "f", digits = 1)
    # Dim separators; phase prefix silver for visual separation
    sep <- cli::col_silver("\u2502")
    tickerPage <- paste(
      cli::col_silver(paste(phaseLabel, batchEnd)),
      sep, sprintf("logP:%s", logPStr),
      sep, tickerPages
    )

    .ProgressUpdate(
      set = if (startIter == 1L) batchEnd else batchEnd - startIter + 1L
    )
    if (hasProgressFn &&
        (batchEnd %/% mcmc$plotEvery) > ((batchStart - 1L) %/% mcmc$plotEvery)) {
      info <- .BuildProgressInfo(list(r), batchEnd, mcmc, startTime,
                                 recentAcc, paramNames, phase = batchPhase)
      mcmc$progressFn(info)
    }

    # Stopping: max wall-clock time (M-150: flush + checkpoint before break)
    if (!is.null(mcmc$maxTime) &&
        proc.time()["elapsed"] - startTime >= mcmc$maxTime) {
      if (isStreaming && r$flush_idx > 0L) {
        .FlushBuffer(r$flush_buf, r$flush_idx, r$flush_iter, logFilePath)
        r$flush_idx <- 0L
        r$flushed   <- FALSE
      }
      Checkpoint(r)
      stopReason <- "max_time"
      actualIter <- batchEnd
      break
    }

    # Stopping: cancel file
    if (!is.null(cancelFile) && file.exists(cancelFile)) {
      r$cancelSeen <- list(file = cancelFile, mtime = file.mtime(cancelFile))
      if (isStreaming && r$flush_idx > 0L) {
        .FlushBuffer(r$flush_buf, r$flush_idx, r$flush_iter, logFilePath)
        r$flush_idx <- 0L
        r$flushed   <- FALSE
      }
      Checkpoint(r)
      stopReason <- "cancelled"
      actualIter <- batchEnd
      break
    }

    # Convergence check + checkpoint at checkEvery intervals (Sample phase only)
    doCheck <- phase == "Sample" && !is.null(mcmc$checkEvery) &&
      mcmc$checkEvery > 0L &&
      (batchEnd %/% mcmc$checkEvery) > ((batchStart - 1L) %/% mcmc$checkEvery)

    if (doCheck) {
      if (isStreaming && r$flush_idx > 0L) {
        .FlushBuffer(r$flush_buf, r$flush_idx, r$flush_iter, logFilePath)
        r$flush_idx <- 0L
        r$flushed   <- FALSE
      }

      diagCheck <- .CheckConvergence(list(r), paramNames, mcmc, isStreaming,
                                     essRuns)
      if (!is.null(diagCheck)) {
        .WriteTreeVerdict(verdictFile, diagCheck, mcmc, batchEnd)
        elapsedSample <- proc.time()["elapsed"] - sampleWallStart

        # M-141: ETA from worst-case ESS accumulation rate, projected against
        # whichever criterion is currently binding. See .EtaCriterion().
        etaCrit <- .EtaCriterion(diagCheck, mcmc)
        # A resumed window holds rows sampled before the resume.
        r$sample_sec <- priorSampleSec + elapsedSample
        etaStr <- .EstimateEta(etaCrit$current, etaCrit$target, r$sample_sec)
        # Refresh ticker pages from latest diagnostics (M-097)
        tickerPages <- .BuildTickerPages(diagCheck, etaStr)
        if (identical(diagCheck$treeEssStatus, "stuck") &&
            !warnedStuckTopology) {
          warnedStuckTopology <- TRUE
          r$warnedStuckTopology <- TRUE
          cli::cli_warn(c(
            "Run {runIdx} has sampled a single tree topology, so its tree \\
             ESS cannot be assessed on its own.",
            "i" = if (isTRUE(mcmc$stuckHandOff) && mcmc$nRuns > 1L) {
              "Once its other criteria are met, it stops and is compared \\
               with the other runs."
            } else if (isTRUE(mcmc$stuckHandOff)) {
              "Once its other criteria are met, it stops."
            } else {
              "It continues until it samples another topology, or until \\
               every run has settled on the same one."
            },
            "i" = "One run cannot tell a stuck chain from a posterior \\
                   concentrated on one topology; runs that start apart and \\
                   settle on the same topology can."
          ))
        }
        convVerdict  <- .ConvergenceStreak(
          convStreak, diagCheck$converged || diagCheck$singleTopology,
          fresh = r$saved_idx > checkedIdx
        )
        checkedIdx   <- r$saved_idx
        r$checked_idx <- checkedIdx
        convStreak   <- convVerdict[["streak"]]
        r$convStreak <- convStreak
        r$streak_criteria <- .StreakCriteria(mcmc)
        if (convVerdict[["stop"]]) {
          stopReason <- if (diagCheck$converged) "converged"
                        else "single_topology"
          actualIter <- batchEnd
          # Recorded, so that a resume does not run a converged run again.
          r$stop_reason   <- stopReason
          r$conv_criteria <- list(minEss = mcmc$minEss,
                                  minTreeEss = mcmc$minTreeEss)
          Checkpoint(r)
          break
        }
        if (isStreaming && !is.null(mcmc$minEss)) {
          r <- .GrowConvWindow(r, diagCheck$minEss, mcmc$minEss)
          # The window is not checkpointed; its size is, so that a resume
          # does not shrink it back.
          r$conv_size <- nrow(r$conv_window)
        }
      }

      # M-135: adapt thin from observed ACT, once
      if (!thinAdapted && isTRUE(mcmc$thinWasAuto)) {
        mat <- if (isStreaming) {
          .ConvWindowRows(r, minRows = 50L)
        } else if (r$saved_idx >= 50L) {
          r$samples[seq_len(r$saved_idx), , drop = FALSE]
        } else {
          NULL
        }
        # A check with too few Sample rows -- as at the transition batch --
        # leaves adaptation to the next.
        if (!is.null(mat) && nrow(mat) >= 50L) {
          thinAdapted <- TRUE
          r$thinAdapted <- TRUE
          newThin <- .AdaptThinning(mat, mcmc$thin, length(moves))
          if (newThin != mcmc$thin) {
            oldThin <- mcmc$thin
            mcmc$thin <- newThin
            if (isTRUE(mcmc$treeThinWasAuto)) {
              mcmc$treeThin <- newThin
              treeEvery <- 1L
            } else {
              mcmc$treeThin <- max(mcmc$treeThin, newThin)
              if (mcmc$treeThin %% newThin != 0L)
                mcmc$treeThin <- newThin * ceiling(mcmc$treeThin / newThin)
              treeEvery <- as.integer(mcmc$treeThin / newThin)
            }
            .AlertInfo(
              "Adapted thin: {oldThin} \u2192 {newThin} (max ACT \u2248 {round(newThin / log(2))} iter)"
            )
          }
        }
        r$thin     <- mcmc$thin
        r$treeThin <- mcmc$treeThin
      }
      # Saved and published after the check, so that both carry the rows it
      # flushed and the streak, window and thin it set.
      if (!is.null(checkpointFile)) Checkpoint(r)
      if (!is.null(shared)) Publish(r)
    }

    actualIter <- batchEnd
    batchStart <- batchEnd + 1L
  }
  tickerPage <- paste(
    cli::col_silver(paste(phaseLabel, batchEnd)),
    cli::col_silver("\u2502"), cli::col_green("done \u2714")
  )
  .ProgressDone()

  # Flush any remaining streaming buffer (belt-and-suspenders; .BuildResult

  # also flushes, but doing it here means the log file is up-to-date
  # immediately on return)
  if (isStreaming && r$flush_idx > 0L) {
    .FlushBuffer(r$flush_buf, r$flush_idx, r$flush_iter, logFilePath)
    r$flush_idx <- 0L
  }
  # The last batch may cross neither a flush nor a checkEvery boundary, and
  # rows past the checkpoint are rewound when nIter is later extended.
  if (stopReason == "max_iter" && actualIter >= startIter) Checkpoint(r)

  # --- Serialize and return ---
  r$chains <- lapply(r$chainStates, .SerialiseChain)
  r$chainStates  <- NULL
  r$stop_reason  <- stopReason
  r$actual_iter  <- actualIter
  r$phase        <- phase
  r$moveWeights  <- moveWeights   # M-149 #2: persist for resume / Phase 2
  r
}


# --- Parallel run orchestration ---

# --- Serial multi-run orchestration (M-146) ---

# Remaining wall-clock budget for a job that started at `startTime`
# (a `proc.time()["elapsed"]` reading).
#
# `maxTime` bounds the job, not each run within it: a serial job handed the
# full budget per run has a true ceiling of nRuns * maxTime, which overruns
# any external wall clock it was sized for. NULL when no budget is set, 0 once
# it is spent.
.RemainingBudget <- function(maxTime, startTime) {
  if (is.null(maxTime) || !is.finite(maxTime)) return(maxTime)
  unname(max(0, maxTime - (proc.time()["elapsed"] - startTime)))
}


# Has the job's budget run out before run `run` of `nRuns` starts? A run that
# never started has no buffers, which downstream assembly dereferences, so the
# caller returns the runs before it; `requested_nRuns` records the shortfall.
.BudgetSpent <- function(remaining, run, nRuns) {
  if (run == 1L || is.null(remaining) || remaining > 0) return(FALSE)
  cli::cli_warn(c(
    "{.arg maxTime} reached after {run - 1L} of {nRuns} runs.",
    i = "Returning the completed runs; {.arg maxTime} bounds the job,
         not each run."
  ))
  TRUE
}


# Did run `run` of `nRuns` spend the job's budget, leaving later runs unrun?
.BudgetSpentDuring <- function(stopReason, run, nRuns) {
  if (!identical(stopReason, "max_time") || run >= nRuns) return(FALSE)
  cli::cli_warn(c(
    "{.arg maxTime} reached during run {run} of {nRuns}.",
    i = "Returning the completed runs; {.arg maxTime} bounds the job,
         not each run."
  ))
  TRUE
}


# The first multiple of any of `every` at or after `iter`; Inf for none.
.NextMultiple <- function(iter, every) {
  min(Inf, ((iter - 1L) %/% every + 1L) * every)
}


# run_mcmc_batch_cpp() returns an interrupt or error caught part way through a
# batch rather than longjmping out of its frame (#398); raise it again here.
# The part-batch is dropped: the interrupt handlers checkpoint the state saved
# at the last batch end.
.RunBatch <- function(...) {
  result <- run_mcmc_batch_cpp(...)
  cond <- result$interrupted
  if (is.null(cond)) return(result)
  # Its call is R's internal tryCatch frame, which means nothing to a user.
  cond["call"] <- list(NULL)
  if (inherits(cond, "interrupt")) {
    # As R does for an interrupt: handlers first, then the top level.
    signalCondition(cond)
    invokeRestart("abort")
  }
  stop(cond)
}


# Element-wise sum of two lists of count matrices; `acc` may be NULL.
.AddCounts <- function(acc, counts) {
  if (is.null(acc)) counts else Map(`+`, acc, counts)
}


#' Run multiple serial MCMC runs with cross-run R-hat convergence
#'
#' Called by [.RunWithRecovery()] when `nCore == 1`, `nRuns >= 2`, and
#' `maxRhat` is set.  Phase 1 runs each run sequentially until per-run ESS
#' convergence (or nIter / maxTime / cancel).  Phase 2 checks cross-run R-hat
#' from log files; if not met and iteration headroom remains, resumes each run
#' for one epoch (`checkEvery` iterations) and re-checks.
#'
#' @return Named list: `runs`, `stopReason`, `actualIter`.
#' @keywords internal
.RunSerialRuns <- function(mkd, model, mcmc, runs, moves, tipLabels,
                            paramNames, nEdge, brColStart, logFilePaths,
                            convWindowSize, treeFilePaths,
                            startIters = NULL,
                            shared = NULL, startPhase = 1L) {
  nRuns     <- length(runs)
  epochSize <- max(mcmc$checkEvery %||% 1000L, 1000L)
  startTime <- proc.time()["elapsed"]

  if (is.null(startIters)) startIters <- rep(1L, nRuns)
  # A run that stops "too_short" here would stop again at once in each epoch;
  # one carried in from a checkpoint may have been given a longer nIter.
  tooShort <- FALSE
  # --- Phase 1: first pass (ESS-based stopping per run) ---
  if (startPhase <= 1L) {
    # Strip maxRhat so it doesn't block ESS-based stopping inside each run.
    innerMcmc <- mcmc
    innerMcmc$maxRhat <- NULL
    # With no per-run criterion left, run 1 would sample until nIter or maxTime
    # and Phase 2 would never check R-hat.
    innerMcmc$handOff <- is.null(mcmc$minEss) && is.null(mcmc$minTreeEss)
    innerMcmc$stuckHandOff <- TRUE

    # A run not reached may hold samples from before a resume. .BuildResult()
    # omits, and records, one that never started.
    OutOfTime <- function(runs) {
      iters <- vapply(runs, function(r) as.numeric(r$actual_iter %||% 0), 0)
      list(runs = runs, stopReason = "max_time", actualIter = max(iters))
    }

    for (run in seq_len(nRuns)) {
      if (.StillConverged(runs[[run]], innerMcmc)) next
      # maxTime bounds the job, not each run: without this the true ceiling
      # is nRuns * maxTime, which overruns an external wall clock.
      innerMcmc$maxTime <- .RemainingBudget(mcmc$maxTime, startTime)
      if (.BudgetSpent(innerMcmc$maxTime, run, nRuns)) {
        return(OutOfTime(runs))
      }

      runs[[run]] <- .RunMkPrimeSingleRun(
        mkd, model, innerMcmc, runs[[run]], moves, tipLabels, run,
        paramNames, nEdge, brColStart,
        logFilePath    = logFilePaths[run],
        cancelFile     = mcmc$cancelFile,
        checkpointFile = if (!is.null(shared$mcmc)) mcmc$checkpointFile,
        startIter      = startIters[run],
        isStreaming     = TRUE,
        convWindowSize = convWindowSize,
        treeFile       = if (is.null(treeFilePaths)) NULL else treeFilePaths[run],
        shared         = shared,
        resumeMoveWeights = runs[[run]]$moveWeights
      )
      # The in-loop publication carries no `stop_reason` or final `phase`, so
      # republish the returned state: this is what the interrupt handler reads.
      if (!is.null(shared)) shared$runs[[run]] <- runs[[run]]
      if (runs[[run]]$stop_reason == "cancelled") {
        return(list(runs = runs,
                    stopReason = "cancelled",
                    actualIter = runs[[run]]$actual_iter))
      }
      startIters[run] <- runs[[run]]$actual_iter + 1L
      tooShort <- tooShort || runs[[run]]$stop_reason == "too_short"

      # The budget is spent; remaining runs would each start a fresh one.
      if (.BudgetSpentDuring(runs[[run]]$stop_reason, run, nRuns)) {
        return(OutOfTime(runs))
      }
    }

    verdict <- .SingleTopologyStop(runs, mcmc)
    runs <- verdict[["runs"]]
    if (identical(verdict[["stopReason"]], "single_topology")) {
      return(list(runs = runs, stopReason = "single_topology",
                  actualIter = max(vapply(runs, `[[`, 0, "actual_iter"))))
    }

    # No cross-run convergence needed when nRuns < 2 or no maxRhat
    # (defensive -- caller should not route here in those cases).
    if (nRuns < 2L || is.null(mcmc$maxRhat)) {
      return(list(runs = runs,
                  stopReason = runs[[nRuns]]$stop_reason,
                  actualIter = runs[[nRuns]]$actual_iter))
    }

    # Checkpoint after first pass (M-149 #6: record serialPhase)
    if (!is.null(mcmc$checkpointFile)) {
      maxActual <- max(vapply(runs, `[[`, 0, "actual_iter"))
      .SaveCheckpoint(runs, mcmc, maxActual, paramNames, mcmc$checkpointFile,
                      moveWeights = runs[[nRuns]]$moveWeights,
                      model = model, serialPhase = 2L)
    }
  }

  # --- Phase 2: cross-run R-hat loop ---
  if (!is.null(shared)) shared$serialPhase <- 2L
  convStreak <- 0L
  checkedIters <- 0
  repeat {
    if (tooShort) {
      return(list(runs = runs,
                  stopReason = "too_short",
                  actualIter = max(vapply(runs, `[[`, 0, "actual_iter"))))
    }
    diagCheck <- .CheckConvergenceFromLogs(logFilePaths, paramNames, mcmc)
    # The logs hold no trees, so minTreeEss is judged on the runs (#505).
    met <- !is.null(diagCheck) && diagCheck$converged &&
      .CrossRunTreesMet(runs, mcmc)
    # Epochs space these checks, so any new row will do. The parallel parent
    # polls by the clock, and waits for a checkEvery's worth.
    loggedIters <- .LogIterations(diagCheck$perRunSamples)
    convStreak <- .ConvergenceStreak(convStreak, met,
                                     fresh = loggedIters > checkedIters)
    checkedIters <- loggedIters
    if (convStreak[["stop"]]) {
      return(list(runs = runs,
                  stopReason = "converged",
                  actualIter = max(vapply(runs, `[[`, 0, "actual_iter"))))
    }
    convStreak <- convStreak[["streak"]]

    # Report R-hat status
    if (!is.null(diagCheck) && !is.na(diagCheck$maxRhat)) {
      .AlertInfo(
        "Cross-run max R-hat = {round(diagCheck$maxRhat, 3)} \\
         (target: {mcmc$maxRhat}). Extending runs\u2026"
      )
    }

    # Check hard limits before extending
    maxActual <- max(vapply(runs, `[[`, 0, "actual_iter"))
    if (is.finite(mcmc$nIter) &&
        min(vapply(runs, `[[`, 0, "actual_iter")) >= mcmc$nIter) {
      return(list(runs = runs,
                  stopReason = "max_iter",
                  actualIter = maxActual))
    }
    elapsed <- proc.time()["elapsed"] - startTime
    if (!is.null(mcmc$maxTime) && elapsed >= mcmc$maxTime) {
      # M-150: save checkpoint before returning
      if (!is.null(mcmc$checkpointFile)) {
        .SaveCheckpoint(runs, mcmc, maxActual, paramNames,
                        mcmc$checkpointFile,
                        moveWeights = runs[[nRuns]]$moveWeights,
                        model = model, serialPhase = 2L)
      }
      return(list(runs = runs,
                  stopReason = "max_time",
                  actualIter = maxActual))
    }

    # Resumption epoch: strip convergence criteria, use finite nIter cap.
    epochMcmc <- mcmc
    epochMcmc$maxRhat <- NULL
    epochMcmc$minEss  <- NULL
    epochMcmc$jobNIter <- mcmc$nIter

    # Shortest first: R-hat compares the runs over the length of the shortest,
    # so resumes that each have time for one run must not all extend run 1.
    for (run in order(startIters)) {
      epochEnd <- startIters[run] + epochSize - 1L
      if (is.finite(mcmc$nIter)) epochEnd <- min(epochEnd, mcmc$nIter)
      epochMcmc$nIter <- epochEnd

      # Same job-wide budget as Phase 1 (#13): the outer check below bounds
      # each epoch, but a single run inside one must not be handed the whole
      # of maxTime over again.
      epochMcmc$maxTime <- .RemainingBudget(mcmc$maxTime, startTime)
      # An epoch keeps minTreeEss, and a streak carried into it would end the
      # epoch at its first check (RT6-22).
      runs[[run]]$convStreak <- 0L

      runs[[run]] <- .RunMkPrimeSingleRun(
        mkd, model, epochMcmc, runs[[run]], moves, tipLabels, run,
        paramNames, nEdge, brColStart,
        logFilePath    = logFilePaths[run],
        cancelFile     = mcmc$cancelFile,
        checkpointFile = if (!is.null(shared$mcmc)) mcmc$checkpointFile,
        startIter      = startIters[run],
        isStreaming     = TRUE,
        convWindowSize = convWindowSize,
        treeFile       = if (is.null(treeFilePaths)) NULL else treeFilePaths[run],
        shared         = shared,
        resumeMoveWeights = runs[[run]]$moveWeights
      )
      if (!is.null(shared)) shared$runs[[run]] <- runs[[run]]
      if (runs[[run]]$stop_reason == "cancelled") {
        return(list(runs = runs,
                    stopReason = "cancelled",
                    actualIter = runs[[run]]$actual_iter))
      }
      startIters[run] <- runs[[run]]$actual_iter + 1L
      tooShort <- tooShort || runs[[run]]$stop_reason == "too_short"
      # Each later run would overrun by a batch.
      if (isTRUE(.RemainingBudget(mcmc$maxTime, startTime) <= 0)) break
    }

    # Checkpoint after each epoch (M-149 #6: record serialPhase = 2)
    if (!is.null(mcmc$checkpointFile)) {
      maxActual <- max(vapply(runs, `[[`, 0, "actual_iter"))
      .SaveCheckpoint(runs, mcmc, maxActual, paramNames, mcmc$checkpointFile,
                      moveWeights = runs[[nRuns]]$moveWeights,
                      model = model, serialPhase = 2L)
    }
  }
}


# --- Parallel run orchestration ---

#' Empty drops data.frame (canonical zero-row structure)
#' @keywords internal
.EmptyDrops <- function() {
  data.frame(
    run     = integer(0L),
    reason  = character(0L),
    message = character(0L),
    wait_s  = numeric(0L),
    stringsAsFactors = FALSE
  )
}


#' Launch and manage parallel independent MCMC runs via `callr`
#'
#' Called by [RunMkPrime()] when `mcmc$nCore > 1` and `nRuns > 1`.
#' Spawns `nRuns` non-blocking background R processes each calling
#' [.RunMkPrimeSingleRun()], then polls for convergence / time limits /
#' user cancel. When a stopping criterion fires, writes per-run cancel files
#' so workers exit cleanly.
#'
#' A worker sees one run, so it cannot judge `maxRhat` and never stops itself
#' under it. Where runs then outnumber cores, they take turns: a run that has
#' sampled for its turn is stopped by its cancel file, as a cancelled job is,
#' and joins the queue, to be launched again from the state it returned.
#'
#' A run whose worker dies takes no further part: convergence is judged on the
#' runs that remain.
#'
#' @return Named list: `runs` that returned and their `logFilePaths`,
#'   `launchStates` (the last state held for every run), `stopReason`,
#'   `actualIter`, `drops` and `launchTimes`.
#' @keywords internal
.RunParallelRuns <- function(mkd, model, mcmc, runs, moves, tipLabels,
                              paramNames, nEdge, brColStart, treeFilePaths,
                              isStreaming, logFilePaths, convWindowSize,
                              startIters = NULL) {
  nRuns <- mcmc$nRuns
  if (is.null(startIters)) startIters <- rep(1L, nRuns)

  if (!requireNamespace("callr", quietly = TRUE)) {
    cli::cli_abort(c(
      "Package {.pkg callr} is required for {.code nCore > 1}.",
      "i" = "Install with {.code install.packages(\"callr\")}."
    ))
  }

  # Parallel mode requires streaming so the orchestrator can read samples.
  # Since RunMkPrime() now always streams (temp log), this branch is a
  # safety net for any direct callers.
  if (!isStreaming) {
    tmpLog <- tempfile(fileext = ".log")
    .AlertInfo(c(
      "Parallel mode requires {.arg logFile} (workers share samples via disk).",
      "i" = "Auto-assigning: {.file {tmpLog}}"
    ))
    mcmc$logFile   <- tmpLog
    convWindowSize <- .ComputeConvWindowSize(mcmc)
    logFilePaths   <- .OpenLogFiles(mcmc$logFile, paramNames, nRuns)
  }

  # Per-run cancel files (orchestrator signals each worker individually).
  cancelFiles <- vapply(seq_len(nRuns), function(i) tempfile(), character(1L))
  # Trees are not in the logs, so each worker reports its own minTreeEss
  # verdict; the parent may not stop on convergence before every run meets it.
  verdictFiles <- if (!is.null(mcmc$minTreeEss)) {
    vapply(seq_len(nRuns), function(i) tempfile(), character(1L))
  }
  on.exit(unlink(c(cancelFiles, verdictFiles,
                   if (length(verdictFiles)) paste0(verdictFiles, ".tmp"))),
          add = TRUE)

  # Per-run checkpoint paths.  When mcmc$checkpointFile is set, each worker
  # writes its own .ckp every checkEvery iters; on SIGKILL/walltime overrun
  # ResumeMkPrime() synthesises the master from these.  NULL when the user
  # disables checkpointing.
  perRunCkpPaths <- .CkpFilePaths(mcmc$checkpointFile, nRuns)

  streams <- .GenerateRNGStreams(nRuns)

  # Pool-based dispatch: at most poolSize workers are active concurrently, and
  # a run in the queue is launched as soon as a core is free.
  poolSize    <- min(mcmc$nCore, nRuns)
  takeTurns   <- nRuns > poolSize && !is.null(mcmc$maxRhat)
  procs       <- vector("list", nRuns)
  queued      <- rep(TRUE, nRuns)
  # Returned for good, or lost.
  finished    <- logical(nRuns)
  # `runs[[run]]` is what the run's latest worker returned.
  returned    <- logical(nRuns)
  # Its worker died: the run plays no further part.
  lost        <- logical(nRuns)
  # Asked to yield its core.
  preempted   <- logical(nRuns)
  drops       <- .EmptyDrops()
  launchTimes <- rep(NA_real_, nRuns)
  # A worker's log gains nothing until it enters Sample, when
  # .LogMoveWeights() appends the frozen weights; its growth past its size at
  # launch dates the sample phase, which the ETA is projected from.
  launchSizes  <- rep(NA_real_, nRuns)
  # A run's time in the queue is left out of the span between these.
  sampleStarts <- rep(NA_real_, nRuns)
  sampleEnds   <- rep(NA_real_, nRuns)
  # When the run began sampling in its current turn.
  turnStarts   <- rep(NA_real_, nRuns)

  # Kill any still-alive workers if we exit via error or interrupt.
  on.exit({
    for (p in procs) {
      if (!is.null(p) && p$is_alive()) try(p$kill(), silent = TRUE)
    }
  }, add = TRUE)

  launchOne <- function(run) {
    callr::r_bg(
      func = function(mkd, model, mcmc, runState, moves, tipLabels, run,
                      paramNames, nEdge, brColStart, logPath, cfPath,
                      ckpPath, treePath, convWindowSize, seed, verbosity,
                      startIter, essRuns, verdictPath) {
        options(MkPrime.verbosity = verbosity)
        assign(".Random.seed", seed, envir = globalenv())
        .RunMkPrimeSingleRun(
          mkd, model, mcmc, runState, moves, tipLabels, run,
          paramNames, nEdge, brColStart,
          logFilePath    = logPath,
          cancelFile     = cfPath,
          checkpointFile = ckpPath,
          startIter      = startIter,
          isStreaming    = TRUE,
          convWindowSize = convWindowSize,
          treeFile       = treePath,
          resumeMoveWeights = runState$moveWeights,
          essRuns        = essRuns,
          verdictFile    = verdictPath
        )
      },
      args = list(
        mkd            = mkd,
        model          = model,
        mcmc           = mcmc,
        runState       = runs[[run]],
        moves          = moves,
        tipLabels      = tipLabels,
        run            = run,
        paramNames     = paramNames,
        nEdge          = nEdge,
        brColStart     = brColStart,
        logPath        = logFilePaths[run],
        cfPath         = cancelFiles[run],
        ckpPath        = if (is.null(perRunCkpPaths)) NULL else perRunCkpPaths[run],
        treePath       = if (is.null(treeFilePaths))  NULL else treeFilePaths[run],
        convWindowSize = convWindowSize,
        seed           = .LaunchSeed(streams[[run]], runs[[run]]$n_launches),
        verbosity      = MkPrimeVerbosity(),
        startIter      = startIters[run],
        # The orchestrator stops on the pooled logs, so each worker need
        # collect only its share of minEss.
        essRuns        = nRuns,
        verdictPath    = verdictFiles[run]
      ),
      supervise = TRUE,
      package   = TRUE
    )
  }

  Launch <- function(run) {
    now <- proc.time()[["elapsed"]]
    sampled <- sampleEnds[run] - sampleStarts[run]
    launchSizes[run] <<- file.size(logFilePaths[run])
    if (identical(runs[[run]]$phase, "Sample")) {
      sampleStarts[run] <<- now - if (is.na(sampled)) 0 else sampled
      turnStarts[run] <<- now
    }
    sampleEnds[run] <<- NA_real_
    # A checkpoint that predates the count may have been launched once.
    runs[[run]]$n_launches <<- 1L +
      (runs[[run]]$n_launches %||% as.integer(!is.null(runs[[run]]$actual_iter)))
    unlink(cancelFiles[run])
    procs[[run]] <<- launchOne(run)
    .AddLockWorkers(unlist(lapply(procs, function(p) {
      if (!is.null(p) && p$is_alive()) p$get_pid()
    })))
    queued[run] <<- FALSE
    returned[run] <<- FALSE
    launchTimes[run] <<- as.numeric(Sys.time())
  }
  Drop <- function(run, reason, message = "", wait = 0) {
    drops <<- rbind(drops, data.frame(
      run = run, reason = reason, message = message, wait_s = wait,
      stringsAsFactors = FALSE
    ))
  }
  # Read what a worker that has exited returned.
  Collect <- function(run, wait = 0) {
    errMsg <- ""
    res <- tryCatch(procs[[run]]$get_result(), error = function(e) {
      errMsg <<- conditionMessage(e)
      NULL
    })
    if (is.null(res)) {
      cli::cli_warn(c(
        "Run {run} produced no result (worker error).",
        "x" = "{errMsg}"
      ))
      Drop(run, "errored", errMsg, wait)
      lost[run] <<- TRUE
    } else {
      runs[[run]] <<- res
      returned[run] <<- TRUE
    }
  }

  for (run in seq_len(poolSize)) Launch(run)

  # Polling loop: sleep -> check stopping criteria -> signal workers if needed.
  startTime    <- proc.time()["elapsed"]
  pollInterval <- mcmc$pollInterval %||% 10L
  convStreak   <- 0L
  plottedIter  <- 0L
  # Workers flush in blocks, so consecutive polls can read identical logs; a
  # verdict counts towards the streak only on a checkEvery's worth of new
  # iterations.
  checkedIters <- 0
  freshIters   <- max(1L, mcmc$checkEvery %||% 1000L)
  stopReason   <- "max_iter"
  cancelSeen   <- NULL
  warnedTooFew <- FALSE
  # Set when no parent-side criterion fired: the job's reason is then theirs.
  workersStopped <- FALSE
  actualIter   <- if (is.finite(mcmc$nIter)) mcmc$nIter else mcmc$warmup

  # Progress display and live trace plot
  hasProgressFn <- !is.null(mcmc$progressFn) && is.function(mcmc$progressFn)
  pollStatus <- "Waiting for workers..."
  .ProgressBar(
    "Parallel MCMC ({nRuns} runs)",
    format       = "{cli::pb_spin} {pollStatus}",
    format_done  = "{pollStatus}",
    clear        = FALSE
  )

  repeat {
    Sys.sleep(pollInterval)

    # User cancel file (shared across runs)
    if (!is.null(mcmc$cancelFile) && file.exists(mcmc$cancelFile)) {
      for (cf in cancelFiles) file.create(cf)
      stopReason <- "cancelled"
      cancelSeen <- list(file = mcmc$cancelFile,
                         mtime = file.mtime(mcmc$cancelFile))
      break
    }

    # Wall-clock time limit
    elapsed <- proc.time()["elapsed"] - startTime
    if (!is.null(mcmc$maxTime) && elapsed >= mcmc$maxTime) {
      for (cf in cancelFiles) file.create(cf)
      stopReason <- "max_time"
      break
    }

    # Reap finished workers; launch replacements from the queue.
    for (run in which(!queued & !finished)) {
      if (procs[[run]]$is_alive()) next
      Collect(run)
      sampleEnds[run] <- proc.time()[["elapsed"]]
      # One that reached a limit of its own as its turn ended is finished.
      if (preempted[run] && returned[run] &&
          identical(runs[[run]]$stop_reason, "cancelled")) {
        queued[run] <- TRUE
        runs[[run]]$cancelSeen <- NULL
        startIters[run] <- runs[[run]]$actual_iter + 1L
      } else {
        finished[run] <- TRUE
      }
      preempted[run] <- FALSE
      if (lost[run]) {
        # The verdicts so far, and the iterations they counted, included it.
        convStreak <- 0L
        checkedIters <- 0
      }
    }
    while (sum(!queued & !finished) < poolSize && any(queued)) {
      # The run that has sampled for least time goes next.
      sampled <- (sampleEnds - sampleStarts)[queued]
      sampled[is.na(sampled)] <- 0
      Launch(which(queued)[which.min(sampled)])
    }
    now <- proc.time()[["elapsed"]]
    running <- !queued & !finished
    begun <- running & is.na(turnStarts) & file.size(logFilePaths) > launchSizes
    sampleStarts[begun] <- now
    turnStarts[begun] <- now

    live <- !lost
    if (!is.null(mcmc$maxRhat) && sum(live) < 2L && any(running) &&
        !warnedTooFew) {
      # The last run carries on only if a limit will end it.
      warnedTooFew <- TRUE
      unbounded <- !is.finite(mcmc$nIter) && !is.finite(mcmc$maxTime %||% Inf)
      cli::cli_warn(c(
        "{.arg maxRhat} can no longer be assessed: {sum(live)} of {nRuns} \\
         runs survive{?s/}.",
        "i" = if (unbounded) {
          "Stopping, as neither {.arg nIter} nor {.arg maxTime} would end \\
           the job."
        } else {
          "The job will stop only at {.arg nIter}, {.arg maxTime} or a \\
           cancel file."
        }
      ))
      if (unbounded) {
        for (cf in cancelFiles) file.create(cf)
        stopReason <- "too_few_runs"
        break
      }
    }

    # Convergence (reads log files from disk; returns NULL until every
    # live run has >=10 samples, so this is gated on each having had a core).
    diagCheck <- if (any(live)) {
      .CheckConvergenceFromLogs(logFilePaths[live], paramNames, mcmc)
    }
    if (!is.null(diagCheck)) {
      elStr  <- .FormatElapsed(elapsed)
      essStr <- round(diagCheck$minEss)
      etaCrit <- .EtaCriterion(diagCheck, mcmc)
      verdicts <- .ReadVerdictFiles(verdictFiles[live])
      treeMet <- .TreeVerdictsMet(verdicts)
      # The scalars cannot say when the runs' tree ESS will be met.
      etaStr <- if (all(treeMet)) {
        .EstimateEta(etaCrit$current, etaCrit$target,
                     .SampleElapsed(sampleStarts, sampleEnds, now))
      }
      pollStatus <- paste0(
        elStr, " | min ESS = ", essStr,
        if (!is.null(mcmc$minEss)) paste0(" / ", mcmc$minEss) else "",
        if (!is.na(diagCheck$maxRhat))
          paste0(" | max Rhat = ", round(diagCheck$maxRhat, 3),
                 if (!is.null(mcmc$maxRhat))
                   paste0(" / ", mcmc$maxRhat))
        else "",
        if (!is.null(verdictFiles))
          paste0(" | minTreeEss met: ", sum(treeMet), " / ", sum(live))
        else "",
        if (!is.null(etaStr)) paste0(" | ETA: ", etaStr) else ""
      )
      .ProgressUpdate()

      # Live trace plot from log-file samples. Logs gain rows only in the
      # Sample phase, and every run has some by now, so no run is in warmup.
      iter <- if (hasProgressFn) {
        max(vapply(diagCheck$perRunSamples, function(s) {
          as.numeric(rownames(s)[nrow(s)])
        }, numeric(1)))
      }
      if (hasProgressFn &&
          (is.null(mcmc$plotEvery) ||
             iter %/% mcmc$plotEvery > plottedIter %/% mcmc$plotEvery)) {
        plottedIter <- iter
        info <- list(
          iter             = iter,
          nIter            = mcmc$nIter,
          warmup           = mcmc$warmup,
          inWarmup         = FALSE,
          phase            = "Sample",
          nRuns            = nRuns,
          nChains          = mcmc$nChains,
          runSamples       = diagCheck$perRunSamples,
          currentState     = NULL,
          recentAcceptance = NA_real_,
          elapsed          = elapsed,
          paramNames       = paramNames
        )
        tryCatch(mcmc$progressFn(info), error = function(e) NULL)
      }

      loggedIters <- .LogIterations(diagCheck$perRunSamples)
      fresh <- loggedIters - checkedIters >= freshIters
      if (fresh) checkedIters <- loggedIters
      # With minTreeEss alone the logs judge nothing; runs stuck on one
      # topology never stop themselves, so the parent must stop them, whether
      # they agree or only one is left.
      stuckAlone <- length(verdicts) == 1L && isTRUE(verdicts[[1]]$stuck)
      scalarsMet <- diagCheck$converged ||
        (.TreeVerdictsAgree(verdicts) || stuckAlone) &&
        is.null(mcmc$minEss) && is.null(mcmc$maxRhat)
      convVerdict <- .ConvergenceStreak(
        convStreak, scalarsMet && (all(treeMet) || stuckAlone), fresh
      )
      convStreak  <- convVerdict[["streak"]]
      if (convVerdict[["stop"]]) {
        for (cf in cancelFiles) file.create(cf)
        stopReason <- if (stuckAlone) "single_topology" else "converged"
        if (stuckAlone) {
          cli::cli_warn(c(
            "{.arg minTreeEss} cannot be met: the only run to survive has \\
             sampled a single topology.",
            "i" = "One run cannot tell a stuck chain from a posterior \\
                   concentrated on one topology."
          ))
        }
        break
      }
    }

    # End the longest turns that are due, one for each run in the queue.
    if (takeTurns && any(queued)) {
      due <- which(running & !preempted & .TurnOver(
        now, turnStarts, sampleStarts, pollInterval
      ))
      due <- due[vapply(logFilePaths[due], .CountLogRows, 0L) >= 10L]
      due <- due[order(turnStarts[due])]
      nYield <- max(0L, min(length(due), sum(queued) - sum(preempted)))
      for (run in due[seq_len(nYield)]) {
        preempted[run] <- TRUE
        file.create(cancelFiles[run])
      }
    }

    if (all(finished)) {
      workersStopped <- TRUE
      break
    }
  }

  pollStatus <- paste0(
    "Parallel MCMC (", nRuns, " runs) -- ",
    if (workersStopped) "all runs stopped" else stopReason,
    " [", .FormatElapsed(proc.time()["elapsed"] - startTime), "]"
  )
  .ProgressDone()

  # Collect results, keeping only runs that produced output: a run may never
  # have been launched when the job stops early, and `.BuildResult` cannot cope
  # with the bare initial state from `.InitRun` (no `flush_idx`, `saved_idx`,
  # etc.) -- PAR-001. Workers that ignore the cancel file at a long batch
  # boundary are hard-killed after a cancelGrace-second grace period -- PAR-003.
  # `drops` records why each other run is missing -- PAR-008.

  # PAR-012: configurable cancel-grace timeout (seconds -> ms).
  # Inf is stored as .Machine$integer.max ms ("wait forever") because
  # processx $wait() does not accept Inf without coercion noise.
  graceSec <- mcmc$cancelGrace %||% 30L
  graceMs  <- if (is.infinite(graceSec)) .Machine$integer.max else
                as.integer(graceSec) * 1000L

  for (run in which(!returned & !lost)) {
    if (is.null(procs[[run]])) {
      Drop(run, "unlaunched")
      next
    }
    t0 <- proc.time()["elapsed"]
    procs[[run]]$wait(timeout = graceMs)             # PAR-003 / PAR-012
    waitSec <- proc.time()[["elapsed"]] - t0[["elapsed"]]
    if (procs[[run]]$is_alive()) {
      try(procs[[run]]$kill(), silent = TRUE)
      cli::cli_warn(c(
        "Run {run} hard-killed after {round(waitSec, 1)}s cancel-grace.",
        "i" = "Worker was still running after the grace period \\
               ({graceSec}s). Increase {.arg cancelGrace} in \\
               {.fn MkPrimeMCMC} if batches are longer than the grace period."
      ))
      Drop(run, "killed", paste0("alive after ", round(waitSec, 1), "s grace"),
           waitSec)
      next
    }
    Collect(run, waitSec)
  }
  drops         <- drops[order(drops$run), ]
  rownames(drops) <- NULL
  completedRuns <- runs[returned]
  logFilePaths  <- logFilePaths[returned]
  nUnlaunched   <- sum(drops$reason == "unlaunched")

  # Summary warning for unlaunched runs (benign -- expected with early stop).
  if (nUnlaunched > 0L) {
    unlaunchedIdx <- drops$run[drops$reason == "unlaunched"]
    idxStr <- paste(unlaunchedIdx, collapse = ", ")
    cli::cli_warn(c(
      "{nUnlaunched} run{?s} never launched (run{?s} {idxStr}): \\
       stopping criterion fired before the pool reached \\
       {if (nUnlaunched == 1L) 'it' else 'them'}.",
      "i" = "This is expected when {.arg maxTime} or convergence fires before \\
             the pool queue drains. Increase {.arg maxTime} or reduce \\
             {.arg nRuns} if all runs are needed."
    ))
  }

  if (workersStopped) {
    stopReason <- .WorkersStopReason(
      vapply(completedRuns, function(r) r$stop_reason %||% "max_iter",
             character(1L)),
      nRuns
    )
  }

  # Take the furthest iteration any surviving run reached: run 1 may have been
  # dropped, and on resume each run starts from its own recorded position.
  if (length(completedRuns) > 0L) {
    furthest <- max(vapply(completedRuns,
                           function(r) r$actual_iter %||% 0, numeric(1L)))
    if (furthest > 0) actualIter <- furthest
  }

  if (!is.null(cancelSeen)) {
    completedRuns <- lapply(completedRuns, function(r) {
      r$cancelSeen <- cancelSeen
      r
    })
  }

  list(
    runs         = completedRuns,
    logFilePaths = logFilePaths,
    launchStates = runs,
    stopReason   = stopReason,
    actualIter   = actualIter,
    drops        = drops,
    launchTimes  = launchTimes
  )
}


# Which runs have had their turn on a core? A turn is five polls long, or half as
# long again as the run had sampled before it, so that launches, each of which
# copies the run's trees, become rarer as the job lengthens.
.TurnOver <- function(now, turnStarts, sampleStarts, pollInterval) {
  turn <- pmax(5 * pollInterval, (turnStarts - sampleStarts) / 2)
  # Return:
  !is.na(turnStarts) & now - turnStarts >= turn
}


# Samples a log holds, without parsing them.
.CountLogRows <- function(logFile) {
  lines <- readLines(logFile, warn = FALSE)
  # Return:
  sum(!grepl("^(#|\\s*$)", lines[-1L]))
}


#' Generate L'Ecuyer-CMRG RNG streams for parallel workers
#'
#' Creates `n` independent, non-overlapping RNG streams using the
#' L'Ecuyer-CMRG generator. Each stream is a 7-element integer vector
#' suitable for direct assignment to `.Random.seed` in a worker process.
#' Pattern adapted from [parallel::clusterSetRNGStream()].
#'
#' The streams derive from the session's generator, which is advanced: a chain
#' must not meet, on resuming, the numbers that drove it to its current state.
#'
#' @param n Positive integer. Number of streams to generate.
#' @return A list of length `n`, each element a 7-element integer vector.
#' @keywords internal
.GenerateRNGStreams <- function(n) {
  oldKind <- RNGkind()
  oldSeed <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else NULL
  on.exit({
    do.call(RNGkind, as.list(oldKind))
    if (!is.null(oldSeed)) {
      assign(".Random.seed", oldSeed, envir = globalenv())
      runif(1L)
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  # Force a fresh L'Ecuyer-formatted .Random.seed; the previous seed was
  # for the old generator and is the wrong shape for nextRNGStream().
  runif(1L)
  seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  streams <- vector("list", n)
  for (i in seq_len(n)) {
    streams[[i]] <- seed
    seed <- parallel::nextRNGStream(seed)
  }
  streams
}


# The seed for a run's `launch`th launch: a substream of its `stream`. A script
# that sets the same seed whenever it is submitted generates the same streams,
# which would otherwise drive every segment of a chain with the same numbers.
.LaunchSeed <- function(stream, launch) {
  for (i in seq_len(launch - 1L)) stream <- parallel::nextRNGSubStream(stream)
  # Return:
  stream
}


# --- Convergence check during MCMC ---

#' Check convergence criteria (called during the loop)
#'
#' Works for any number of runs. ESS is always computed on combined samples;
#' R-hat is computed only when `nRuns >= 2`. Returns full per-parameter `ess`
#' and `rhat` vectors so the caller can display a progress table.
#' @param essRuns Integer number of runs whose pooled samples meet
#'   `mcmc$minEss`. A run's share of it decides when its tree ESS is worth
#'   computing; it does not change the verdict.
#' @keywords internal
.CheckConvergence <- function(runs, paramNames, mcmc, isStreaming = FALSE,
                              essRuns = 1L) {
  nRuns <- length(runs)
  keyCols <- .KeyParamCols(
    matrix(0, 1, length(paramNames), dimnames = list(NULL, paramNames))
  )

  # Gather saved samples from each run (convergence window in streaming mode)
  perRunSamples <- lapply(runs, function(r) {
    if (isStreaming) {
      rows <- .ConvWindowRows(r, minRows = 10L)
      if (is.null(rows)) return(NULL)
      rows[, keyCols, drop = FALSE]
    } else {
      idx <- r$saved_idx
      if (idx < 10L) return(NULL)
      r$samples[seq_len(idx), keyCols, drop = FALSE]
    }
  })

  if (any(vapply(perRunSamples, is.null, logical(1)))) return(NULL)

  # ESS on combined samples (works for any nRuns)
  combined <- do.call(rbind, perRunSamples)
  ess <- .EssMatrix(combined)

  # Nuisance columns remain in the `ess` vector for display in
  # .PrintProgressTable, but do not gate the stopping rule.
  isConvParam <- .ConvergenceTier(names(ess), mcmc$fixedCols) == "gate"
  minEss <- .MinOrNA(ess[isConvParam], dropNA = FALSE)

  # R-hat (requires >= 2 runs)
  rhat    <- NULL
  maxRhat <- NA_real_
  if (nRuns >= 2L) {
    paramNms <- colnames(perRunSamples[[1]])
    rhat <- vapply(seq_along(paramNms), function(j) {
      chainMat <- do.call(cbind, lapply(perRunSamples, function(s) s[, j]))
      .Rhat(chainMat)
    }, numeric(1))
    names(rhat) <- paramNms
    maxRhat <- .MaxOrNA(rhat[isConvParam[names(rhat) %in% names(ess)]],
                        dropNA = FALSE)
  }

  # --- Adaptive tree ESS ---
  # Three tiers: skip (scalars far off), coarse (500 trees), fine (at least
  # 1000 trees). Avoids expensive RF distance computation when it can't affect
  # the stopping decision, and upgrades to full precision when tree ESS is the
  # binding constraint.
  treeEss <- NA_real_
  treeEssStatus <- NA_character_
  treeTopology <- NA_character_
  treeEssPrecision <- "skip"
  scalarsConverged <- FALSE
  if (!is.null(mcmc$minTreeEss) &&
      requireNamespace("TreeDist", quietly = TRUE)) {

    # A parallel parent stops on its pooled check once each run holds its
    # share of minEss, and needs each run's tree verdict by then.
    essTarget <- mcmc$minEss / essRuns
    scalarsFarOff <- !is.null(mcmc$minEss) && isTRUE(minEss < 0.5 * essTarget)
    essMet <- is.null(mcmc$minEss) || isTRUE(minEss >= essTarget)
    rhatMet <- is.null(mcmc$maxRhat) ||
      (nRuns >= 2L && isTRUE(maxRhat <= mcmc$maxRhat))
    scalarsConverged <- essMet && rhatMet

    # A lone run cannot judge R-hat; a parallel parent judges it on the pooled
    # logs, and needs the run's fine tree verdict meanwhile (#504).
    treeEssPrecision <- if (scalarsFarOff) "skip"
                        else if (essMet && (rhatMet || nRuns == 1L)) "fine"
                        else "coarse"

    if (treeEssPrecision != "skip") {
      finePerRun <- .FineTreesPerRun(mcmc$minTreeEss)
      tree <- .ComputeTreeEssInLoop(
        runs, if (treeEssPrecision == "fine") finePerRun else 500L,
        isStreaming
      )

      # Upgrade coarse -> fine if the criterion looks close to being met
      if (treeEssPrecision == "coarse" &&
          (identical(tree[["status"]], "agree") ||
           isTRUE(tree[["ess"]] >= 0.8 * mcmc$minTreeEss))) {
        tree <- .ComputeTreeEssInLoop(runs, finePerRun, isStreaming)
        treeEssPrecision <- "fine"
      }
      treeEss <- tree[["ess"]]
      treeEssStatus <- tree[["status"]]
      treeTopology <- tree[["topology"]] %||% NA_character_
    }
  }

  # Converged only when at least one criterion is set AND all set criteria pass.
  # (Avoids spurious early stopping when no criteria are configured.)
  # `handOff` marks a run with no criterion of its own, which stops once it is
  # sampling so that a cross-run check can take over.
  hasCriteria <- !is.null(mcmc$minEss) || !is.null(mcmc$maxRhat) ||
                 !is.null(mcmc$minTreeEss)
  converged   <- if (hasCriteria) {
    (is.null(mcmc$minEss)     || isTRUE(minEss >= mcmc$minEss)) &&
    (is.null(mcmc$maxRhat)    || (nRuns >= 2L &&
                                   isTRUE(maxRhat <= mcmc$maxRhat))) &&
    (is.null(mcmc$minTreeEss) || identical(treeEssStatus, "agree") ||
                                 isTRUE(treeEss >= mcmc$minTreeEss))
  } else {
    isTRUE(mcmc$handOff)
  }

  # A serial run that meets every criterion but stays on one topology hands
  # over to the cross-run check (#195).
  singleTopology <- !converged && isTRUE(mcmc$stuckHandOff) &&
    scalarsConverged && identical(treeEssStatus, "stuck")

  list(converged = converged, singleTopology = singleTopology,
       minEss = minEss, maxRhat = maxRhat,
       treeEss = treeEss, treeEssPrecision = treeEssPrecision,
       treeEssStatus = treeEssStatus, treeTopology = treeTopology,
       ess = ess, rhat = rhat)
}


#' Check convergence by reading log files from disk (parallel mode)
#'
#' Reads each run's log file via [ReadMkLog()], extracts key parameters,
#' and computes ESS (all runs combined) and R-hat (when `nRuns >= 2`).
#' Returns `NULL` if any log is missing or has fewer than 10 rows.
#'
#' Tree ESS is absent: trees are not written to the log files, so this check
#' cannot evaluate `minTreeEss` and returns `treeEss = NA_real_`. Each run
#' judges it with [.CheckConvergence()]: a parallel worker reports its verdict
#' through [.WriteTreeVerdict()], and [.RunParallelRuns()] stops on
#' convergence only when this check and every run's verdict pass.
#' @keywords internal
.CheckConvergenceFromLogs <- function(logFilePaths, paramNames, mcmc) {
  nRuns   <- length(logFilePaths)
  keyCols <- .KeyParamCols(
    matrix(0, 1, length(paramNames), dimnames = list(NULL, paramNames))
  )

  perRunSamples <- lapply(logFilePaths, function(p) {
    if (!file.exists(p)) return(NULL)
    m <- tryCatch(ReadMkLog(p), error = function(e) NULL)
    if (is.null(m) || nrow(m) < 10L) return(NULL)
    m[, keyCols, drop = FALSE]
  })

  if (any(vapply(perRunSamples, is.null, logical(1L)))) return(NULL)

  # Equalise chain lengths -- serial runs may produce different sample counts.
  # Keep the most recent (tail) samples to avoid penalising early convergers.
  nRows   <- vapply(perRunSamples, nrow, integer(1L))
  minRows <- min(nRows)
  if (any(nRows != minRows)) {
    perRunSamples <- lapply(perRunSamples, function(s) {
      tail(s, minRows)
    })
  }

  combined <- do.call(rbind, perRunSamples)
  ess <- .EssMatrix(combined)
  # Joined to a run that moved, a run stuck near its mean would leave no trace.
  stuck <- lapply(perRunSamples, function(s) apply(s, 2, .IsConstant))
  ess[Reduce(`|`, stuck)] <- NA_real_

  # Exclude kPrime nuisance parameters from convergence criteria (M-098)
  isConvParam <- .ConvergenceTier(names(ess), mcmc$fixedCols) == "gate"
  minEss <- .MinOrNA(ess[isConvParam], dropNA = FALSE)

  rhat    <- NULL
  maxRhat <- NA_real_
  if (nRuns >= 2L) {
    paramNms <- colnames(perRunSamples[[1]])
    rhat <- vapply(seq_along(paramNms), function(j) {
      chainMat <- do.call(cbind, lapply(perRunSamples, function(s) s[, j]))
      .Rhat(chainMat)
    }, numeric(1))
    names(rhat) <- paramNms
    maxRhat <- .MaxOrNA(rhat[isConvParam[names(rhat) %in% names(ess)]],
                        dropNA = FALSE)
  }

  hasCriteria <- !is.null(mcmc$minEss) || !is.null(mcmc$maxRhat)
  converged   <- hasCriteria &&
    (is.null(mcmc$minEss)  || isTRUE(minEss >= mcmc$minEss)) &&
    (is.null(mcmc$maxRhat) || (nRuns >= 2L &&
                                isTRUE(maxRhat <= mcmc$maxRhat)))

  list(converged = converged, minEss = minEss, maxRhat = maxRhat,
       treeEss = NA_real_, treeEssPrecision = "skip",
       ess = ess, rhat = rhat, perRunSamples = perRunSamples, nRows = nRows)
}


#' Compute tree ESS from in-memory MCMC runs
#'
#' Extracts tree samples from each run, subsamples to `maxPerRun`,
#' and takes the **minimum** median pseudo-ESS across runs (conservative).
#' Used during convergence checks when `minTreeEss` is set.
#'
#' A run that has sampled a single topology has no pseudo-ESS: within one run,
#' a stuck chain cannot be told from a posterior concentrated on one topology.
#' Runs that started apart and settled on the same topology agree, so tree ESS
#' does not apply to them; runs on different topologies, or a mix of stuck and
#' moving runs, have not converged.
#'
#' @param runs List of run state objects (each with `$tree_samples` and
#'   `$tree_saved_idx`).
#' @param maxPerRun Maximum trees per run to use (controls coarse vs fine).
#' @param isStreaming Logical; when `TRUE`, trees are in a flat list
#'   (streaming mode stores all trees, no `saved_idx` subsetting needed).
#' @return List with `ess`, the minimum median pseudo-ESS or `NA_real_`, and
#' `status`:
#'  - `ok`: `ess` is the minimum over runs;
#'  - `stuck`: a lone run has sampled one topology, returned as `topology`
#'    by [.TopologyFingerprint()];
#'  - `agree`: every run has sampled the same single topology;
#'  - `disagree`: some run has sampled one topology and the others differ;
#'  - `unavailable`: too few trees, or the computation failed.
#' @keywords internal
.ComputeTreeEssInLoop <- function(runs, maxPerRun, isStreaming) {
  unavailable <- list(ess = NA_real_, status = "unavailable")
  perRunTrees <- lapply(runs, function(r) {
    if (isStreaming) {
      ts <- r$tree_samples
      if (is.null(ts)) return(NULL)
      # Filter out NULL slots (pre-allocated but unused)
      ts <- Filter(Negate(is.null), ts)
      n <- length(ts)
      if (n < 5L) return(NULL)
      ts
    } else {
      idx <- r$tree_saved_idx %||% 0L
      if (idx < 5L) return(NULL)
      r$tree_samples[seq_len(idx)]
    }
  })

  if (length(perRunTrees) == 0L ||
      any(vapply(perRunTrees, is.null, logical(1)))) {
    return(unavailable)
  }

  # Subsample and convert to multiPhylo
  perRunTrees <- lapply(perRunTrees, function(ts) {
    n <- length(ts)
    if (n > maxPerRun) {
      ts <- ts[round(seq(1, n, length.out = maxPerRun))]
    }
    structure(ts, class = "multiPhylo")
  })

  tryCatch({
    essVals <- vapply(perRunTrees, function(chain) {
      TreeESS(chain, dist_fn = TreeDist::RobinsonFoulds,
              frechet = FALSE)[["medianPseudoESS"]]
    }, double(1))
    # Below 7 trees (`min_nsamples + 2`) the ESS is NA whatever the chain did.
    stuck <- vapply(seq_along(perRunTrees), function(i) {
      is.na(essVals[i]) && length(perRunTrees[[i]]) >= 7L &&
        all(TreeDist::RobinsonFoulds(perRunTrees[[i]][[1]],
                                     perRunTrees[[i]]) == 0)
    }, logical(1))

    if (any(stuck)) {
      if (length(perRunTrees) == 1L) {
        return(list(ess = NA_real_, status = "stuck",
                    topology = .TopologyFingerprint(perRunTrees[[1]][[1]])))
      }
      firstTrees <- structure(lapply(perRunTrees, `[[`, 1L),
                              class = "multiPhylo")
      agree <- all(stuck) &&
        all(TreeDist::RobinsonFoulds(firstTrees[[1]], firstTrees) == 0)
      return(list(ess = NA_real_,
                  status = if (agree) "agree" else "disagree"))
    }
    if (!all(is.finite(essVals))) return(unavailable)
    list(ess = min(essVals), status = "ok")
  }, error = function(e) unavailable)
}


# Trees per run for the fine tier. Per-run ESS cannot exceed the number of
# trees, and independent draws reach about 0.97 of it, so a target near 1000
# needs more than 1000.
.FineTreesPerRun <- function(minTreeEss) {
  max(1000L, as.integer(ceiling(1.5 * minTreeEss)))
}


# Warn, once and before sampling, about a stopping criterion the run can never
# meet. Such a run is allowed: it ends at `nIter`, `maxTime` or a cancel file.
.WarnUnreachableCriteria <- function(mcmc) {
  why <- character(0)
  if (!is.null(mcmc$maxRhat) && mcmc$nRuns < 2L) {
    why <- c(why, "x" = "{.arg maxRhat} compares runs, but {.arg nRuns} = 1.")
  }
  if (!is.null(mcmc$minTreeEss) &&
      !requireNamespace("TreeDist", quietly = TRUE)) {
    why <- c(why, "x" = "{.arg minTreeEss} needs {.pkg TreeDist}, which is \\
                         not installed.")
  }
  if (!is.null(mcmc$minTreeEss) && isTRUE(mcmc$fixTopology)) {
    why <- c(why, "x" = "{.arg minTreeEss} needs the topology to move, but \\
                         {.arg fixTopology} = TRUE.")
  }
  if (is.finite(mcmc$nIter)) {
    # Thin only adapts upwards, so these counts bound what nIter can yield.
    # Only a parallel parent pools minEss: a serial run must meet it alone
    # before the cross-run phase, which then stops at nIter.
    span <- max(0, mcmc$nIter - (mcmc$minWarmup %||% 0))
    pooled <- mcmc$nRuns >= 2L && isTRUE(mcmc$nCore > 1L)
    nRows <- floor(span / mcmc$thin) * if (pooled) mcmc$nRuns else 1L
    # The ESS estimator's own ceiling.
    essCap <- floor(nRows * log10(max(nRows, 1)))
    if (!is.null(mcmc$minEss) && mcmc$minEss > essCap) {
      why <- c(why, "x" = "{.arg minEss} = {mcmc$minEss} exceeds the largest \\
                           ESS that {.arg nIter} allows, {essCap}.")
    }
    nTrees <- floor(span / mcmc$treeThin)
    if (!is.null(mcmc$minTreeEss) && mcmc$minTreeEss > nTrees) {
      why <- c(why, "x" = paste0(
        "{.arg minTreeEss} = {mcmc$minTreeEss} exceeds the {nTrees} trees ",
        "that {.arg nIter} allows each run",
        if (mcmc$nRuns >= 2L) {
          "; only runs that settle on one shared topology meet it"
        },
        "."
      ))
    }
  }


  if (length(why) > 0L) {
    ends <- c(if (is.finite(mcmc$nIter)) "{.arg nIter}",
              if (!is.null(mcmc$maxTime)) "{.arg maxTime}")
    cli::cli_warn(c(
      "A stopping criterion can never be met.",
      why,
      "i" = if (length(ends) > 0L) {
        paste("The run will stop only at", paste(ends, collapse = ", "),
              "or a cancel file.")
      } else {
        "With {.code nIter = Inf} and no {.arg maxTime}, the run will not \\
         stop until it is cancelled."
      }
    ))
  }
}


# Iterations Tuning spends before it can first exit: the rho window, when a
# joint proposal needs one, then one window per candidate in the first round.
.MinTuningIter <- function(windowSamples, thin, batch, nWindows, rho) {
  WindowIter <- function(nSamples) batch * ceiling(nSamples * thin / batch)
  # Return:
  nWindows * WindowIter(windowSamples) +
    if (rho) WindowIter(max(windowSamples, 50L)) else 0
}

# Whether `nWindows` more Tuning windows end before the job's last iteration,
# counting from the one after `batchEnd`.
.TuningWindowsFit <- function(nWindows, mcmc, batchEnd, windowSamples, batch) {
  lastIter <- mcmc$jobNIter %||% mcmc$nIter
  # Return:
  !is.finite(lastIter) ||
    .MinTuningIter(windowSamples, mcmc$thin, batch, nWindows, FALSE) <
      lastIter - batchEnd
}


# --- Build final result ---

#' Build MkPosterior from all runs
#' @keywords internal
.BuildResult <- function(runs, model, mkd, mcmc, paramNames, logFilePaths,
                         actualIter, stopReason, isTempLog = FALSE,
                         drops = NULL) {
  if (is.null(drops)) drops <- .EmptyDrops()
  requestedRuns <- mcmc$nRuns %||% length(runs)  # PAR-009: requested count

  # A run that stopped before its first batch is still the bare `.InitRun`
  # structure -- no `saved_idx`, `flush_idx` or `tree_samples` -- and every
  # consumer below dereferences those.  Four call sites can hand one over, so
  # the test belongs here rather than in each of them (PAR-001).
  runIdx <- .RunIndices(runs)
  usable <- vapply(runs, function(r) !is.null(r$saved_idx), logical(1L))
  unsampled <- runIdx[usable & vapply(runs, function(r) {
    identical(r$saved_idx, 0L) &&
      !any(r$stop_reason %in% c("cancelled", "too_short"))
  }, logical(1L))]
  if (length(unsampled) > 0L) {
    cli::cli_warn(c(
      "{cli::qty(length(unsampled))}Run{?s} {unsampled} stopped \
       ({.val {stopReason}}) without drawing any posterior samples.",
      "i" = "Raise {.arg nIter} (or {.arg maxTime}) so that sampling has \
             room, or set {.code autoTune = FALSE}."
    ))
  }

  if (!all(usable)) {
    unstarted <- runIdx[!usable]
    cli::cli_warn(c(
      "{cli::qty(length(unstarted))}Omitting run{?s} that never started \
       sampling: {unstarted}.",
      "i" = "The job stopped ({.val {stopReason}}) before the first batch."
    ))
    # A resumed job may know why an earlier one lost the run.
    records <- lapply(which(!usable), function(i) {
      runs[[i]]$dropped %||% data.frame(
        run     = runIdx[i],
        reason  = "unstarted",
        message = "",
        wait_s  = 0,
        stringsAsFactors = FALSE
      )
    })
    drops <- do.call(rbind, c(list(drops), records))
    if (length(logFilePaths) == length(runs)) {
      logFilePaths <- logFilePaths[usable]
    }
    runs <- runs[usable]
  }
  nRuns <- length(runs)

  # PAR-006: when every parallel worker is hard-killed (PAR-003's 30s
  # timeout fires before any batch boundary), .RunParallelRuns returns
  # `runs = list()` and downstream dereferences below crash. Return a
  # minimal empty MkPosterior with the stopReason intact so the user
  # gets diagnostic context rather than a "subscript out of bounds".
  if (nRuns == 0L) {
    cli::cli_warn(c(
      "No runs produced output (stopReason: {.val {stopReason}}).",
      "i" = "All parallel workers were killed before completing a batch.",
      "i" = "Try shorter batches (lower {.arg checkEvery}) or a longer \\
             {.arg maxTime}; for resumable progress prefer {.code nCore = 1}."
    ))
    emptySamples <- matrix(numeric(0), nrow = 0L, ncol = length(paramNames),
                           dimnames = list(NULL, paramNames))
    result <- MkPosterior(
      samples = emptySamples, trees = list(),
      acceptance = numeric(0),
      model = model, data = mkd, mcmc = mcmc,
      warmup = mcmc$warmup, tuning = list()
    )
    result$nSamples        <- 0L
    result$nRuns           <- 0L
    result$requested_nRuns <- requestedRuns
    result$dropped_runs    <- drops
    result$stopReason      <- stopReason
    result$actualIter      <- actualIter
    return(result)
  }
  # Use logFilePaths (not mcmc$logFile) to determine streaming mode: in
  # parallel runs, .RunParallelRuns() may auto-assign a tempfile log even
  # when mcmc$logFile is NULL, so mcmc$logFile would be stale here.
  isStreaming <- !is.null(logFilePaths)

  # Flush any remaining streaming buffer rows, then trim to actual save count
  for (run in seq_len(nRuns)) {
    # A checkpointed run keeps its count of buffered rows but not the buffer.
    if (isStreaming && !is.null(runs[[run]]$flush_buf) &&
        isTRUE(runs[[run]]$flush_idx > 0L)) {
      .FlushBuffer(runs[[run]]$flush_buf, runs[[run]]$flush_idx,
                   runs[[run]]$flush_iter, logFilePaths[run])
      runs[[run]]$flush_idx <- 0L
    }
    idx <- runs[[run]]$saved_idx
    treeIdx <- runs[[run]]$tree_saved_idx %||% idx
    runs[[run]]$tree_samples <- runs[[run]]$tree_samples[seq_len(max(treeIdx, 0L))]
    if (!isStreaming) {
      if (idx > 0L) {
        runs[[run]]$samples <- runs[[run]]$samples[seq_len(idx), , drop = FALSE]
      } else {
        runs[[run]]$samples <- runs[[run]]$samples[integer(0), , drop = FALSE]
      }
    }
  }

  # Per-run summaries
  perRunSummaries <- lapply(runs, function(r) {
    coldAcc <- r$chain_accept[[1]] / pmax(r$chain_propose[[1]], 1L)
    result <- list(
      samples    = if (isStreaming) NULL else r$samples,
      trees      = r$tree_samples,
      acceptance = coldAcc,
      saved_idx  = r$saved_idx,
      # SBC-WARMUP-002: surface final adapted weights for diagnostics
      # (also used as ground truth in the scalar-floor regression test).
      moveWeights = r$moveWeights,
      stop_reason = r$stop_reason,
      # Thin adapts within a run, and each run adapts it on its own.
      thin        = r[["thin"]] %||% mcmc$thin,
      treeThin    = r[["treeThin"]] %||% mcmc$treeThin
    )
    if (mcmc$nChains > 1L) {
      result$betas      <- r$betas
      result$swap_rates <- r$swap_accept / pmax(r$swap_propose, 1L)
      result$round_trip_count <- r$round_trip_count %||% 0L
    }
    result
  })

  totalSaved <- sum(vapply(perRunSummaries, `[[`, integer(1), "saved_idx"))

  if (isStreaming) {
    # Streaming mode: return empty sample matrix with correct columns.
    # Caller loads samples via ReadMkLog(result$logFile).
    emptySamples <- matrix(numeric(0), nrow = 0L, ncol = length(paramNames),
                           dimnames = list(NULL, paramNames))
    allTrees <- do.call(c, lapply(perRunSummaries, `[[`, "trees"))
    avgAcceptance <- Reduce(`+`, lapply(perRunSummaries, `[[`,
                                        "acceptance")) / nRuns

    result <- MkPosterior(
      samples = emptySamples,
      trees   = allTrees,
      acceptance = avgAcceptance,
      model = model, data = mkd, mcmc = mcmc,
      warmup = mcmc$warmup, tuning = runs[[1]]$chain_tuning[[1]],
      warmup_trace = lapply(runs, `[[`, "logPostHistory")
    )
    result$logFile  <- logFilePaths
    result$nSamples <- totalSaved
    # SBC-WARMUP-002: surface final adapted weights (cold chain of run 1)
    result$moveWeights <- perRunSummaries[[1]]$moveWeights

    if (nRuns > 1L) {
      result$nRuns   <- nRuns
      result$per_run <- perRunSummaries
    }
    if (mcmc$nChains > 1L) {
      result$betas <- runs[[1]]$betas
      result$swap_rates <- perRunSummaries[[1]]$swap_rates
      # PT-RT-001: total round trips across all runs (canonical PT diagnostic)
      result$round_trip_count <- sum(vapply(perRunSummaries,
        function(s) s$round_trip_count %||% 0L, integer(1)))
      result$chain_acceptance <- lapply(seq_len(mcmc$nChains), function(ch) {
        runs[[1]]$chain_accept[[ch]] / pmax(runs[[1]]$chain_propose[[ch]], 1L)
      })
    }
    if (!isTempLog) {
      .AlertInfo(c(
        "Streaming mode: {totalSaved} sample{?s} written to \\
         {.file {logFilePaths}}.",
        "i" = "Load with: {.code result$samples <- ReadMkLog(result$logFile)}"
      ))
    }

  } else {
    # In-memory mode (unchanged)
    if (nRuns == 1L) {
      r <- perRunSummaries[[1]]
      result <- MkPosterior(
        samples = r$samples, trees = r$trees,
        acceptance = r$acceptance,
        model = model, data = mkd, mcmc = mcmc,
        warmup = mcmc$warmup, tuning = runs[[1]]$chain_tuning[[1]],
        warmup_trace = list(runs[[1]]$logPostHistory)
      )
      # SBC-WARMUP-002: surface final adapted weights for diagnostics
      result$moveWeights <- r$moveWeights
      if (!is.null(r$betas)) {
        result$betas <- r$betas
        result$swap_rates <- r$swap_rates
        result$round_trip_count <- r$round_trip_count %||% 0L
        result$chain_acceptance <- lapply(seq_len(mcmc$nChains), function(ch) {
          runs[[1]]$chain_accept[[ch]] /
            pmax(runs[[1]]$chain_propose[[ch]], 1L)
        })
      }
    } else {
      allSamples <- do.call(rbind, lapply(perRunSummaries, `[[`, "samples"))
      allTrees   <- do.call(c,     lapply(perRunSummaries, `[[`, "trees"))
      avgAcceptance <- Reduce(`+`, lapply(perRunSummaries, `[[`,
                                          "acceptance")) / nRuns

      result <- MkPosterior(
        samples = allSamples, trees = allTrees,
        acceptance = avgAcceptance,
        model = model, data = mkd, mcmc = mcmc,
        warmup = mcmc$warmup, tuning = runs[[1]]$chain_tuning[[1]],
        warmup_trace = lapply(runs, `[[`, "logPostHistory")
      )
      result$nRuns   <- nRuns
      result$per_run <- perRunSummaries
      # SBC-WARMUP-002: surface final adapted weights of run 1 cold chain
      result$moveWeights <- perRunSummaries[[1]]$moveWeights

      if (mcmc$nChains > 1L) {
        result$betas <- runs[[1]]$betas
        result$swap_rates <- perRunSummaries[[1]]$swap_rates
        result$round_trip_count <- sum(vapply(perRunSummaries,
          function(s) s$round_trip_count %||% 0L, integer(1)))
        result$chain_acceptance <- lapply(seq_len(mcmc$nChains), function(ch) {
          runs[[1]]$chain_accept[[ch]] /
            pmax(runs[[1]]$chain_propose[[ch]], 1L)
        })
      }
    }
  }

  result$stop_reason     <- stopReason
  result$actual_iter     <- actualIter
  result$thin            <- perRunSummaries[[1]]$thin
  result$treeThin        <- perRunSummaries[[1]]$treeThin
  result$requested_nRuns <- requestedRuns    # PAR-009
  result$dropped_runs    <- drops            # PAR-008
  result$runMoveWeights <- lapply(perRunSummaries, `[[`, "moveWeights")
  result
}


# --- Checkpointing ---

#' Fingerprint of the data a chain was built on
#'
#' Per-character chain state (`kPrime`) is indexed by character, so a resume
#' on reordered or different characters would apply it to the wrong columns.
#' The matrix is hashed in character order, rows by tip label.
#'
#' @keywords internal
.DataFingerprint <- function(mkd) {
  charMatrix <- mkd$matrix
  charMatrix <- charMatrix[order(rownames(charMatrix)), , drop = FALSE]
  storage.mode(charMatrix) <- "integer"
  list(nChar = as.integer(mkd$nChar),
       kObs = as.integer(mkd$kObs),
       hash = rlang::hash(unname(charMatrix)),
       type = as.character(mkd$type),
       knownK = as.integer(mkd$known_k))
}

#' Abort a resume whose data differ from the checkpoint's
#' @keywords internal
.CheckDataFingerprint <- function(saved, mkd) {
  if (is.null(saved)) {
    .AlertInfo("Checkpoint predates data fingerprints; not checking that \\
                {.arg data} matches the data it was run on.")
    return(invisible())
  }
  # A fingerprint saved before a field existed is checked on the rest.
  now <- .DataFingerprint(mkd)[names(saved)]
  if (identical(saved, now)) return(invisible())
  what <- if (!identical(saved$nChar, now$nChar)) {
    "character count ({saved$nChar} in checkpoint, {now$nChar} in {.arg data})"
  } else if (!identical(saved$kObs, now$kObs)) {
    "observed state counts (kObs) per character"
  } else if (!identical(saved$type, now$type) ||
             !identical(saved$knownK, now$knownK)) {
    "character types ({.arg neomorphic}, {.arg knownStates})"
  } else {
    "character states or order"
  }
  cli::cli_abort(c(
    "{.arg data} differs from the data this chain was run on.",
    "x" = paste("The", what, "differ."),
    "i" = "Resume with the original data, or start a fresh run with \\
           {.code RunMkPrime(..., overwrite = TRUE)}."
  ))
}

# Fields that size the chain's state, fix its move set or likelihood engine,
# or set the k' prior, which enters the likelihood through the ascertainment
# correction.
.resumeStructuralFields <- c("coding", "relabel", "kPrimePrior",
                             "likelihoodMode", "qHeterogeneity", "nCat",
                             "nBetaCat", "kprimeTruncK", "kprimeLogseriesC",
                             "empiricalNObs")

#' Abort a resume whose model differs structurally from the checkpoint's
#'
#' Compares only fields the checkpoint recorded, so a checkpoint that predates
#' a field still resumes. A NULL k' prior constant or truncation is read as its
#' default.
#' @keywords internal
.CheckResumeModel <- function(saved, model) {
  Resolve <- function(m) {
    m <- .ResolvePriorDefaults(m)
    m$kprimeTruncK <- m$kprimeTruncK %||% 200L
    m
  }
  if (!is.null(saved)) saved <- Resolve(saved)
  model <- Resolve(model)
  prior <- model$kPrimePrior
  for (field in .resumeStructuralFields) {
    was <- saved[[field]]
    now <- model[[field]]
    if (is.null(was) || is.null(now)) next
    if (field == "nBetaCat" && !isTRUE(model$qHeterogeneity)) next
    if (field == "kprimeLogseriesC" && !identical(prior, "logseries")) next
    if (field == "empiricalNObs" &&
        !identical(prior, "empirical_geometric")) next
    if (isTRUE(all.equal(unname(was), unname(now)))) next
    cli::cli_abort(c(
      "{.arg model} differs from the model this chain was run on.",
      "x" = if (is.list(now)) {
        "{.field {field}} differs from the checkpoint's."
      } else {
        "{.field {field}} is {.val {now}}, but {.val {was}} in the \\
         checkpoint."
      },
      "i" = "Resume with the original model (or {.code model = NULL}), or \\
             start a fresh run with {.code RunMkPrime(..., overwrite = TRUE)}."
    ))
  }
  invisible()
}

# Bumped whenever the likelihood a chain targets changes. A resume appends to
# the checkpoint's samples, so the two must share a target. Version 2 is the
# joint ascertainment correction, with every k' prior on k' >= 2; a checkpoint
# without the field predates it.
.likelihoodVersion <- 2L

#' Abort a resume across a change of likelihood
#' @keywords internal
.CheckLikelihoodVersion <- function(saved) {
  saved <- saved %||% 1L
  now <- .likelihoodVersion
  if (identical(as.integer(saved), now)) return(invisible())
  cli::cli_abort(c(
    "This checkpoint was run under a different likelihood.",
    "x" = "Its samples target likelihood version {saved}; this version of \\
           MkPrime targets version {now}.",
    "i" = "Start a fresh run with {.code RunMkPrime(..., overwrite = TRUE)}."
  ))
}

# Chain state numbers tips by data row, so data supplied on resume must take
# the checkpoint's row order.
.OrderTipsAs <- function(mkd, tipLabels) {
  if (is.null(tipLabels)) {
    .AlertInfo("Checkpoint predates stored tip labels; pairing its tips \\
                with the rows of {.arg data} by position.")
    return(mkd)
  }
  dataLabels <- rownames(mkd$matrix)
  rowOrder <- match(tipLabels, dataLabels)
  if (anyNA(rowOrder) || length(tipLabels) != length(dataLabels)) {
    cli::cli_abort(c(
      "{.arg data} holds different taxa from the data this chain was run on.",
      "x" = if (anyNA(rowOrder)) {
        "Not in {.arg data}: {.val {tipLabels[is.na(rowOrder)]}}."
      },
      "x" = if (!all(dataLabels %in% tipLabels)) {
        "Not in checkpoint: {.val {setdiff(dataLabels, tipLabels)}}."
      },
      "i" = "Resume with the original data, or start a fresh run with \\
             {.code RunMkPrime(..., overwrite = TRUE)}."
    ))
  }
  if (identical(rowOrder, seq_along(rowOrder))) return(mkd)
  mkd$matrix <- mkd$matrix[rowOrder, , drop = FALSE]
  mkd$taxon_names <- mkd$taxon_names[rowOrder]
  mkd$partitions <- .BuildPartitions(mkd)
  # Return:
  mkd
}

# A serialised chain's tree, tips labelled by data row.
.ChainTree <- function(chain, mkd) {
  .EdgeToTree(chain$edge, chain$tree_length * chain$rel_br_lengths,
              rownames(mkd$matrix))
}

# Pruning does not rescale conditional likelihoods, so many tips with a
# near-random character underflow the whole state to -Inf (#346); a chain
# started there can sample -Inf throughout.
.CheckStartLogLik <- function(state, tree, mkd, model) {
  logLik <- state$log_lik
  if (is.null(logLik) || isTRUE(logLik > -Inf)) return(invisible())
  culprits <- tryCatch(
    which(vapply(seq_len(mkd$nChar), function(i) {
      !isTRUE(.MkpLogLikelihood(
        tree, .SubsetMkPrimeData(mkd, i),
        kPrime = state$kPrime[i],
        rate_loss = state$rate_loss,
        rate_log_sd = state$rate_log_sd,
        nCat = model$nCat,
        coding = model$coding,
        rate_neo = state$rate_neo %||% 1,
        relabel = model$relabel,
        model = model,
        p = state$p %||% 0.5,
        kprimeAlpha = state$kprime_alpha %||% 1,
        kprimeBeta = state$kprime_beta %||% 1
      ) > -Inf)
    }, logical(1))),
    error = function(e) integer(0)
  )
  cli::cli_abort(c(
    "Starting log-likelihood is {logLik}, so the chain cannot score moves.",
    "i" = "Conditional likelihoods underflow when many tips carry a \\
           near-random character with many observed states.",
    "i" = if (length(culprits)) {
      "Underflowing character{?s}: {culprits}."
    },
    "i" = "Try a start tree with shorter branches, rate variation \\
           ({.code MkPrimeModel(nCat > 1)}), or dropping the underflowing \\
           characters."
  ))
}

#' Save MCMC checkpoint to RDS
#'
#' Version 1 (in-memory mode): stores full run history (samples, trees).
#' Version 2 (streaming mode): stores chain state only; samples live in the
#' log file, and trees in the tree file when there is one.  The large
#' flush_buf and conv_window matrices are excluded.
#'
#' @keywords internal
.SaveCheckpoint <- function(runs, mcmc, iter, paramNames, file,
                            moveWeights = NULL, phase = NULL,
                            model = NULL, serialPhase = NULL,
                            likelihoodVersion = .likelihoodVersion,
                            verdict = NULL) {
  isStreaming <- !is.null(mcmc$logFile)

  serialRuns <- lapply(runs, function(r) {
    # A slot a synthesised master could not fill stays empty.
    if (is.null(r)) return(NULL)
    # Serialize C++ chain state (XPtrs cannot cross session boundaries).
    # Guard: .RunMkPrimeSingleRun() already serializes on return (chainStates
    # is NULL, chains is populated), so skip when chains are already R lists.
    if (!is.null(r$chainStates)) {
      r$chains <- lapply(r$chainStates, .SerialiseChain)
      r$chainStates <- NULL
    }  # else: chains already serialized, chainStates already NULL
    if (isStreaming) {
      # Omit the large buffer matrices and transient flags; recreated on resume.
      # flush_idx should be 0 (caller flushes before checkpointing).
      r$flush_buf   <- NULL
      r$flush_iter  <- NULL
      r$conv_window <- NULL
      r$flushed     <- NULL
      # Already on disk; ResumeMkPrime() reads them back from the tree file.
      if (!is.null(mcmc$treeFile)) r$tree_samples <- NULL
    }
    r
  })

  # Version 3 (per-run tree files): adds treeFilePaths so each run's newick
  # stream is preserved by ResumeMkPrime() exactly as written.  Backward
  # compat: ResumeMkPrime() falls back to .TreeFilePaths(mcmc$treeFile, ...)
  # when reading v2 checkpoints (which never had a treeFilePaths field).
  version <- if (isStreaming) 3L else 1L
  payload <- list(runs = serialRuns, mcmc = mcmc, iter = iter,
                  timestamp = Sys.time(), version = version,
                  likelihoodVersion = likelihoodVersion)
  if (isStreaming) {
    # Looked up by each run's own index: a parallel job keeps only the runs
    # that returned, and renumbering the survivors pairs one with another's
    # files.
    runIdx <- .RunIndices(runs)
    nNamed <- mcmc$nRuns %||% length(runs)
    payload$logFilePaths  <- .LogFilePaths(mcmc$logFile, nNamed)[runIdx]
    # A resume that found a run's log lost writes to a fresh one.
    ownLog <- lapply(runs, `[[`, "log_path")
    hasOwn <- !vapply(ownLog, is.null, logical(1))
    payload$logFilePaths[hasOwn] <- unlist(ownLog[hasOwn])
    payload$treeFilePaths <- .TreeFilePaths(mcmc$treeFile, nNamed)[runIdx]
    ownTrees <- lapply(runs, `[[`, "tree_path")
    hasOwn <- !vapply(ownTrees, is.null, logical(1))
    payload$treeFilePaths[hasOwn] <- unlist(ownTrees[hasOwn])
    payload$paramNames    <- paramNames
    # Kept once found, as another job may since have replaced the log.
    for (i in which(!vapply(runs, is.null, logical(1)))) {
      if (is.null(runs[[i]]$first_row) && isTRUE(runs[[i]]$saved_idx > 0L)) {
        row <- .FirstRow(payload$logFilePaths[i])
        if (!is.na(row)) payload$runs[[i]]$first_row <- row
      }
    }
  }
  # A master save names the move set from its runs, so that a resume can check
  # it rebuilt the same one.
  ref <- Filter(function(r) !is.null(r$moveWeights), runs)
  if (length(ref)) {
    moveWeights <- moveWeights %||% ref[[length(ref)]]$moveWeights
    phase       <- phase %||% ref[[length(ref)]]$phase
  }
  if (!is.null(moveWeights))  payload$moveWeights  <- moveWeights
  if (!is.null(phase))        payload$phase        <- phase
  if (!is.null(model))        payload$model        <- model
  if (!is.null(serialPhase))  payload$serialPhase  <- serialPhase
  if (!is.null(verdict))      payload$verdict      <- verdict

  # Atomic write: save to a sibling .tmp first, then rename over the target.
  # file.rename() is atomic on POSIX and on Windows (same-volume).  This is
  # essential for parallel workers under SIGKILL/SIGTERM: a torn saveRDS()
  # leaves a corrupt .ckp that ResumeMkPrime cannot read.  The .tmp may
  # survive an interrupted save; ignore stray .tmp files on read.
  tmpFile <- paste0(file, ".tmp")
  saveRDS(payload, tmpFile)
  if (!suppressWarnings(file.rename(tmpFile, file))) {
    cli::cli_warn(c(
      "Checkpoint not updated: could not replace {.file {file}}.",
      "i" = "It still holds an earlier state; the new one is in \\
             {.file {tmpFile}}."
    ))
  }
}


# Each run's position in the job as launched. Runs from a checkpoint that
# predates the field are taken to be in order.
.RunIndices <- function(runs) {
  idx <- lapply(runs, `[[`, "run_index")
  if (length(idx) && !any(vapply(idx, is.null, logical(1)))) {
    as.integer(unlist(idx))
  } else {
    seq_along(runs)
  }
}


# A parallel job returns only the runs that finished. Its master checkpoint
# keeps the state each dropped run was launched from, so the job resumes
# whole rather than without them, and why it was dropped, for a resume that
# stops before launching it again.
.WithDroppedRuns <- function(returned, launched, drops = .EmptyDrops()) {
  launched[.RunIndices(returned)] <- returned
  for (i in seq_len(nrow(drops))) {
    launched[[drops$run[i]]]$dropped <- drops[i, ]
  }
  launched
}


# `drops`, with the record that `resumed`, the checkpoint's runs, hold of any
# other run that is missing from `returned`.
.CarryDrops <- function(drops, returned, resumed) {
  absent <- setdiff(seq_along(resumed), c(.RunIndices(returned), drops$run))
  drops <- do.call(rbind, c(list(drops), lapply(resumed[absent], `[[`, "dropped")))
  drops <- drops[order(drops$run), ]
  rownames(drops) <- NULL
  # Return:
  drops
}


# A worker that was killed or failed may have checkpointed its own run past
# the state it was launched from; that later state is the one to keep. The
# per-run file must postdate the worker's launch, or it is left from an
# earlier session.
.RecoverDroppedRuns <- function(launched, returned, checkpointFile,
                                launchTimes) {
  if (length(launched) < 2L) return(launched)
  perRunPaths <- .CkpFilePaths(checkpointFile, length(launched))
  if (is.null(perRunPaths)) return(launched)
  for (i in setdiff(seq_along(launched), .RunIndices(returned))) {
    if (is.na(launchTimes[i]) || !file.exists(perRunPaths[i])) next
    ck  <- tryCatch(readRDS(perRunPaths[i]), error = function(e) NULL)
    run <- if (length(ck$runs)) ck$runs[[1L]]
    if (is.null(run) || !identical(as.integer(run$run_index %||% i), i)) next
    if (isTRUE(as.numeric(ck$timestamp) > launchTimes[i]) &&
        isTRUE((run$actual_iter %||% 0) >
                 (launched[[i]]$actual_iter %||% 0))) {
      launched[[i]] <- run
    }
  }
  launched
}


# First iteration for each run when resuming.
#
# A run carries its own position in `actual_iter`.  One that has neither that
# nor a `phase` never entered the batch loop, so it starts at 1: `fallback` is
# a job-wide maximum, and inheriting it would place the run past `mcmc$warmup`,
# so it would enter the Sample phase having had no warmup at all.
#
# @keywords internal
.ResumeStartIters <- function(runs, fallback) {
  vapply(runs, function(r) {
    if (!is.null(r$actual_iter)) {
      as.integer(r$actual_iter) + 1L
    } else if (is.null(r$phase)) {
      1L
    } else {
      as.integer(fallback)
    }
  }, integer(1L))
}


# Rebuild the master checkpoint from per-run checkpoints written by parallel
# workers.  Used by ResumeMkPrime() when the parent process did not exit
# cleanly (SIGKILL, SLURM walltime overrun): in that case the master .ckp is
# stale or missing, but each callr worker has been writing its own .ckp every
# `checkEvery` iterations.  Returns invisibly the iter that was synthesised;
# 0L means nothing on disk to synthesise (caller falls back to fresh start).
#
# @keywords internal
.SynthesiseMasterFromPerRun <- function(checkpointFile, nRuns) {
  if (is.null(checkpointFile) || nRuns <= 1L) return(invisible(0L))
  perRunPaths <- .CkpFilePaths(checkpointFile, nRuns)
  if (is.null(perRunPaths)) return(invisible(0L))

  perRunExists <- file.exists(perRunPaths)
  if (!any(perRunExists)) return(invisible(0L))

  ref <- if (file.exists(checkpointFile)) {
    tryCatch(readRDS(checkpointFile), error = function(e) NULL)
  }

  # A per-run checkpoint written before the master predates the state the
  # master holds -- typically one left by a discarded run -- so it is refused,
  # not merged. Payload timestamps are compared, not file times, which a copy
  # may not preserve.
  perRun     <- vector("list", nRuns)
  mergedRuns <- vector("list", nRuns)
  iters      <- integer(nRuns)
  for (i in which(perRunExists)) {
    ck <- .ReadCkp(perRunPaths[i])
    fresh <- is.null(ref$timestamp) || isTRUE(ck$timestamp > ref$timestamp)
    # `x_1.ckp` may be the checkpoint of a job of its own.
    if (.IsRunCkp(ck, checkpointFile) && length(ck$runs) >= 1L && fresh) {
      perRun[[i]]     <- ck
      mergedRuns[[i]] <- ck$runs[[1L]]
      iters[i]        <- as.integer(ck$iter %||% 0L)
    }
  }

  # If no per-run ckp is usable, leave master alone.
  readable <- !vapply(perRun, is.null, logical(1))
  if (!any(readable)) return(invisible(0L))

  # Reference payload: prefer master (already has full metadata for the
  # multi-run format); else any successfully-read per-run ckp.
  refFile <- checkpointFile
  if (is.null(ref)) {
    refFile <- perRunPaths[readable][1L]
    ref     <- perRun[readable][[1L]]
  }
  .CheckPerRunCkps(perRun, perRunPaths, ref, refFile)

  # Fill any null slots from the master's initial state.  In normal use
  # .RunWithRecovery writes an iter-0 master ckp with all initial run
  # states before launching workers, so ref$runs has nRuns entries and
  # this just restarts that run from scratch.  We do NOT clone from
  # another run's per-run ckp -- that would launch two chains from the
  # same state, defeating cross-run R-hat diagnostics.
  # A per-run checkpoint standing in for the master holds only its own run.
  initialRuns <- if (identical(refFile, checkpointFile)) ref$runs
  for (i in seq_len(nRuns)) {
    if (is.null(mergedRuns[[i]])) {
      if (length(initialRuns) >= i && !is.null(initialRuns[[i]])) {
        mergedRuns[[i]] <- initialRuns[[i]]
      }
      # else: leave NULL; ResumeMkPrime will fail with a clear error.
    }
  }

  if (any(vapply(mergedRuns, is.null, logical(1)))) {
    missingIdx <- which(vapply(mergedRuns, is.null, logical(1)))
    cli::cli_warn(c(
      "Synthesised master is missing state for run{?s} \\
       {.val {missingIdx}} (no per-run ckp and no initial state in master).",
      "i" = "Resume will likely fail; consider \\
             {.code RunMkPrime(..., overwrite = TRUE)} for a fresh run."
    ))
  }

  maxIter <- max(iters, 0L)
  .SaveCheckpoint(mergedRuns, ref$mcmc, maxIter, ref$paramNames,
                  checkpointFile, moveWeights = ref$moveWeights,
                  phase = ref$phase, model = ref$model,
                  serialPhase = ref$serialPhase,
                  likelihoodVersion = ref$likelihoodVersion %||% 1L)
  invisible(maxIter)
}


# The pieces of a synthesised master must describe one job: a per-run file
# from another run or session would otherwise have its state merged silently.
# The run state records no tip labels, so the tip count stands in for them.
.CheckPerRunCkps <- function(perRun, perRunPaths, ref, refFile) {
  Shape <- function(paramNames, run) {
    edge <- run$chains[[1L]]$edge
    list(paramNames = paramNames, nEdge = nrow(edge),
         nChains = length(run$chains), nTip = as.integer(min(edge[, 1L])) - 1L)
  }
  # A master whose workers were all killed holds no runs to compare against.
  refRuns <- Filter(Negate(is.null), ref$runs)
  refRun <- if (length(refRuns)) {
    refRuns[[1L]]
  } else {
    Filter(Negate(is.null), perRun)[[1L]]$runs[[1L]]
  }
  want <- Shape(ref$paramNames, refRun)
  for (i in which(!vapply(perRun, is.null, logical(1)))) {
    run <- perRun[[i]]$runs[[1L]]
    got <- Shape(perRun[[i]]$paramNames, run)
    bad <- names(want)[!mapply(identical, want, got)]
    if (!is.null(run$run_index) && run$run_index != i) {
      bad <- c(bad, "run index")
    }
    if (length(bad)) {
      cli::cli_abort(c(
        "Per-run checkpoint {.file {perRunPaths[i]}} does not match \\
         {.file {refFile}}.",
        "x" = "Differs in: {bad}.",
        "i" = "It may be left from another run. Delete it to resume from \\
               the master, or start a fresh run with \\
               {.code RunMkPrime(..., overwrite = TRUE)}."
      ))
    }
  }
  invisible(NULL)
}


# A checkpoint carries no schema version for its `model` and `mcmc`, so one
# written before a field existed lacks it, and a `%||%` fallback at the point
# of use would silently pick a value the run never had. Fill each missing
# field with the default the constructor gives now -- for the model, the
# default under the checkpoint's own `kPrimePrior` -- and say so.
#
# @keywords internal
.MigrateCheckpoint <- function(checkpoint) {
  Missing <- function(x, defaults) {
    fill <- defaults[setdiff(names(defaults), names(x))]
    fill[!vapply(fill, is.null, logical(1))]
  }
  filled <- character(0)
  if (!is.null(checkpoint$model)) {
    kPrimePrior <- checkpoint$model$kPrimePrior %||% "geometric"
    fill <- Missing(checkpoint$model, MkPrimeModel(kPrimePrior = kPrimePrior))
    checkpoint$model[names(fill)] <- fill
    filled <- c(filled, sprintf("model$%s = %s", names(fill),
                                vapply(fill, .DeparseSetting, character(1))))
  }
  if (!is.null(checkpoint$mcmc)) {
    fill <- Missing(checkpoint$mcmc, MkPrimeMCMC())
    checkpoint$mcmc[names(fill)] <- fill
    filled <- c(filled, sprintf("mcmc$%s = %s", names(fill),
                                vapply(fill, .DeparseSetting, character(1))))
  }
  if (length(filled)) {
    cli::cli_warn(c(
      "Checkpoint predates {length(filled)} setting{?s}; using current \\
       default{?s}:",
      stats::setNames(filled, rep("*", length(filled)))
    ))
  }
  checkpoint
}


.DeparseSetting <- function(x) {
  txt <- paste(deparse(x, width.cutoff = 60L), collapse = " ")
  if (nchar(txt) > 60L) paste0(substr(txt, 1L, 57L), "...") else txt
}


# MkPrimeMCMC() settings a resume can take from the caller: they bound or
# report on the run without changing its kernel or its output layout.
.kResumableMcmc <- c("nIter", "maxTime", "minEss", "minTreeEss",
                     "cancelFile", "nCore", "pollInterval", "cancelGrace",
                     "progressFn", "plotEvery")

# Combine the checkpoint's `mcmc` with settings the caller supplied on resume,
# reporting each conflict rather than silently preferring either side.
# `override` is an MkPrimeMCMC object, or a named list of its fields.
#
# @keywords internal
.ResumeMcmc <- function(mcmc, override) {
  if (is.null(override)) return(mcmc)
  if (!is.list(override) || (length(override) && is.null(names(override)))) {
    cli::cli_abort(
      "{.arg mcmc} must be an {.cls MkPrimeMCMC} object or a named list.")
  }
  override <- unclass(override)
  # A run stores these absolute; the call that resumes it may not.
  for (f in intersect(c("logFile", "treeFile", "checkpointFile"),
                      names(override))) {
    if (is.null(override[[f]]) || !.IsAbsolutePath(mcmc[[f]] %||% "")) next
    override[[f]] <- .AbsolutePath(override[[f]])
    if (.SamePath(override[[f]], mcmc[[f]])) override[[f]] <- mcmc[[f]]
  }
  differs <- vapply(names(override), function(f) {
    !identical(override[[f]], mcmc[[f]])
  }, logical(1))
  fields <- names(override)[differs]
  # A job that made no checks needs some before it can take on a criterion.
  resumable <- c(.kResumableMcmc,
                 if (!isTRUE(mcmc$checkEvery > 0)) "checkEvery")
  applied <- intersect(fields, resumable)
  # In a whole MkPrimeMCMC object, NULL and "auto" are unresolved defaults,
  # not a request to change what the run resolved them to.
  kept <- Filter(function(f) {
    !is.null(override[[f]]) && !identical(override[[f]], "auto")
  }, setdiff(fields, resumable))
  for (f in applied) {
    mcmc[f] <- list(override[[f]])
  }
  if (length(applied)) {
    .AlertInfo("Resuming with {.arg {applied}} from this call, not the \\
                checkpoint.")
  }
  if (length(kept)) {
    cli::cli_warn(c(
      "Resume keeps the checkpoint's {.arg {kept}}.",
      "i" = "The chain was built with {cli::qty(length(kept))}{?it/them}; \\
             start a fresh run with {.code overwrite = TRUE} to change \\
             {cli::qty(length(kept))}{?it/them}."
    ))
  }
  mcmc
}


#' Resume MCMC from a checkpoint
#'
#' Loads a checkpoint file and continues the MCMC from where it left off.
#' The remaining iterations will be appended to the existing samples.
#' Called automatically by [RunMkPrime()] when a checkpoint file exists
#' and `overwrite = FALSE`.
#'
#' @param checkpointFile Path to the checkpoint RDS file; if it has been
#'   copied or moved, its log and tree files must be beside it.
#' @param data A `phyDat` or `MkPrimeData` object (must match original).
#' @param model An `MkPrimeModel` object.  If `NULL` (the default),
#'   the model stored in the checkpoint is used.  Otherwise, if it leaves
#'   `expSteps` unset, the checkpoint's is used, so the prior mean tree
#'   length does not change mid-chain; an unset `treeLengthRate` is the
#'   checkpoint's too, unless `treeLengthShape` differs from the
#'   checkpoint's, when the rate is resolved from the new shape.
#'   Fields that a checkpoint predates are filled with current defaults,
#'   with a warning.  A `coding`, `relabel`, `kPrimePrior`,
#'   `likelihoodMode`, `qHeterogeneity`, `nCat`, `nBetaCat`, `kprimeTruncK`,
#'   `kprimeLogseriesC` or `empiricalNObs` that differs from the
#'   checkpoint's is an error.
#' @param tree A `phylo` object, used only to check tip labels.  Usually
#'   `NULL`.
#' @param mcmc `NULL` (the default) to continue with the checkpoint's MCMC
#'   settings, or an `MkPrimeMCMC` object (or a named list of its fields)
#'   whose run-bounding settings -- `nIter`, `maxTime`, `minEss`,
#'   `minTreeEss`, `cancelFile`, `nCore`, `pollInterval`, `cancelGrace`,
#'   `progressFn` and `plotEvery` -- replace the checkpoint's, as does
#'   `checkEvery` if the checkpoint made no convergence checks.  Other
#'   settings fix the sampler and are kept from the checkpoint, with a
#'   warning where they differ.  [RunMkPrime()] passes the options it was
#'   given when it resumes automatically.
#' @param neomorphic,knownStates Passed to [MkPrimeData()] if `data`
#'   is a `phyDat` object.
#' @inheritParams RunMkPrime
#'
#' @return An `MkPosterior` object with combined samples.
#' @family running analyses
#' @export
ResumeMkPrime <- function(checkpointFile, data, tree = NULL,
                           neomorphic = integer(0),
                           knownStates = integer(0),
                           model = NULL,
                           mcmc = NULL,
                           verbosity = MkPrimeVerbosity()) {
  oldOpts <- options(MkPrime.verbosity = .CheckVerbosity(verbosity))
  on.exit(options(oldOpts), add = TRUE)
  mcmcOverride <- mcmc
  # Parallel-mode recovery: if the parent process did not exit cleanly
  # (SIGKILL / SLURM walltime overrun), the master .ckp is stale or
  # missing but each callr worker wrote its own per-run .ckp.  Rebuild
  # the master from those before reading it.  See .SynthesiseMasterFromPerRun.
  master <- .ReadCkp(checkpointFile)

  inferredNRuns <- if (!is.null(master)) {
    master$mcmc$nRuns %||% 1L
  } else {
    # Master missing or corrupt: infer nRuns from the per-run ckps.
    found <- .NumberedFiles(checkpointFile)
    runCkps <- Filter(function(ck) .IsRunCkp(ck, checkpointFile),
                      lapply(found, .ReadCkp))
    if (length(runCkps) == 0L) {
      dir <- dirname(checkpointFile)
      cli::cli_abort(c(
        "Cannot resume: {.file {checkpointFile}} is missing/unreadable \\
         and no per-run ckps were found in {.path {dir}}.",
        "x" = if (length(found)) {
          "Cannot read {.file {found}}, or {cli::qty(length(found))}\\
           {?it belongs/they belong} to other jobs."
        },
        "i" = "Start a fresh run with {.code RunMkPrime(..., overwrite = TRUE)}."
      ))
    }
    runCkps[[1L]]$mcmc$nRuns %||% length(found)
  }

  locks <- .NewLocks()
  on.exit(.Unlock(locks), add = TRUE)
  .Lock(checkpointFile, locks)

  if (inferredNRuns > 1L) {
    .SynthesiseMasterFromPerRun(checkpointFile, inferredNRuns)
  }

  checkpoint <- .ReadCkp(checkpointFile)
  if (is.null(checkpoint)) {
    cli::cli_abort(c(
      "Cannot resume: {.file {checkpointFile}} cannot be read, or rebuilt \\
       from its runs' checkpoints.",
      "i" = "Start a fresh run with {.code RunMkPrime(..., overwrite = TRUE)}."
    ))
  }

  version <- checkpoint$version %||% 1L
  if (!version %in% c(1L, 2L, 3L)) {
    cli::cli_abort("Unsupported checkpoint version: {version}.")
  }
  isStreaming <- version >= 2L
  .CheckLikelihoodVersion(checkpoint$likelihoodVersion)

  if (inherits(data, "MkPrimeData")) {
    mkd <- data
  } else {
    mkd <- MkPrimeData(data, neomorphic = neomorphic,
                       knownStates = knownStates)
  }

  # Before migration fills fields the checkpoint predates with defaults.
  savedModel <- checkpoint$model
  checkpoint <- .MigrateCheckpoint(checkpoint)

  # The prior's data-derived defaults are fixed when the chain starts, so a
  # resume takes them from the checkpoint rather than re-deriving them from a
  # fresh start tree, which would shift the tree-length prior mid-chain.
  ckModel <- checkpoint$model
  if (is.null(model)) {
    model <- ckModel %||% MkPrimeModel()
  } else if (!is.null(ckModel) && is.null(model$expSteps)) {
    model$expSteps <- ckModel$expSteps
    # A changed shape re-derives the rate from expSteps.
    if (is.null(model$treeLengthRate) &&
        isTRUE(all.equal(as.numeric(model$treeLengthShape),
                         as.numeric(ckModel$treeLengthShape)))) {
      model$treeLengthRate <- ckModel$treeLengthRate
    }
  }
  .CheckResumeModel(savedModel, model)
  if (identical(model$coding, "informative")) {
    mkd <- .DropUninformable(mkd)
  }
  .CheckDataFingerprint(checkpoint$mcmc$dataFingerprint, mkd)
  mkd <- .OrderTipsAs(mkd, checkpoint$mcmc$tipLabels)
  model <- .FinalizeModel(model, NULL, mkd)

  if (!is.null(tree)) .CheckTipLabels(tree, mkd)

  runDir <- .RunDirectory(checkpoint$mcmc$checkpointFile, checkpointFile)
  checkpoint <- .RebaseCheckpoint(checkpoint, checkpointFile, runDir)
  runs <- checkpoint$runs
  mcmc <- .ResumeMcmc(checkpoint$mcmc, mcmcOverride)
  .RequireChecks(mcmc)
  .ClearObeyedCancelFile(mcmc$cancelFile, checkpoint$runs)
  mcmc$tipLabels <- rownames(mkd$matrix)
  for (f in c("logFile", "treeFile", "checkpointFile")) {
    mcmc[f] <- list(.AbsolutePath(mcmc[[f]], runDir))
  }
  .RequireMarginalKSupported(model, mkd, mcmc$partitionSpec)
  if (!is.null(mcmc$partitionSpec$partition)) {
    mkd$partitions <- .BuildPartitions(mkd,
                                       partition = mcmc$partitionSpec$partition)
  }
  startIter <- checkpoint$iter + 1L
  nRuns <- mcmc$nRuns
  # A parallel job keeps only the runs that returned a state, so a checkpoint
  # can hold fewer runs than the job has; resuming it would index past them.
  present <- !vapply(runs, is.null, logical(1))
  runIdx  <- .RunIndices(runs)[present]
  if (length(runs) != nRuns || !identical(runIdx, seq_len(nRuns))) {
    absent <- setdiff(seq_len(nRuns), runIdx)
    cli::cli_abort(c(
      "Checkpoint holds state for {length(runIdx)} of {nRuns} run{?s}.",
      "x" = "No state for {cli::qty(length(absent))}run{?s} {.val {absent}}.",
      "i" = "A parallel worker's run may have been dropped when it failed, \\
             was killed or never launched. Start a fresh run with \\
             {.code RunMkPrime(..., overwrite = TRUE)}."
    ))
  }
  for (i in seq_len(nRuns)) runs[[i]]$run_index <- i
  for (ch in unlist(lapply(runs, `[[`, "chains"), recursive = FALSE)) {
    .CheckStartLogLik(ch, .ChainTree(ch, mkd), mkd, model)
  }
  if (is.finite(mcmc$nIter) && mcmc$nIter < startIter) {
    .AlertWarning(
      "Checkpoint is at iteration {startIter - 1L}, past {.arg nIter} = \\
       {mcmc$nIter}: no further iterations will run.")
  }

  # Derive nEdge and paramNames: version 2 stores them directly;
  # version 1 derives from the sample matrix column names.
  if (isStreaming) {
    nEdge      <- nrow(runs[[1]]$chains[[1]]$edge)
    paramNames <- checkpoint$paramNames
    relativeLog    <- !.IsAbsolutePath(checkpoint$logFilePaths)
    logFilePaths   <- .AbsolutePath(checkpoint$logFilePaths, runDir)
    # v3+ stores treeFilePaths explicitly; v2 must derive it on the fly.
    treeFilePaths  <- .AbsolutePath(checkpoint$treeFilePaths, runDir) %||%
                      .TreeFilePaths(mcmc$treeFile, nRuns)
    # The place of a temporary log that is lost may be gone too.
    toLock <- .FilesToLock(mcmc, logFilePaths, treeFilePaths)
    .Lock(toLock[dir.exists(dirname(toLock))], locks)

    # Check whether log files exist.  If they were temp files (deleted on
    # clean exit), recreate them so the chain can resume from checkpoint
    # state.  Previous samples are lost (they were loaded into memory in
    # the original result).
    lostLogs <- relativeLog & !file.exists(logFilePaths)
    if (any(lostLogs)) {
      cli::cli_abort(c(
        "Cannot find the log files this checkpoint recorded: \\
         {.file {logFilePaths[lostLogs]}}.",
        "i" = "The checkpoint holds relative paths, which resolve against \\
               the directory the run started in; resume from there with \\
               {.fn setwd}."
      ))
    }
    nTrees <- vapply(runs, function(r) as.integer(r$tree_saved_idx %||% 0L),
                     integer(1))
    lostTrees <- if (!is.null(treeFilePaths)) {
      nTrees > 0L & file.exists(logFilePaths) & !file.exists(treeFilePaths)
    }
    if (any(lostTrees)) {
      cli::cli_abort(c(
        "Cannot find the trees this checkpoint recorded: \\
         {.file {treeFilePaths[lostTrees]}}.",
        "i" = "Restore the file. Or, to continue from the checkpoint without \\
               its earlier samples, move {.file {logFilePaths[lostTrees]}} \\
               elsewhere."
      ))
    }
    logsRecreated <- FALSE
    for (i in seq_along(logFilePaths)) {
      if (!file.exists(logFilePaths[i])) {
        logFilePaths[i] <- tempfile("mkp_resume_", fileext = ".log")
        writeLines(paste(c("Sample", paramNames), collapse = "\t"),
                   logFilePaths[i])
        runs[[i]]$log_path       <- logFilePaths[i]
        runs[[i]]$first_row      <- NULL
        runs[[i]]$saved_idx      <- 0L
        runs[[i]]$tree_saved_idx <- 0L
        runs[[i]]$tree_samples   <- NULL
        # The trees that go with the lost log are not this resume's to rewind.
        if (!is.null(treeFilePaths)) {
          treeFilePaths[i] <- sub("\\.log$", "_trees.nwk", logFilePaths[i])
          runs[[i]]$tree_path <- treeFilePaths[i]
        }
        logsRecreated <- TRUE
      }
    }
    if (logsRecreated) {
      cli::cli_warn(c(
        "Original log files not found.",
        "!" = "Resuming from checkpoint state; previous samples unavailable.",
        "i" = if (!is.null(treeFilePaths)) {
          "Existing tree files are kept; new trees go to a temporary file."
        }
      ))
    }
    # As in RunMkPrime(), samples from a log the user did not name are
    # returned in memory.
    ownLog <- logsRecreated ||
      identical(mcmc$logFile, .CkpLogFile(mcmc$checkpointFile)) ||
      identical(mcmc$logFile, .CkpLogFile(mcmc$checkpointFile, old = TRUE))
    convWindowSize <- .ComputeConvWindowSize(mcmc)
  } else {
    nEdge      <- sum(grepl("^br_", colnames(runs[[1]]$samples)))
    paramNames <- colnames(runs[[1]]$samples)
    logFilePaths   <- NULL
    treeFilePaths  <- NULL
    convWindowSize <- 0L
    ownLog         <- FALSE
  }

  hasNeo <- any(mkd$type == "neomorphic")
  nTrans <- sum(mkd$type == "transformational")

  qHet <- isTRUE(model$qHeterogeneity)
  # The move set must be the one the run was using, so both inputs that decide
  # it travel in the checkpoint's `mcmc`. A checkpoint that predates them has
  # neither, and falls back to an unpartitioned, free-topology schedule.
  resumeFixTopology <- isTRUE(mcmc$fixTopology)
  resumePartition   <- mcmc$partitionSpec

  moves <- if (is.null(resumePartition)) {
    .BuildMoves(nEdge, nTrans, hasNeo, mcmc,
                fixTopology = resumeFixTopology,
                kPrimePrior = model$kPrimePrior %||% "geometric",
                qHeterogeneity = qHet,
                joint2d = isTRUE(mcmc$joint2d),
                likelihoodMode = model$likelihoodMode %||% "sampled_k",
                rateNeoLive = .RateNeoLive(mkd))
  } else {
    .BuildMovesPartitioned(nEdge, nTrans, hasNeo, mcmc,
                partitionSpec = resumePartition,
                fixTopology = resumeFixTopology,
                kPrimePrior = model$kPrimePrior %||% "geometric",
                qHeterogeneity = qHet,
                joint2d = isTRUE(mcmc$joint2d),
                priorOnClassRateLogSd =
                  model$priorOnClassRateLogSd,
                likelihoodMode = model$likelihoodMode %||% "sampled_k",
                rateNeoLive = .RateNeoLive(mkd))
  }
  moves <- .WithExtensionMoves(moves, model)
  mcmc$fixedCols <- .FixedCols(paramNames, moves)

  # Self-check against the run being resumed. The checkpoint records the move
  # weights by name, so a rebuild that has drifted is detectable even for
  # checkpoints written before the two fields above existed -- which is the
  # only warning those older files can be given.
  storedMoveNames <- names(checkpoint$moveWeights)
  rebuiltMoveNames <- vapply(moves, function(m) m$name, character(1))
  # Checkpoints written before these moves were gated on .RateNeoLive() hold
  # them for neomorphic-only data, where they have nothing to act on.
  inertMoves <- if (.RateNeoLive(mkd)) character(0) else
    intersect(storedMoveNames, .kRateNeoMoves)
  if (length(inertMoves)) {
    cli::cli_inform(c(
      "Dropping {.val {inertMoves}} from the checkpoint's move set.",
      "i" = "This checkpoint predates the change that makes these moves \\
             inert unless the data mix neomorphic and other characters."
    ))
    storedMoveNames <- setdiff(storedMoveNames, inertMoves)
    runs <- lapply(runs, .DropMoveCounts, inertMoves)
  }
  if (length(storedMoveNames) && !setequal(rebuiltMoveNames, storedMoveNames)) {
    added   <- setdiff(rebuiltMoveNames, storedMoveNames)
    dropped <- setdiff(storedMoveNames, rebuiltMoveNames)
    cli::cli_abort(c(
      "Resumed move set differs from the one this checkpoint was written with.",
      i = if (length(added)) "Gained: {.val {added}}." else NULL,
      i = if (length(dropped)) "Lost: {.val {dropped}}." else NULL,
      i = "The checkpoint's per-move counts cannot be carried to a different
           schedule. Start a fresh run with
           {.code RunMkPrime(..., overwrite = TRUE)}."
    ))
  }

  # Checked here too, not only in each run: a parallel worker that aborts is
  # dropped, and the job would carry on without it.
  runs <- lapply(runs, .AlignRunCounts, rebuiltMoveNames)

  if (identical(mcmc$thin, "auto")) {
    mcmc$thin <- length(moves)
  }
  # A run that adapted thin carries the value and `thinAdapted`; one that has
  # not yet adapted it still should.
  if (is.null(mcmc[["treeThin"]])) mcmc$treeThin <- mcmc$thin
  .WarnUnreachableCriteria(mcmc)

  # Chain state pairs tip i with data row i, whatever order `tree` was in.
  tipLabels       <- rownames(mkd$matrix)
  # Index of br_1 in the stored layout; the layout lives in .ParamNames().
  brColStart      <- .BrColStart(paramNames)

  # --- Sequential per-run execution ---
  stopReason <- "max_iter"
  actualIter <- if (is.finite(mcmc$nIter)) mcmc$nIter else startIter - 1L

  # M-149 #7: per-run startIters from individual actual_iter
  perRunStarts <- .ResumeStartIters(runs, startIter)

  # Rewind each log, and each run's own newick stream, to the checkpoint: the
  # chain state doesn't cover samples flushed since.  Every file is checked
  # before any is changed, so that a refusal leaves them all as they were.
  # Buffer reinit happens inside .RunMkPrimeSingleRun.
  .RefuseTakenRunCkps(mcmc)
  logHeader <- paste(c("Sample", paramNames), collapse = "\t")
  for (rewind in if (isStreaming) c(FALSE, TRUE)) {
    for (run in seq_len(nRuns)) {
      nSaved <- as.integer(runs[[run]]$saved_idx %||% 0L)
      .TruncateLogToN(logFilePaths[run], nSaved,
                      sampling = identical(runs[[run]]$phase, "Sample"),
                      header = logHeader, rewind = rewind,
                      firstRow = if (nSaved > 0L) runs[[run]]$first_row)
      .TruncateTreeToN(
        treeFilePaths[run],
        as.integer(runs[[run]]$tree_saved_idx %||% 0L),
        logFilePath = logFilePaths[run],
        saved_idx   = nSaved,
        treeEvery   = as.integer(
          (runs[[run]][["treeThin"]] %||% mcmc$treeThin) /
            (runs[[run]][["thin"]] %||% mcmc$thin)),
        rewind      = rewind
      )
    }
  }
  for (run in seq_along(treeFilePaths)) {
    if (!file.exists(treeFilePaths[run])) {
      # The run had saved no trees, or its log was lost.
      file.create(treeFilePaths[run])
    } else if (is.null(runs[[run]]$tree_samples)) {
      runs[[run]]$tree_samples <- .ReadRunTrees(treeFilePaths[run], tipLabels)
    }
  }

  # A converged job whose log is lost has no samples left to return.
  jobConverged <- isStreaming && !logsRecreated &&
    .JobStillConverged(checkpoint$verdict, mcmc)
  if (jobConverged ||
      is.finite(mcmc$nIter) && all(perRunStarts > mcmc$nIter)) {
    result <- .BuildResult(runs, model, mkd, mcmc, paramNames, logFilePaths,
                           max(perRunStarts) - 1L,
                           if (jobConverged) "converged" else "max_iter")
    return(if (ownLog) .LoadLogSamples(result, logFilePaths) else result)
  }

  # Live run state for the interrupt handler, mirroring `.RunWithRecovery`.
  # The local `runs` is refreshed only on normal return, so it is the state
  # the resume began from for as long as the resume is still running.
  shared <- new.env(parent = emptyenv())
  shared$runs        <- runs
  shared$actualIter  <- 0L
  shared$moveWeights <- checkpoint$moveWeights
  shared$phase       <- checkpoint$phase
  shared$mcmc        <- mcmc

  resumedRuns <- runs
  drops       <- .EmptyDrops()
  tryCatch({
    if (isStreaming && isTRUE(mcmc$nCore > 1L) && nRuns > 1L) {
      # Parallel resume: mirror the RunMkPrime parallel branch.  Each worker
      # has its own treeFile and streams to it, appending to the tail this
      # session's rewind left in place, so `tree_saved_idx` carries forward
      # and nothing is written coordinator-side.
      parResult    <- .RunParallelRuns(mkd, model, mcmc, runs, moves,
                                        tipLabels, paramNames, nEdge,
                                        brColStart, treeFilePaths,
                                        TRUE, logFilePaths, convWindowSize,
                                        startIters = perRunStarts)
      runs         <- parResult$runs
      logFilePaths <- parResult$logFilePaths
      stopReason   <- parResult$stopReason
      actualIter   <- parResult$actualIter
      drops        <- parResult$drops

      if (!is.null(mcmc$checkpointFile)) {
        launchRuns <- .RecoverDroppedRuns(parResult$launchStates, runs,
                                          mcmc$checkpointFile,
                                          parResult$launchTimes)
        .SaveCheckpoint(.WithDroppedRuns(runs, launchRuns, drops), mcmc,
                        actualIter, paramNames, mcmc$checkpointFile,
                        model = model,
                        verdict = .JobVerdict(stopReason, runs, mcmc))
      }
    } else if (isStreaming && nRuns >= 2L && !is.null(mcmc$maxRhat)) {
      # M-146: cross-run R-hat convergence orchestrator
      # M-149 #6: skip Phase 1 if checkpoint was during Phase 2
      serialResult <- .RunSerialRuns(mkd, model, mcmc, runs, moves,
                                      tipLabels, paramNames, nEdge,
                                      brColStart, logFilePaths,
                                      convWindowSize,
                                      treeFilePaths = treeFilePaths,
                                      startIters = perRunStarts,
                                      shared = shared,
                                      startPhase = checkpoint$serialPhase %||% 1L)
      runs       <- serialResult$runs
      stopReason <- serialResult$stopReason
      actualIter <- serialResult$actualIter
    } else {
      # A run not reached keeps its checkpointed state; .BuildResult() omits
      # it only if it never started sampling.
      startTime <- proc.time()["elapsed"]
      runMcmc   <- mcmc
      runMcmc$stuckHandOff <- TRUE
      for (run in seq_len(nRuns)) {
        if (.StillConverged(runs[[run]], mcmc)) {
          actualIter <- runs[[run]]$actual_iter
          next
        }
        # maxTime bounds the resumed job, not each run (#13).
        runMcmc$maxTime <- .RemainingBudget(mcmc$maxTime, startTime)
        if (.BudgetSpent(runMcmc$maxTime, run, nRuns)) {
          stopReason <- "max_time"
          break
        }
        runs[[run]] <- .RunMkPrimeSingleRun(
          mkd, model, runMcmc, runs[[run]], moves, tipLabels, run,
          paramNames, nEdge, brColStart,
          logFilePath    = if (isStreaming) logFilePaths[run] else NULL,
          cancelFile     = mcmc$cancelFile,
          checkpointFile = mcmc$checkpointFile,
          startIter      = perRunStarts[run],
          isStreaming    = isStreaming,
          convWindowSize = convWindowSize,
          treeFile       = if (is.null(treeFilePaths)) NULL else treeFilePaths[run],
          shared         = shared,
          # A run the checkpoint never started builds its weights afresh;
          # another run's carry the warmup cap on gibbs_kPrime (#403).
          resumeMoveWeights = if (!is.null(runs[[run]]$actual_iter)) {
            runs[[run]]$moveWeights %||% checkpoint$moveWeights
          }
        )
        shared$runs[[run]] <- runs[[run]]
        stopReason <- runs[[run]]$stop_reason
        actualIter <- runs[[run]]$actual_iter
        if (stopReason == "cancelled" ||
            .BudgetSpentDuring(stopReason, run, nRuns)) break
      }
      # The job converged only if every run did, not only the last.
      if (run == nRuns && !stopReason %in% c("cancelled", "max_time")) {
        runs <- .SingleTopologyStop(runs, mcmc, isStreaming)[["runs"]]
        stopReason <- .WorkersStopReason(
          vapply(runs, function(r) r$stop_reason %||% "max_iter",
                 character(1L)),
          nRuns
        )
      }
      if (nRuns > 1L && !is.null(mcmc$checkpointFile)) {
        .SaveCheckpoint(runs, mcmc, actualIter, paramNames,
                        mcmc$checkpointFile, model = model)
      }
    }
    result <- .BuildResult(runs, model, mkd, mcmc, paramNames, logFilePaths,
                           actualIter, stopReason,
                           drops = .CarryDrops(drops, runs, resumedRuns))
    if (ownLog) .LoadLogSamples(result, logFilePaths) else result
  },
  interrupt = function(cond) {
    # M-175: interrupt handler missing from resume path -- mirror .RunWithRecovery.
    isParallel <- isStreaming && isTRUE(mcmc$nCore > 1L) && nRuns > 1L
    liveRuns <- shared$runs
    # Flush before saving, so the checkpoint never counts rows the log lacks.
    logged <- TRUE
    if (!isParallel && !is.null(logFilePaths)) {
      for (i in seq_along(logFilePaths)) {
        tryCatch({
          liveRuns[[i]] <- .FlushUnlogged(liveRuns[[i]], logFilePaths[i])
        }, error = function(e) logged <<- FALSE)
      }
    }
    # Parallel workers share no state with this session; their per-run
    # checkpoints postdate the master this resume began from.
    if (isParallel && !is.null(mcmc$checkpointFile)) {
      tryCatch(.SynthesiseMasterFromPerRun(mcmc$checkpointFile, nRuns),
               error = function(e) NULL)
    }
    disk <- if (!is.null(mcmc$checkpointFile) &&
                file.exists(mcmc$checkpointFile)) {
      tryCatch(readRDS(mcmc$checkpointFile), error = function(e) NULL)
    }
    diskIter <- as.numeric(disk$iter %||% 0)
    # Run by run, the master must never move backwards: an earlier state
    # discards every sample beyond it on the next resume. `iter` is a double
    # wherever `.RunSerialRuns` wrote it, hence the numeric compare.
    RunIter <- function(r) as.numeric(r$actual_iter %||% 0)
    advanced <- FALSE
    for (i in seq_along(liveRuns)) {
      diskRun <- if (length(disk$runs) >= i) disk$runs[[i]]
      if (RunIter(diskRun) > RunIter(liveRuns[[i]])) {
        if (!is.null(treeFilePaths) && file.exists(treeFilePaths[i])) {
          diskRun$tree_samples <- .ReadRunTrees(treeFilePaths[i], tipLabels)
        }
        liveRuns[[i]] <- diskRun
      } else if (RunIter(liveRuns[[i]]) > RunIter(diskRun)) {
        advanced <- TRUE
      }
    }
    bestIter <- max(c(0, vapply(liveRuns, RunIter, numeric(1L))))
    ckpSaved <- diskIter > 0
    if (!is.null(mcmc$checkpointFile) && advanced && logged) {
      tryCatch({
        .SaveCheckpoint(liveRuns, mcmc, bestIter, paramNames,
                        mcmc$checkpointFile,
                        moveWeights = shared$moveWeights,
                        phase = shared$phase, model = model,
                        serialPhase = shared$serialPhase)
        ckpSaved <- TRUE
      }, error = function(e) NULL)
    }
    ckpIter <- max(bestIter, diskIter)
    # A bare MkPrimeRecover() reads the interrupted job's logs, as after
    # RunMkPrime(); they belong to the checkpoint, so it must not delete them.
    if (!is.null(logFilePaths)) {
      .mkp_env$recovery <- list(
        logFiles   = logFilePaths,
        treeFiles  = treeFilePaths,
        paramNames = paramNames,
        model      = model,
        data       = mkd,
        mcmc       = mcmc,
        isTempLog  = FALSE,
        time       = Sys.time()
      )
    }
    if (ckpSaved) {
      # PAR-007: cli_warn (not cli_alert_warning) renders bullet items.
      cli::cli_warn(c(
        "Run interrupted at iteration {ckpIter}.",
        "i" = "Checkpoint saved to {.file {mcmc$checkpointFile}}.",
        "i" = "Resume with \\
               {.code ResumeMkPrime(\"{mcmc$checkpointFile}\")}."
      ))
    } else {
      .AlertWarning("Run interrupted.")
    }
    .BuildResult(liveRuns, model, mkd, mcmc, paramNames, logFilePaths,
                 ckpIter, "interrupted")
  })
}


# A run's trees as its tree file holds them, numbered as the chain state is.
.ReadRunTrees <- function(treeFile, tipLabels) {
  lapply(.ReadTreeFile(treeFile, tipLabels), function(tr) {
    TreeTools::Preorder(TreeTools::RenumberTips(tr, tipLabels))
  })
}


# --- Start perturbation ---

#' Generate a perturbed starting tree for independent runs
#' @param topology Logical; if `FALSE`, perturb branch lengths only.
#' @keywords internal
.PerturbStart <- function(tree, topology = TRUE) {
  nTip <- length(tree$tip.label)
  if (nTip < 4L) return(tree)

  nNni <- if (topology) sample(2:5, 1) else 0L
  for (i in seq_len(nNni)) {
    treeLength <- sum(tree$edge.length)
    relBr <- tree$edge.length / treeLength
    prop <- ProposeNni(tree, treeLength, relBr)
    tree <- prop$tree
    tree$edge.length <- treeLength * prop$rel_br_lengths
  }

  tree$edge.length <- tree$edge.length *
    exp(rnorm(length(tree$edge.length), sd = 0.1))
  tree
}


# --- Internal helpers ---

#' Build the progress info list for callbacks
#' @keywords internal
.BuildProgressInfo <- function(runs, iter, mcmc, startTime,
                               recentAcc, paramNames,
                               phase = "Sample") {
  nRuns       <- length(runs)
  isStreaming <- !is.null(mcmc$logFile)
  runSamples <- lapply(runs, function(r) {
    if (isStreaming) {
      .ConvWindowRows(r, minRows = 1L)
    } else {
      idx <- r$saved_idx
      if (idx > 0L) r$samples[seq_len(idx), , drop = FALSE] else NULL
    }
  })

  hasNeo <- "rate_loss" %in% paramNames
  currentState <- lapply(runs, function(r) {
    s <- get_mcmc_state(r$chainStates[[1]])
    st <- list(log_lik = s$logLik, log_prior = s$logPrior,
               tree_length = s$treeLength,
               rate_log_sd = s$rateLogSd, p = s$p)
    if (hasNeo) st$rate_loss <- s$rateLoss
    st
  })

  list(
    iter = iter,
    nIter = mcmc$nIter,
    warmup = mcmc$warmup,
    inWarmup = phase == "Warmup",
    phase = phase,
    nRuns = nRuns,
    nChains = mcmc$nChains,
    runSamples = runSamples,
    currentState = currentState,
    recentAcceptance = recentAcc,
    elapsed = as.numeric(proc.time()["elapsed"] - startTime),
    paramNames = paramNames
  )
}


#' Build scale tuning matrix for run_mcmc_batch_cpp (nChains x nMoves)
#' @keywords internal
.BuildScaleTuningMatrix <- function(chainTuning, moves) {
  nChains <- length(chainTuning)
  nMoves <- length(moves)
  mat <- matrix(0.5, nChains, nMoves)
  for (ch in seq_len(nChains)) {
    tun <- chainTuning[[ch]]
    for (m in seq_along(moves)) {
      mv <- moves[[m]]
      mat[ch, m] <- switch(mv$name,
        tree_length = tun$scale_tree_length,
        rate_loss   = tun$scale_rate_loss,
        rate_log_sd = tun$scale_rate_log_sd,
        rate_neo    = tun$scale_rate_neo %||% 0.5,
        beta_scale  = tun$scale_beta_scale %||% 0.5,
        joint_tl_rls = tun$scale_joint_tl_rls %||% 0.5,
        joint_tl_rl  = tun$scale_joint_tl_rl %||% 0.5,
        joint_tl_rn  = tun$scale_joint_tl_rn %||% 0.5,
        dirichlet_branch = tun$dirichlet_alpha %||% 10,
        local_dirichlet  = tun$local_dirichlet_alpha %||% 10,
        dirichlet_simplex_class_w = tun$dirichlet_class_w_alpha %||% 10,
        p           = 0.5,  # Gibbs move: scale ignored by C++; placeholder
        gibbs_p_marginal = 0.5,  # data-aug Gibbs: scale ignored by C++
        mh_logit_p  = tun$scale_logit_p %||% 1.0,
        scale_hyper_tau = tun$scale_hyper_tau %||% 0.5,
        # Per-class moves carry name = "<type>_<c>" so they fall through to
        # the default; honour `tun$scale_class_rate_log_sd` by looking at
        # the move type instead.
        {
          if (!is.null(mv$type) &&
              mv$type == "scale_class_rate_log_sd") {
            tun$scale_class_rate_log_sd %||% 0.5
          } else if (identical(mv$type, "scale_param")) {
            tun[[mv$name]] %||% 0.5
          } else {
            0.5
          }
        }
      )
    }
  }
  mat
}


#' Build slice width matrix for run_mcmc_batch_cpp (nChains x nMoves)
#' @keywords internal
.BuildSliceWidthMatrix <- function(chainTuning, moves) {
  nChains <- length(chainTuning)
  nMoves <- length(moves)
  mat <- matrix(1.0, nChains, nMoves)  # Default width 1.0 (ignored for non-slice)
  for (ch in seq_len(nChains)) {
    tun <- chainTuning[[ch]]
    for (m in seq_along(moves)) {
      mat[ch, m] <- .SliceWidth(moves[[m]]$name, tun)
    }
  }
  mat
}


#' Initial slice-sampling width for one move.
#' @keywords internal
.SliceWidth <- function(moveName, tuning) {
  switch(moveName,
    slice_rate_loss   = tuning$slice_width_rate_loss %||% 1.0,
    slice_rate_neo    = tuning$slice_width_rate_neo %||% 1.0,
    slice_rate_log_sd = tuning$slice_width_rate_log_sd %||% 1.0,
    slice_tree_length = tuning$slice_width_tree_length %||% 1.0,
    slice_beta_scale  = tuning$slice_width_beta_scale %||% 1.0,
    slice_kprime_s    = tuning$slice_width_kprime_s %||% 0.5,
    slice_kprime_r    = tuning$slice_width_kprime_r %||% 1.0,
    1.0
  )
}


#' Build geometric temperature ladder
#' @keywords internal
.BuildTemperatureLadder <- function(nChains, heat) {
  if (nChains == 1L) return(1.0)
  heat^(seq(0, 1, length.out = nChains))
}


#' Build joint-rho matrix (nChains x nMoves) for 2D joint Bactrian moves
#' @keywords internal
.BuildJointRhoMatrix <- function(chainRhos, moves, nChains) {
  nMoves <- length(moves)
  mat <- matrix(0.0, nChains, nMoves)
  for (ch in seq_len(nChains)) {
    rhos <- chainRhos[[ch]]
    for (m in seq_along(moves)) {
      mat[ch, m] <- switch(moves[[m]]$name,
        joint_tl_rls = rhos$rho_tl_rls %||% 0.0,
        joint_tl_rl  = rhos$rho_tl_rl  %||% 0.0,
        joint_tl_rn  = rhos$rho_tl_rn  %||% 0.0,
        0.0
      )
    }
  }
  mat
}


#' Accumulate a cold-chain state snapshot into the rho sample buffer
#'
#' During warmup, C++ saves no thinned samples, so we extract scalar
#' parameters from the chain state after each batch.  The buffer is
#' capped at 500 rows (rolling window).
#' @keywords internal
.AccumulateRhoSnapshot <- function(buf, state, hasNeo, paramNames) {
  row <- numeric(length(paramNames))
  names(row) <- paramNames
  row["tree_length"] <- state$treeLength
  row["rate_log_sd"] <- state$rateLogSd
  if (hasNeo) row["rate_loss"] <- state$rateLoss
  if ("rate_neo" %in% paramNames) row["rate_neo"] <- state$rateNeo
  buf <- if (is.null(buf)) {
    matrix(row, nrow = 1, dimnames = list(NULL, paramNames))
  } else {
    rbind(buf, row)
  }
  if (nrow(buf) > 500L) buf <- buf[(nrow(buf) - 499L):nrow(buf), , drop = FALSE]
  buf
}


#' Estimate posterior correlations for 2D joint proposals from recent samples
#'
#' A pair the samples cannot estimate keeps its value in `prior`, the rhos in
#' force, so a short buffer never resets an adapted correlation to zero.
#' @keywords internal
.EstimateJointRhos <- function(samples, hasNeo, prior = NULL) {
  rhos <- list(rho_tl_rls = 0.0, rho_tl_rl = 0.0, rho_tl_rn = 0.0)
  rhos[names(prior)] <- prior
  if (is.null(samples) || nrow(samples) < 50) return(rhos)

  pairs <- c(rho_tl_rls = "rate_log_sd",
             if (hasNeo) c(rho_tl_rl = "rate_loss", rho_tl_rn = "rate_neo"))
  for (rhoName in names(pairs)) {
    partner <- pairs[[rhoName]]
    if (!all(c("tree_length", partner) %in% colnames(samples))) next
    tl <- samples[, "tree_length"]
    other <- samples[, partner]
    ok <- tl > 0 & other > 0
    if (sum(ok) < 30) next
    # u.123: cor() returns NaN/NA for constant input; guard before clamping
    rho <- suppressWarnings(cor(log(tl[ok]), log(other[ok])))
    if (is.finite(rho)) rhos[[rhoName]] <- max(-0.95, min(0.95, rho))
  }

  rhos
}


#' Initialize MCMC state from tree and data
#' @keywords internal
.InitState <- function(tree, mkd, model, initValues = NULL) {
  treeLength <- sum(tree$edge.length)
  relBr <- tree$edge.length / treeLength

  kPrime <- mkd$kObs
  knownIdx <- which(mkd$type == "known")
  if (length(knownIdx)) kPrime[knownIdx] <- mkd$known_k[knownIdx]

  hasNeo <- any(mkd$type == "neomorphic")

  state <- list(
    tree = tree,
    tree_length = treeLength,
    rel_br_lengths = relBr,
    rate_loss = 1.0,
    rate_log_sd = 0.5,
    kPrime = as.integer(kPrime)
  )

  # kPrime hyperparameters depend on prior choice
  if (identical(model$kPrimePrior, "beta_geometric")) {
    state$kprime_alpha <- model$kprimeAlpha
    state$kprime_beta  <- model$kprimeBeta
  } else if (!identical(model$kPrimePrior, "logseries")) {
    # Hierarchical geometric: shared p
    state$p <- 0.5
  }

  # Partition rate scalar for neomorphic characters
  if (hasNeo) {
    state$rate_neo <- 1.0
  }

  # M-052: beta_scale for Q-matrix heterogeneity
  if (isTRUE(model$qHeterogeneity)) {
    state$beta_scale <- 1.0
  }

  if (length(model$extensions)) {
    state$ext_params <- .ExtensionInit(model)
    state$ext_ints <- .ExtensionInitInts(model)
  }

  if (length(initValues)) {
    state <- .ApplyInitValues(state, initValues, mkd, model)
    tree$edge.length <- state$rel_br_lengths * state$tree_length
    state$tree <- tree
  }

  # Tree is already preorder (reordered at init); use internal fast-path
  state$log_lik <- .MkpLogLikelihood(
    tree, mkd,
    kPrime = state$kPrime,
    rate_loss = state$rate_loss,
    rate_log_sd = state$rate_log_sd,
    nCat = model$nCat,
    coding = model$coding,
    rate_neo = state$rate_neo %||% 1.0,
    relabel = model$relabel,
    model = model,
    p = state$p %||% 0.5,
    kprimeAlpha = state$kprime_alpha %||% 1,
    kprimeBeta = state$kprime_beta %||% 1
  )
  state$log_prior <- LogPrior(state, model, mkd)
  state$log_post <- state$log_lik + state$log_prior

  state
}



# Starting values chosen by the user (`RunMkPrime(initValues)`), checked
# against the data so that a typo or a parameter the model lacks is an error
# rather than a silently ignored setting.
.ApplyInitValues <- function(state, initValues, mkd, model) {
  if (!is.list(initValues) || is.null(names(initValues)) ||
      any(!nzchar(names(initValues)))) {
    cli::cli_abort("{.arg initValues} must be a named list.")
  }
  known <- c("tree_length", "rel_br_lengths", "rate_loss", "rate_log_sd",
             "rate_neo", "kPrime")
  bad <- setdiff(names(initValues), known)
  if (length(bad)) {
    cli::cli_abort(c(
      "Unknown {.arg initValues} entr{?y/ies}: {.val {bad}}.",
      "i" = "Recognised: {.val {known}}."
    ))
  }
  if (!is.null(initValues$rate_neo) && is.null(state$rate_neo)) {
    cli::cli_abort(
      "{.code rate_neo} is not a parameter here: no character is neomorphic."
    )
  }
  positive <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  # No move can leave rate_log_sd = 0: they are multiplicative, or slice on
  # log(rate_log_sd).
  for (key in c("tree_length", "rate_loss", "rate_neo", "rate_log_sd")) {
    if (!is.null(initValues[[key]]) && !positive(initValues[[key]])) {
      cli::cli_abort("{.code initValues${key}} must be a positive number.")
    }
  }
  rel <- initValues$rel_br_lengths
  if (!is.null(rel)) {
    .CheckRelBrLengths(rel, length(state$rel_br_lengths))
    initValues$rel_br_lengths <- rel / sum(rel)
  }
  kp <- initValues$kPrime
  if (!is.null(kp)) {
    if (identical(model$likelihoodMode, "marginal_k")) {
      cli::cli_abort(c(
        "{.code initValues$kPrime} cannot be set under \\
         {.code likelihoodMode = \"marginal_k\"}, which sums k' out."
      ))
    }
    K <- as.integer(model$kprimeTruncK %||% 200L)
    kp <- suppressWarnings(as.integer(kp))
    minK <- ifelse(mkd$type == "neomorphic", 2L, mkd$kObs)
    maxK <- ifelse(mkd$type == "transformational", K, minK)
    isKnown <- mkd$type == "known"
    minK[isKnown] <- maxK[isKnown] <- mkd$known_k[isKnown]
    if (length(kp) != mkd$nChar || anyNA(kp) || any(kp < minK | kp > maxK)) {
      cli::cli_abort(c(
        "{.code initValues$kPrime} must give a valid k' for each of the \\
         {mkd$nChar} characters.",
        "i" = "Transformational: kObs <= k' <= {K}; neomorphic: 2; known: \\
               their k."
      ))
    }
    initValues$kPrime <- kp
  }
  for (key in names(initValues)) state[[key]] <- initValues[[key]]
  # Return:
  state
}

# rate_neo splits the rate between neomorphic and other characters, so it
# can move the likelihood only when the data hold both (issue #241).
.RateNeoLive <- function(mkd) {
  isNeo <- mkd$type == "neomorphic"
  # Return:
  any(isNeo) && !all(isNeo)
}

#' Build move schedule
#' @keywords internal
.BuildMoves <- function(nEdge, nTrans, hasNeo, mcmc,
                        fixTopology = FALSE,
                        kPrimePrior = "geometric",
                        qHeterogeneity = FALSE,
                        joint2d = TRUE,
                        likelihoodMode = "sampled_k",
                        rateNeoLive = hasNeo) {
  moves <- list(
    list(name = "tree_length", type = "scale", target = "tree_length",
         weight = 1, dim = 1L),
    list(name = "branch_lengths", type = "beta_simplex",
         target = "rel_br_lengths", weight = max(1, nEdge / 3), dim = 1L)
  )

  if (!fixTopology && nEdge >= 5L) {
    moves <- c(moves, list(
      list(name = "nni", type = "nni", target = NULL,
           weight = max(1, nEdge / 2), dim = 1L),
      list(name = "spr", type = "spr", target = NULL,
           weight = max(1, nEdge / 4), dim = 1L)
    ))
    # Gibbs topology moves (M-090).
    # Per-invocation cost is O(nEdge * depth * nChar) because Gibbs evaluates
    # all candidate regraft/swap positions.  M-113 showed this outweighs the
    # mixing gain on trees with > ~20 tips, so cap the initial weight (M-115).
    # The adaptive scheduler refines from here during warmup.
    #
    # Under marginal_k, gibbs_subtree_swap scores and commits its candidates
    # with the fixed-kPrime partial-CL likelihood, which is not the marginal
    # target, so it cannot run. gibbs_spr is target-correct there: it commits
    # the marginal likelihood through a full MH step, and its fixed-kPrime
    # candidate scores only shape the proposal, with a matching Hastings term.
    # It stays off until an invariance test backs re-enabling it.
    marginalK <- identical(likelihoodMode, "marginal_k")
    if (marginalK) {
      droppedByMargK <- c(
        if (isTRUE(mcmc$gibbsSpr))            "gibbs_spr",
        if (isTRUE(mcmc$gibbsSubtreeSwap))    "gibbs_subtree_swap"
      )
      if (length(droppedByMargK) > 0L) {
        .Inform(
          "{length(droppedByMargK)} requested move{?s} not used under \\
           {.code likelihoodMode = \"marginal_k\"}: {.val {droppedByMargK}}."
        )
      }
    }
    gibbsCap <- 10L
    if (isTRUE(mcmc$gibbsSpr) && !marginalK) {
      moves <- c(moves, list(
        list(name = "gibbs_spr", type = "gibbs_spr", target = NULL,
             weight = max(1L, min(nEdge / 4, gibbsCap)), dim = 1L)
      ))
    }
    if (isTRUE(mcmc$gibbsSubtreeSwap) && !marginalK) {
      moves <- c(moves, list(
        list(name = "gibbs_subtree_swap", type = "gibbs_subtree_swap",
             target = NULL,
             weight = max(1L, min(nEdge / 6, gibbsCap)), dim = 1L)
      ))
    }
    # Weighted moves (M-090). Valid under marginal_k: each selects candidates via
    # the marginal evaluator with a full MH accept, and scratch evals
    # (fillCharLLCache=false) keep their multi-config evals cache-coherent.
    # weighted_branch_scale (case 12) evaluates B branch-fraction bins per
    # candidate; weighted_spr/weighted_subtree_swap evaluate a self +
    # candidate-topology grid. All recompute each config's marginal LL cold and
    # leave the charLLCache invalidated for the next mh_logit_p.
    if (isTRUE(mcmc$weightedBranchScale)) {
      moves <- c(moves, list(
        list(name = "weighted_branch_lengths", type = "weighted_branch_scale",
             target = "rel_br_lengths", weight = max(1, nEdge / 6), dim = 1L)
      ))
    }
    if (isTRUE(mcmc$weightedSpr)) {
      moves <- c(moves, list(
        list(name = "weighted_spr", type = "weighted_spr", target = NULL,
             weight = max(1, nEdge / 8), dim = 1L)
      ))
    }
    if (isTRUE(mcmc$weightedSubtreeSwap)) {
      moves <- c(moves, list(
        list(name = "weighted_subtree_swap", type = "weighted_subtree_swap",
             target = NULL, weight = max(1, nEdge / 8), dim = 1L)
      ))
    }
    # TBR topology move (M-053)
    if (isTRUE(mcmc$tbr)) {
      moves <- c(moves, list(
        list(name = "tbr", type = "tbr", target = NULL,
             weight = max(1, nEdge / 4), dim = 1L)
      ))
    }
    # Parsimony-guided SPR (M-119)
    if (isTRUE(mcmc$pSpr)) {
      moves <- c(moves, list(
        list(name = "pspr", type = "pspr", target = NULL,
             weight = max(1, nEdge / 4), dim = 1L)
      ))
    }
    # Block Gibbs branch-length sweep (M-054 reframed). FREEZE-003: re-enabled
    # under marginal_k via the same scratch-eval fix — block_gibbs_branch_sweep_impl
    # now evaluates each bin/proposal config with fillCharLLCache=false, so the
    # in-place accepted-pair chaining (currentLL) accumulates coherent marginal LLs.
    if (isTRUE(mcmc$blockGibbsBranch)) {
      moves <- c(moves, list(
        list(name = "block_gibbs_branch", type = "block_gibbs_branch",
             target = "rel_br_lengths",
             weight = max(1L, min(nEdge / 4, gibbsCap)),
             dim = as.integer(nEdge))
      ))
    }
  }

  # Block Dirichlet simplex branch-length move (M-125)
  if (isTRUE(mcmc$dirichletBranch) && nEdge >= 4L) {
    # M-127: K=5 empirically optimal (K sweep: 22x baseline at K=5 vs 2x at K=10)
    nCatsDirichlet <- as.integer(mcmc$dirichletK %||% min(nEdge, 5L))
    moves <- c(moves, list(
      list(name = "dirichlet_branch", type = "dirichlet_simplex",
           target = "rel_br_lengths",
           weight = max(1L, nEdge %/% 4L),
           dim = nCatsDirichlet,
           nCats = nCatsDirichlet)
    ))
  }

  # M-127: localized Dirichlet -- connected edges for compact partial eval
  if (isTRUE(mcmc$localDirichlet) && nEdge >= 4L) {
    nCatsLocal <- as.integer(mcmc$localDirichletK %||% min(nEdge, 6L))
    moves <- c(moves, list(
      list(name = "local_dirichlet", type = "local_dirichlet_simplex",
           target = "rel_br_lengths",
           weight = max(1L, nEdge %/% 4L),
           dim = nCatsLocal,
           nCats = nCatsLocal)
    ))
  }

  marginalK <- identical(likelihoodMode, "marginal_k")

  if (nTrans > 0) {
    # Under marginal-k mode, the per-character k'_i state is no longer
    # sampled: cpp_log_likelihood_marginal sums over u analytically. The
    # int_walk / Gibbs sweep / block shift moves on kPrime are no-ops
    # against the marginal evaluator and would only burn cycles. Drop
    # them from the schedule entirely (rather than zero-weighting, which
    # the adaptive scheduler can re-up). Redistribute weight onto
    # mh_logit_p since p now dominates the chain's exploration of
    # u_max(p). Plan §4 in dev/notes/2026-05-28-marginal-k-plan.md.
    if (marginalK) {
      # Geometric arm under marginal-k: p has a Beta hyperprior; the latent
      # per-character u_i are integrated out, so the legacy conjugate Gibbs draw
      # (case 9) is unavailable. The random-walk mh_logit_p (case 30) mixes p
      # POORLY in the production regime (narrow, near the p->1 boundary): the
      # T-OVL overlap measured marginal p-ESS ~60 vs sampled_k's conjugate-Gibbs
      # ~2000 at EQUAL tree-ESS -- a p-KERNEL gap, not tree coupling.
      #
      # gibbs_p_marginal (case 35) is the marginal analogue of that conjugate
      # Gibbs (data-augmentation Metropolis-within-Gibbs; proof
      # dev/red-team/proofs/marginal-k-gibbs-p.md, math-prover verified). It is
      # OPT-IN (gibbsPMarginal, default FALSE) because it forces a cold (full
      # pruning) eval per accept -> a real ESS/second cost at the >=100-tip scale
      # until the deferred p-independent full-support cache removes it. When
      # ENABLED it is the PRIMARY p-move (it is what lifts p-mixing toward the
      # sampled_k ceiling); mh_logit_p is retained at low weight for small-p-tail
      # irreducibility. Pinned (alwaysAcceptTypes) so the softmax scheduler does
      # not distort a near-always-accept move.
      #
      # Case 35 is not tempered: it no-ops at beta != 1, so on a heated ladder
      # its pinned weight would be spent on no-ops in every heated chain.
      gibbsP <- isTRUE(mcmc$gibbsPMarginal)
      if (gibbsP && (mcmc$nChains %||% 1L) > 1L) {
        .Inform(
          "{.arg gibbsPMarginal} ignored with {.arg nChains} > 1: \\
           {.code gibbs_p_marginal} is not tempered, so {.code mh_logit_p} \\
           samples {.code p} on every chain instead."
        )
        gibbsP <- FALSE
      }
      if (gibbsP) {
        kPrimeMoves <- list(
          list(name = "gibbs_p_marginal", type = "gibbs_p_marginal", target = "p",
               weight = max(1, nTrans * 2L + 2L), dim = 1L),
          list(name = "mh_logit_p", type = "logit_scale_p", target = "p",
               weight = 3L, dim = 1L)
        )
      } else {
        kPrimeMoves <- list(
          list(name = "mh_logit_p", type = "logit_scale_p", target = "p",
               weight = max(1, nTrans * 2L + 2L), dim = 1L)
        )
      }
      moves <- c(moves, kPrimeMoves)
    } else {
    kPrimeMoves <- list(
      # Univariate integer walk (reduced weight -- Gibbs sweep does heavy lifting)
      list(name = "kPrime", type = "int_walk", target = "kPrime",
           weight = max(1, nTrans), dim = 1L),
      # Gibbs kPrime sweep: sample all k'_i from full conditionals
      list(name = "gibbs_kPrime", type = "gibbs_kprime_sweep",
           target = "kPrime", weight = max(1, nTrans), dim = as.integer(nTrans)),
      # Block kPrime shift: shift all trans chars by same delta
      list(name = "block_kPrime", type = "block_kprime_shift",
           target = "kPrime", weight = 2, dim = 1L)
    )
    if (identical(kPrimePrior, "beta_geometric")) {
      # (s, r) reparameterised slice samplers for the BG (α, β) hyperparams.
      #   s = log(α + β)               -- concentration / "size"
      #   r = log(α / β) = logit(α/(α+β)) -- shape
      # The α-axis / β-axis univariate moves (slice and Bactrian, both
      # removed) could not traverse the (log α, log β) ridge of the BG
      # posterior; (s, r) decorrelates it across the parameter space.
      kPrimeMoves <- c(kPrimeMoves, list(
        list(name = "slice_kprime_s", type = "slice_kprime_hyper",
             target = "kprime_s", weight = 2, dim = 1L,
             sliceParamIdx = 0L),
        list(name = "slice_kprime_r", type = "slice_kprime_hyper",
             target = "kprime_r", weight = 2, dim = 1L,
             sliceParamIdx = 1L)
      ))
    } else if (identical(kPrimePrior, "empirical_geometric")) {
      # Convolution prior breaks p's Beta conjugacy.  A Bactrian
      # multiplicative MH on p in (0,1) is unusable here: under the
      # empirical_geometric prior the posterior on p concentrates near 1,
      # so any positive perturbation pushes p above 1 and is rejected; the
      # adaptive scheduler then crushes the move to its weight floor and p
      # stays stuck.  Instead, propose on the unbounded logit scale (case 30,
      # `mh_logit_p`); the Jacobian appears as the Hastings ratio.  Give it
      # a higher weight than the retired multiplicative scale_p move, so
      # that even if it mixes less efficiently than gibbs_kPrime it still
      # moves p.
      kPrimeMoves <- c(kPrimeMoves, list(
        list(name = "mh_logit_p", type = "logit_scale_p", target = "p",
             weight = 3, dim = 1L)
      ))
    } else if (!identical(kPrimePrior, "logseries")) {
      # Plain geometric. The prior is truncated at K (MARGINAL-K-TRUNC-001) so
      # its p-normaliser Z(p) makes the p full-conditional non-Beta: the legacy
      # conjugate Gibbs draw (gibbs_p) is no longer valid. Sample p on the
      # unbounded logit scale (case 30, mh_logit_p) instead — the same vehicle
      # the marginal_k and empirical_geometric arms use for the same
      # conjugacy-breaking reason. Weight 3 mirrors the empirical_geometric
      # sibling (k' still moves via the Gibbs sweep above; the scheduler adapts
      # this weight during warmup).
      kPrimeMoves <- c(kPrimeMoves, list(
        list(name = "mh_logit_p", type = "logit_scale_p", target = "p",
             weight = 3, dim = 1L)
      ))
    }
    moves <- c(moves, kPrimeMoves)
    }  # end !marginalK
  }

  if (hasNeo) {
    moves <- c(moves, list(
      list(name = "rate_loss", type = "scale", target = "rate_loss",
           weight = 1.5, dim = 1L)
    ))
  }
  if (rateNeoLive) {
    moves <- c(moves, list(
      list(name = "rate_neo", type = "scale", target = "rate_neo",
           weight = 1, dim = 1L)
    ))
  }

  moves <- c(moves, list(
    list(name = "rate_log_sd", type = "scale", target = "rate_log_sd",
         weight = 1.5, dim = 1L)
  ))

  # M-052: beta_scale for Q-matrix heterogeneity
  if (isTRUE(qHeterogeneity)) {
    moves <- c(moves, list(
      list(name = "beta_scale", type = "scale", target = "beta_scale",
           weight = 1, dim = 1L)
    ))
  }

  # --- Slice sampling moves for scalar parameters ---
  # paramIdx: 0=treeLength, 1=rateLoss, 2=rateLogSd, 3=rateNeo, 4=betaScale
  if (hasNeo) {
    moves <- c(moves, list(
      list(name = "slice_rate_loss", type = "slice", target = "rate_loss",
           weight = 1.5, dim = 1L, sliceParamIdx = .ScalarParamIndex("rate_loss"))
    ))
  }
  if (rateNeoLive) {
    moves <- c(moves, list(
      list(name = "slice_rate_neo", type = "slice", target = "rate_neo",
           weight = 1, dim = 1L, sliceParamIdx = .ScalarParamIndex("rate_neo"))
    ))
  }
  moves <- c(moves, list(
    list(name = "slice_rate_log_sd", type = "slice", target = "rate_log_sd",
         weight = 1.5, dim = 1L, sliceParamIdx = .ScalarParamIndex("rate_log_sd"))
  ))
  if (isTRUE(qHeterogeneity)) {
    moves <- c(moves, list(
      list(name = "slice_beta_scale", type = "slice", target = "beta_scale",
           weight = 1, dim = 1L, sliceParamIdx = .ScalarParamIndex("beta_scale"))
    ))
  }

  # --- M-120: 2D joint Bactrian proposals ---
  if (isTRUE(joint2d)) {
    moves <- c(moves, list(
      list(name = "joint_tl_rls", type = "joint_2d",
           target = "tree_length", weight = 1, dim = 2L)
    ))
    if (hasNeo) {
      moves <- c(moves, list(
        list(name = "joint_tl_rl", type = "joint_2d",
             target = "tree_length", weight = 1, dim = 2L)
      ))
    }
    if (rateNeoLive) {
      # Issue-1 partition-rate ridge: rate_neo now couples to tree_length
      # via the joint-weighted-mean constraint. See
      # dev/notes/2026-05-27-rate-neo-ridge-and-joint-moves.md Item A1.
      moves <- c(moves, list(
        list(name = "joint_tl_rn", type = "joint_2d",
             target = "tree_length", weight = 1, dim = 2L)
      ))
    }
  }

  .ApplyScalarFloor(moves)
}


# Scalar model-parameter moves (dim 1, non-topology) that must not be starved:
# at build time when kPrime and branch_lengths dominate the weight budget, and
# during warmup when the softmax scheduler's log(dim) term favours block moves.
# Joint 2D moves share the floor, so they stay comparable to the scalar moves
# they complement.
.kScalarFloorTypes <- c("scale", "int_walk", "gibbs_p", "scale_p",
                        "logit_scale_p", "slice", "beta_simplex",
                        "gibbs_p_marginal", "scale_class_rate_log_sd",
                        "scale_hyper_tau", "scale_param")

# Names of the moves `.kScalarFloorTypes` covers.
.ScalarFloorMoves <- function(moves) {
  moveNames <- vapply(moves, `[[`, character(1), "name")
  moveTypes <- vapply(moves, function(m) m$type %||% m$name, character(1))
  moveDim <- vapply(moves, function(m) as.integer(m$dim %||% 1L), integer(1))
  moveNames[(moveDim == 1L & moveTypes %in% .kScalarFloorTypes) |
              moveTypes == "joint_2d"]
}

# Raise each scalar move to at least 2% of the schedule's pre-floor total.
.ApplyScalarFloor <- function(moves) {
  floorVal <- 0.02 * sum(vapply(moves, `[[`, numeric(1), "weight"))
  floored <- vapply(moves, `[[`, character(1), "name") %in%
    .ScalarFloorMoves(moves)
  for (i in which(floored)) {
    moves[[i]]$weight <- max(moves[[i]]$weight, floorVal)
  }
  moves
}


# --- Move type integer codes (must match src/mcmc.cpp) ---
# 0=scale_tl, 1=scale_rl, 2=scale_rls, 3=scale_rn,
# 4=beta_simplex, 5=nni, 6=spr, 7=int_walk, 8=scale_p (legacy),
# 9=gibbs_p, 10=gibbs_spr, 11=gibbs_subtree_swap,
# 12=weighted_br_scale, 13=weighted_spr, 14=weighted_subtree_swap,
# 15=block_gibbs_branch, 16=beta_scale (M-052), 17=tbr (M-053),
# 25=gibbs_kprime_sweep, 26=block_kprime_shift,
# 29=slice_kprime_hyper (paramCode 0=s, 1=r — reparameterised BG hyperparams),
# 27 and 28 (axis-aligned BG Bactrians) retired alongside the (s, r) move,
# 30=mh_logit_p (logit-scale MH on p, for empirical_geometric),
# 31=scale_class_rate_log_sd (per-class shape; charIdx carries 1-based classIdx;
#    acts on z_c when the half-normal hyperprior on σ_c is active, else on σ_c),
# 32=dirichlet_simplex_class_w (Dirichlet simplex on class_w),
# 33=joint_tl_rn (tree_length × rate_neo 2D Bactrian; partition-rate ridge),
# 34=scale_hyper_tau (Bactrian scale on the population scale τ of the
#    half-normal hyperprior σ_c = τ · z_c)
# 35=gibbs_p_marginal (data-augmentation Metropolis-within-Gibbs p-update for
#    the marginal_k geometric arm; dev/red-team/proofs/marginal-k-gibbs-p.md)
# Scalars that moves address by index: the slice sampler and the generic
# Bactrian scale move (code 40). Mirrors `kScalarParams` in src/mcmc.cpp,
# whose order is the index; append, never reorder.
.kScalarParams <- c("tree_length", "rate_loss", "rate_log_sd", "rate_neo",
                    "beta_scale")

# 0-based registry index of scalar `name`, as the C++ engine expects.
.ScalarParamIndex <- function(name) {
  idx <- match(name, .kScalarParams)
  if (is.na(idx)) {
    cli::cli_abort("{.val {name}} is not a registered scalar parameter.")
  }
  # Return:
  idx - 1L
}

# A Bactrian scale move on any registered scalar, dispatched by code 40 rather
# than a dedicated move type.
.ScaleParamMove <- function(param, weight = 1,
                            index = .ScalarParamIndex(param)) {
  list(name = paste0("scale_param_", param), type = "scale_param",
       target = param, weight = weight, dim = 1L, code = 40L,
       sliceParamIdx = as.integer(index))
}

.kMoveTypes <- c(
  tree_length = 0L, rate_loss = 1L, rate_log_sd = 2L,
  rate_neo = 3L, branch_lengths = 4L,
  nni = 5L, spr = 6L, kPrime = 7L, p = 9L,
  mh_logit_p = 30L,
  gibbs_spr = 10L, gibbs_subtree_swap = 11L,
  weighted_branch_lengths = 12L,
  weighted_spr = 13L,
  weighted_subtree_swap = 14L,
  block_gibbs_branch = 15L,
  beta_scale = 16L,
  tbr = 17L,
  slice_rate_loss = 19L,
  slice_rate_neo = 19L,
  slice_rate_log_sd = 19L,
  slice_tree_length = 19L,
  slice_beta_scale = 19L,
  pspr = 20L,
  joint_tl_rls = 21L,
  joint_tl_rl = 22L,
  joint_tl_rn = 33L,
  dirichlet_branch = 23L,
  local_dirichlet = 24L,
  gibbs_kPrime = 25L,
  block_kPrime = 26L,
  slice_kprime_s = 29L,
  slice_kprime_r = 29L,
  scale_class_rate_log_sd = 31L,
  dirichlet_simplex_class_w = 32L,
  scale_hyper_tau = 34L,
  gibbs_p_marginal = 35L
)

# For per-class moves (e.g. scale_class_rate_log_sd_1) the unique name is not
# in .kMoveTypes; fall back to the move's type, which is registered.
.MoveTypeCode <- function(move) {
  if (!is.null(move$code)) return(as.integer(move$code))
  key <- if (move$name %in% names(.kMoveTypes)) move$name else
    move$type %||% move$name
  .kMoveTypes[[key]]
}

# The single whitelist `MkPrimeMCMC()` validates user `moveWeights` against.
# Derived from `.kMoveTypes` rather than restated, so the two surfaces cannot
# drift: a move that is registered is settable, and nothing else is.
.ValidMoveNames <- function() names(.kMoveTypes)

# MkPrimeMCMC() cannot know the names of extension moves, so pinned names are
# checked again once the model's moves are built.
.CheckPinNames <- function(moveWeights, moves) {
  built <- vapply(moves, `[[`, character(1), "name")
  nms <- names(moveWeights)
  bad <- nms[!(nms %in% c(built, .ValidMoveNames()) | .IsPerClassName(nms))]
  if (length(bad)) {
    cli::cli_abort(
      "{.arg moveWeights} contains unknown move name{?s}: {.val {bad}}."
    )
  }
}

.IsPerClassName <- function(nms) {
  grepl("_[0-9]+$", nms) & sub("_[0-9]+$", "", nms) %in% .kPerClassMoveTypes
}

# Move types that `.BuildMovesPartitioned()` instantiates once per partition
# class, as "<type>_<classIdx>". The registry holds the type; `MkPrimeMCMC()`
# accepts both it and its instances.
.kPerClassMoveTypes <- "scale_class_rate_log_sd"

#' Initialize the C++ MCMC data structure (call once before loop)
#' @keywords internal
.InitMcmcData <- function(mkd, model) {
  .RequireMarginalKSupported(model, mkd)
  model <- .ResolvePriorDefaults(model)
  # Replace NA with -1 in tip states for C++
  parts <- lapply(mkd$partitions, function(p) {
    ts <- p$tip_states
    ts[is.na(ts)] <- -1L
    storage.mode(ts) <- "integer"
    p$tip_states <- ts
    # Ensure k is integer (NA_integer_ for non-known)
    if (is.na(p$k)) p$k <- 0L
    p
  })
  isEmpGeom <- identical(model$kPrimePrior, "empirical_geometric")
  emp <- model$empiricalNObs
  empLogBody <- numeric(0)
  empTailStartK <- 0L
  empTailDecay <- 0.0
  empLogTailStartP <- -Inf
  if (isEmpGeom) {
    body <- as.numeric(emp$body)
    empLogBody <- ifelse(body > 0, log(body), -Inf)
    empTailStartK <- as.integer(emp$tail_start_k)
    empTailDecay <- as.numeric(emp$tail_decay)
    empLogTailStartP <- if (emp$tail_start_p > 0) log(emp$tail_start_p) else -Inf
  }
  dp <- prepare_mcmc_data(
    parts, as.integer(mkd$kObs), mkd$type,
    any(mkd$type == "neomorphic"),
    model$nCat, model$coding, model$relabel,
    model$treeLengthShape, model$treeLengthRate,
    model$rateLossMeanlog, model$rateLossSdlog,
    model$rateLogSdShape, model$rateLogSdRate,
    model$rateNeoMeanlog, model$rateNeoSdlog,
    model$kprimeHyperA, model$kprimeHyperB,
    identical(model$kPrimePrior, "logseries"),
    model$kprimeLogseriesC,
    identical(model$kPrimePrior, "beta_geometric"),
    isTRUE(model$qHeterogeneity),
    model$nBetaCat %||% 4L,
    model$betaScaleShape %||% 1.0,
    model$betaScaleRate %||% 1.0,
    isEmpGeom,
    empLogBody,
    empTailStartK,
    empTailDecay,
    empLogTailStartP,
    identical(model$likelihoodMode, "marginal_k")
  )
  # Wire the truncation cap K from the model into the McmcData
  # (set_kprime_trunc_k; mirrors set_branch_bins, avoiding a prepare_mcmc_data
  # signature change). Every k' prior is truncated at K and renormalised over
  # its capped support (MARGINAL-K-TRUNC-001, #392), under both likelihood
  # modes. K MUST equal the SBC forward's K_MAX_PRIOR for calibration. Guard
  # K >= max(kObs) for a friendly message; otherwise a character has empty
  # truncated support and a -Inf prior/likelihood.
  K <- as.integer(model$kprimeTruncK %||% 200L)
  maxKObs <- max(as.integer(mkd$kObs))
  if (K < maxKObs) {
    cli::cli_abort(c(
      "{.arg kprimeTruncK} = {.val {K}} is below the largest observed
       state count max(kObs) = {.val {maxKObs}}.",
      i = "That character would have empty truncated support and a -Inf
           likelihood. Raise {.arg kprimeTruncK} to >= {maxKObs}."
    ))
  }
  set_kprime_trunc_k(dp, K)
  set_class_rate_concentration(dp, model$classRateConcentration %||% 1)
  if (length(model$extensions)) attach_extensions_cpp(dp, .ExtensionPointers(model))
  dp
}

#' Convert an R state to a C++ XPtr<McmcState>
#' @keywords internal
.InitMcmcChain <- function(state) {
  init_mcmc_state(
    state$tree$edge[, 1], state$tree$edge[, 2],
    state$rel_br_lengths, state$tree_length,
    state$rate_loss, state$rate_log_sd,
    state$rate_neo %||% 1.0, state$p %||% 0.5,
    as.integer(state$kPrime),
    state$log_lik, state$log_prior,
    state$beta_scale %||% 1.0,
    state$kprime_alpha %||% 1.0,
    state$kprime_beta %||% 1.0,
    extParams = as.numeric(state$ext_params %||% numeric(0)),
    extInts = as.integer(state$ext_ints %||% integer(0))
  )
}

#' Execute a move via C++ XPtr engine
#'
#' @return list(accept, statePtr) where statePtr is the (possibly updated) XPtr.
#' @keywords internal
.DoMove <- function(move, stateOrPtr, mkdOrData = NULL, modelOrTuning = NULL,
                    tuning = NULL, beta = 1.0,
                    transIdx = integer(0), mcmcData = NULL) {
  # Detect XPtr mode: mcmcData is provided and stateOrPtr is externalptr
  if (!is.null(mcmcData) && inherits(stateOrPtr, "externalptr")) {
    moveCode <- .MoveTypeCode(move)
    # charIdx is overloaded: the drawn character for int_walk, the parameter
    # selector for the slice samplers, and the 1-based class for
    # scale_class_rate_log_sd (as in run_mcmc_batch_cpp).
    charIdx <- if (moveCode == 7L && length(transIdx) > 0L) {
      sample(transIdx, 1L) - 1L
    } else if (moveCode == 31L) {
      as.integer(move$classIdx %||% 0L)
    } else {
      as.integer(move$sliceParamIdx %||% 0L)
    }
    # Slice samplers read scaleTuning as their initial width (do_move_impl
    # cases 19 and 29); every other move reads it as a proposal scale.
    scaleTun <- switch(move$name,
      tree_length = tuning$scale_tree_length,
      rate_loss   = tuning$scale_rate_loss,
      rate_log_sd = tuning$scale_rate_log_sd,
      rate_neo    = tuning$scale_rate_neo,
      beta_scale  = tuning$scale_beta_scale,
      dirichlet_branch = tuning$dirichlet_alpha %||% 0.1,
      local_dirichlet = tuning$local_dirichlet_alpha %||% 0.1,
      mh_logit_p  = tuning$scale_logit_p %||% 1.0,
      dirichlet_simplex_class_w = tuning$dirichlet_class_w_alpha %||% 10,
      scale_hyper_tau = tuning$scale_hyper_tau %||% 0.5,
      {
        # Per-class moves: switch on type rather than instance name
        if (!is.null(move$type) && move$type == "scale_class_rate_log_sd") {
          tuning$scale_class_rate_log_sd %||% 0.5
        } else if (moveCode %in% c(19L, 29L)) {
          .SliceWidth(move$name, tuning)
        } else {
          0.5  # default; gibbs_p ignores scaleTun (returns before using it)
        }
      }
    )
    # For dirichlet_branch / local_dirichlet, intWalkWindow carries nCats
    iww <- if (!is.null(move$nCats)) {
      as.integer(move$nCats)
    } else if (identical(move$name, "block_kPrime")) {
      .IntWalkWindow(tuning$block_kprime_window)
    } else {
      .IntWalkWindow(tuning$int_walk_window)
    }
    accepted <- do_move_cpp(
      mcmcData, stateOrPtr, moveCode, charIdx,
      scaleTun, tuning$beta_simplex, iww, beta
    )
    return(list(accept = accepted, statePtr = stateOrPtr))
  }

  # Fallback: old R interface for tests
  # stateOrPtr = R state list, mkdOrData = mkd, modelOrTuning = model
  state <- stateOrPtr
  mkd <- mkdOrData
  model <- modelOrTuning
  proposed <- state

  switch(move$type,
    scale = {
      prop <- ProposeScale(state[[move$target]],
                           tuning = tuning[[paste0("scale_", move$target)]])
      proposed[[move$target]] <- prop$value
      logHastings <- prop$logHastings
    },
    beta_simplex = {
      prop <- ProposeBetaSimplex(state$rel_br_lengths,
                                 tuning = tuning$beta_simplex)
      proposed$rel_br_lengths <- prop$value
      logHastings <- prop$logHastings
    },
    nni = {
      prop <- ProposeNni(state$tree, state$tree_length,
                         state$rel_br_lengths)
      proposed$tree <- prop$tree
      proposed$rel_br_lengths <- prop$rel_br_lengths
      logHastings <- prop$logHastings
    },
    spr = {
      prop <- ProposeSpr(state$tree, state$tree_length,
                         state$rel_br_lengths)
      proposed$tree <- prop$tree
      proposed$rel_br_lengths <- prop$rel_br_lengths
      logHastings <- prop$logHastings
    },
    int_walk = {
      transIdx <- which(mkd$type == "transformational")
      charI <- sample(transIdx, 1L)
      prop <- ProposeBoundedIntWalk(
        state$kPrime[charI],
        lower = mkd$kObs[charI],
        window = .IntWalkWindow(tuning$int_walk_window)
      )
      proposed$kPrime[charI] <- prop$value
      logHastings <- prop$logHastings
    },
    gibbs_p = {
      # Refused, as by the C++ engine: under the truncated geometric prior
      # p's full conditional is not Beta, so a conjugate draw is wrong.
      return(list(accept = FALSE, state = state))
    },
    scale_p = {
      # Bactrian multiplicative MH on p.
      prop <- ProposeScale(state$p, tuning = tuning$scale_p %||% 0.5)
      proposed$p <- prop$value
      logHastings <- prop$logHastings
    },
    logit_scale_p = {
      # Logit-scale MH on p -- robust near the boundary. The step is
      # symmetric, as is the C++ path's Bactrian perturbation, so the
      # Hastings ratio reduces to the Jacobian alone.
      prop <- .ProposeLogitScale(state$p,
                                 tuning = tuning$scale_logit_p %||% 1.0)
      proposed$p <- prop$value
      logHastings <- prop$logHastings
    }
  )

  if (!is.finite(logHastings)) {
    return(list(accept = FALSE, state = state))
  }

  proposed$log_prior <- LogPrior(proposed, model, mkd)
  if (!is.finite(proposed$log_prior)) {
    return(list(accept = FALSE, state = state))
  }

  tmpTree <- proposed$tree
  tmpTree$edge.length <- proposed$tree_length * proposed$rel_br_lengths
  proposed$log_lik <- .MkpLogLikelihood(
    tmpTree, mkd,
    kPrime = proposed$kPrime,
    rate_loss = proposed$rate_loss,
    rate_log_sd = proposed$rate_log_sd,
    nCat = model$nCat,
    coding = model$coding,
    rate_neo = proposed$rate_neo %||% 1.0,
    relabel = model$relabel,
    model = model,
    p = proposed$p %||% 0.5,
    kprimeAlpha = proposed$kprime_alpha %||% 1,
    kprimeBeta = proposed$kprime_beta %||% 1
  )
  proposed$log_post <- proposed$log_lik + proposed$log_prior

  logAlpha <- beta * (proposed$log_lik - state$log_lik) +
              (proposed$log_prior - state$log_prior) +
              logHastings

  if (is.finite(logAlpha) && log(runif(1)) < logAlpha) {
    list(accept = TRUE, state = proposed)
  } else {
    list(accept = FALSE, state = state)
  }
}
#' Adapt temperature ladder based on swap acceptance rates
#'
#' Reshape the geometric PT ladder so adjacent swaps target `target`
#' acceptance. The hot-end clamp is **0.5** rather than the more permissive
#' 0.95 used pre-PT-RT-001: on sharp likelihoods (e.g. Mk on dense
#' morphological matrices) the swap-rate target is trivially met by a
#' ladder that's so narrow the hot chain is essentially the cold chain,
#' yielding ostensibly "good" swap acceptance but zero between-mode
#' mixing. A 0.5 ceiling guarantees the hot chain operates at a meaningful
#' temperature delta from cold.
#'
#' Returns the new betas vector. When the clamp is binding (heat at the
#' upper limit AND swap rates below `target / 2`), an attribute
#' `ladder_warning` is set so the caller can surface a recommendation to
#' add more PT chains.
#'
#' @keywords internal
.AdaptTemperatures <- function(betas, swapAccept, swapPropose,
                               target = 0.25,
                               heatMax = 0.5,
                               heatMin = 0.01) {
  nChains <- length(betas)
  if (nChains < 2L) return(betas)

  totalPropose <- sum(swapPropose)
  if (totalPropose < 20L) return(betas)

  overallRate <- sum(swapAccept) / totalPropose

  heat <- betas[nChains]
  adj <- exp(0.5 * (overallRate - target))
  heatRaw <- heat^adj

  # Clamp first, then check whether the clamp is binding *and* swap rates
  # are below half-target. That combination indicates the temperature delta
  # is genuinely too coarse for this likelihood — adding more chains is the
  # only remedy short of widening the cold-to-hot span further.
  heatNew <- max(heatMin, min(heatMax, heatRaw))
  newBetas <- .BuildTemperatureLadder(nChains, heatNew)

  clampedHigh <- heatRaw > heatMax
  if (clampedHigh && overallRate < target / 2) {
    attr(newBetas, "ladder_warning") <-
      sprintf("PT ladder pinned to heat = %.2f (hot beta = %.3f) yet swap rate is %.1f%% (target %.1f%%). The %d-chain ladder is too coarse for this likelihood; consider `nChains = %d` or higher.",
              heatMax, heatMax, 100 * overallRate, 100 * target,
              nChains, nChains + 2L)
  }

  newBetas
}


#' Index of the first `br_*` column in a sample row
#'
#' Takes the row's own column names rather than recomputing the layout, which
#' is hand-maintainable in two places and has drifted silently: a wrong offset
#' still yields a parseable tree, so nothing downstream fails (#8, #64).
#'
#' `paramNames` is authoritative where a re-derivation is not: the run path
#' builds its names with `.ParamNamesPartitioned()` and strips the `kPrime_`
#' columns under `marginal_k`.
#'
#' @param paramNames Character vector of column names for a sample row.
#' @return Integer 1-based column index of `br_1`.
#' @keywords internal
.BrColStart <- function(paramNames) {
  idx <- match("br_1", paramNames)
  if (is.na(idx)) {
    cli::cli_abort("No {.field br_1} column in the sample layout.")
  }
  idx
}


#' Parameter names for the sample matrix
#' @keywords internal
.ParamNames <- function(mkd, nEdge, kPrimePrior = "geometric",
                        qHeterogeneity = FALSE) {
  hasNeo <- any(mkd$type == "neomorphic")

  nms <- c("log_posterior", "log_likelihood", "tree_length")
  if (hasNeo) nms <- c(nms, "rate_loss")
  nms <- c(nms, "rate_log_sd")

  # kPrime hyperparameter columns depend on prior choice
  if (identical(kPrimePrior, "beta_geometric")) {
    nms <- c(nms, "kprime_alpha", "kprime_beta")
  } else if (!identical(kPrimePrior, "logseries")) {
    nms <- c(nms, "p")
  }

  if (hasNeo) {
    nms <- c(nms, "rate_neo")
  }

  # M-052: beta_scale column when Het is enabled
  if (isTRUE(qHeterogeneity)) {
    nms <- c(nms, "beta_scale")
  }

  # Diagnostic columns (always present from C++ batch)
  nms <- c(nms, "swap_cold", "topo_hash")

  transIdx <- which(mkd$type == "transformational")
  if (length(transIdx)) {
    nms <- c(nms, paste0("kPrime_", transIdx))
  }

  nms <- c(nms, paste0("br_", seq_len(nEdge)))

  nms
}


#' Extract state values to a row vector for storage
#' @param statePtr XPtr<McmcState> or R list (for backward compat)
#' @keywords internal
.StateToRow <- function(statePtr, mkd, nEdge, tipLabels = NULL,
                        kPrimePrior = "geometric",
                        qHeterogeneity = FALSE) {
  state <- get_mcmc_state(statePtr)

  hasNeo <- any(mkd$type == "neomorphic")
  rateLossVal <- if (hasNeo) state$rateLoss else numeric(0)
  rateNeoVal  <- if (hasNeo) state$rateNeo else numeric(0)

  # kPrime hyperparameter columns depend on prior choice
  kpHyperVal <- if (identical(kPrimePrior, "beta_geometric")) {
    c(state$kprimeAlpha, state$kprimeBeta)
  } else if (!identical(kPrimePrior, "logseries")) {
    state$p
  } else {
    numeric(0)
  }

  # M-052: beta_scale
  bsVal <- if (isTRUE(qHeterogeneity)) state$betaScale else numeric(0)

  transIdx <- which(mkd$type == "transformational")
  kp <- if (length(transIdx)) as.numeric(state$kPrime[transIdx]) else numeric(0)


  # Tips are numbered 1..nTip and never appear as a parent.
  topoHash <- compute_topo_hash(state$edge[, 1], state$edge[, 2],
                                min(state$edge[, 1]) - 1L)

  c(state$logPost, state$logLik, state$treeLength,
    rateLossVal, state$rateLogSd, kpHyperVal,
    rateNeoVal,
    bsVal,
    0,          # swap_cold: not applicable for R-side row extraction
    topoHash,
    kp,
    state$relBrLengths)
}



#' Reconstruct a phylo object from XPtr state
#' @keywords internal
.StateToTree <- function(statePtr, tipLabels) {
  state <- get_mcmc_state(statePtr)
  .EdgeToTree(state$edge, state$treeLength * state$relBrLengths, tipLabels)
}

#' Build a phylo object from a sampled edge matrix
#'
#' The state keeps the input tree's rooting, so `Nnode` must be read from the
#' edge matrix: a hard-coded count is wrong for one convention or the other,
#' and a wrong `Nnode` sends `TreeTools`' rerooting into an endless loop.
#' @keywords internal
.EdgeToTree <- function(edge, edgeLength, tipLabels) {
  TreeTools::Preorder(structure(
    list(edge = edge, edge.length = edgeLength,
         Nnode = nrow(edge) - length(tipLabels) + 1L,
         tip.label = tipLabels),
    class = "phylo"
  ))
}


# --- Adaptive move weight scheduler (M-092) ---

#' Resolve user-pinned weights for moves in the current pool.
#'
#' Returns a named numeric vector with entries only for moves present in
#' the pool, or NULL if no pinned weights apply.
#' @keywords internal
.ResolvePinnedWeights <- function(userMoveWeights, moveNames) {
  if (is.null(userMoveWeights)) return(NULL)
  dropped <- setdiff(names(userMoveWeights), moveNames)
  if (length(dropped) > 0L) {
    cli::cli_warn(
      "Pinned move weight{?s} ignored (not in move pool): {.val {dropped}}."
    )
  }
  keep <- intersect(names(userMoveWeights), moveNames)
  if (length(keep) == 0L) return(NULL)
  userMoveWeights[keep]
}


# Always-accepting moves (Gibbs, slice), pinned at their initial weights.
# The warmup scheduler's score (accept_rate x dim / cost) gives these
# astronomical scores because acceptance = 1.0 and cost ~ 0; this inflates
# their weight and starves bottleneck MH moves.  One Gibbs draw or slice
# sample per cycle is already optimal, so freeze them.
# Also pin BG hyperparameter slice (slice_kprime_hyper): cheap, always-accept.
# gibbs_p_marginal (case 35) is near-always-accept and cheap (cache reads +
# one rbeta + Z evals, no pruning); pin it so the score = accept x dim / cost
# formula does not inflate its weight and starve bottleneck MH moves. It can
# reject in the small-p tail, but one draw per cycle is optimal regardless.
.kAlwaysAcceptTypes <- c("gibbs_p", "slice", "gibbs_kprime_sweep",
                         "slice_kprime_hyper", "gibbs_p_marginal")

# Pinned weights for a schedule: the always-accepting moves at their current
# shares, or at `basePins` where given, overridden by the user's `userPins`
# (already resolved against the pool). Aborts when the pins leave the
# un-pinned moves no weight, which would silently freeze every parameter only
# they update.
.SchedulePins <- function(moveWeights, moveTypes, userPins, basePins = NULL) {
  autoPin <- moveWeights[moveTypes %in% .kAlwaysAcceptTypes]
  kept <- intersect(names(autoPin), names(basePins))
  autoPin[kept] <- basePins[kept]
  if (length(autoPin) == 0L && is.null(userPins)) return(NULL)
  allPins <- autoPin
  allPins[names(userPins)] <- userPins
  freeMoves <- setdiff(names(moveWeights), names(allPins))
  if (length(freeMoves) > 0L && 1 - sum(allPins) < 1e-12) {
    autoOnly <- autoPin[setdiff(names(autoPin), names(userPins))]
    maxPin <- floor((1 - sum(autoOnly)) * 1e4) / 1e4
    cli::cli_abort(c(
      "{.arg moveWeights} leaves the {length(freeMoves)} un-pinned \
       move{?s} no weight.",
      "i" = "{.val {names(autoOnly)}} {?is/are} pinned automatically at \
             {signif(sum(autoOnly), 4)} of this schedule, so pinned \
             {.arg moveWeights} must sum to less than {maxPin}; they sum \
             to {signif(sum(userPins), 4)}."
    ))
  }
  allPins
}

# Guard at the C++ boundary: run_mcmc_batch_cpp samples moves by cumulative
# weight, and a negative entry silently makes later moves unreachable.
.CheckMoveWeights <- function(weights, tolerance = 1e-6) {
  if (!all(is.finite(weights))) {
    cli::cli_abort("Internal error: move weights are not all finite.")
  }
  if (any(weights < 0)) {
    cli::cli_abort(
      "Internal error: negative move weight{?s} for {.val {names(weights)[weights < 0]}}."
    )
  }
  if (abs(sum(weights) - 1) > tolerance) {
    cli::cli_abort(
      "Internal error: move weights must sum to 1, not {sum(weights)}."
    )
  }
  invisible(weights)
}


#' Apply pinned weights and renormalize free moves.
#' @keywords internal
.NormalizeMoveWeights <- function(weights, pinnedWeights) {
  moveNames <- names(weights)
  pinnedIdx <- match(names(pinnedWeights), moveNames)
  pinnedIdx <- pinnedIdx[!is.na(pinnedIdx)]
  if (length(pinnedIdx) == 0L) return(weights / sum(weights))

  budget <- 1.0 - sum(pinnedWeights)
  freeIdx <- setdiff(seq_along(weights), pinnedIdx)
  if (length(freeIdx) == 0L || budget < 1e-12) {
    # All pinned: normalize pinned to sum to 1
    weights[pinnedIdx] <- pinnedWeights / sum(pinnedWeights)
    if (length(freeIdx) > 0L) weights[freeIdx] <- 0
    return(weights)
  }
  freeSum <- sum(weights[freeIdx])
  if (freeSum > 0) {
    weights[freeIdx] <- weights[freeIdx] / freeSum * budget
  } else {
    weights[freeIdx] <- budget / length(freeIdx)
  }
  weights[pinnedIdx] <- pinnedWeights[names(weights)[pinnedIdx]]
  weights
}


#' Adapt move weights based on per-move acceptance rates and wall-time.
#'
#' Uses softmax reweighting with temperature annealing. Pinned moves
#' are excluded from adaptation. Moves with fewer than `minProposals`
#' proposals keep their current weight.
#'
#' The score formula accounts for multi-dimensional moves via the
#' `moveDim` parameter: `score = accept_rate * dim / cost`. For
#' single-parameter moves (`dim = 1`), this reduces to the original
#' `accept_rate / cost`. Block moves (e.g. block Gibbs branch sweep)
#' set `dim = nEdge` so the scheduler values them proportionally to
#' the number of parameters they update per call.
#'
#' @param currentWeights Numeric vector (current move probabilities,
#'   sums to 1).
#' @param acceptCount Named integer vector (cold chain, cumulative).
#' @param proposeCount Named integer vector (cold chain, cumulative).
#' @param moveTimeNs Named numeric vector (cold chain, cumulative ns).
#' @param moveNames Character vector of move names.
#' @param moveDim Integer vector of per-move dimensionality (number of
#'   parameters updated per call). Default: all 1s.
#' @param pinnedWeights Named numeric vector or NULL.
#' @param warmupProgress Fraction of warmup completed (0 to 1).
#' @param tStart Starting softmax temperature (default 2.0).
#' @param tEnd Ending softmax temperature (default 0.5).
#' @param wMin Floor per free move as fraction of 1 (default 0.01).
#' @param wMinScalar Floor for scalar-target moves named in
#'   `scalarFloorMoves` (default 0.02). SBC-WARMUP-002: dim=1 scale moves
#'   on singleton scalar parameters (e.g. `tree_length`) need a higher
#'   floor than topology moves because `log(dim)` in the softmax score
#'   gives multi-parameter moves a structural advantage; without this
#'   floor an essential scalar move is annealed to `wMin` despite
#'   healthy acceptance, freezing its target parameter.
#' @param scalarFloorMoves Character vector of move names to which the
#'   `wMinScalar` floor applies. Mirrors the init-time scalar floor in
#'   `.BuildMoves`. Default empty (back-compat).
#' @param minProposals Minimum proposals before adapting (default 20).
#'
#' @return Updated weight vector (sums to 1).
#' @keywords internal
.AdaptMoveWeights <- function(currentWeights, acceptCount, proposeCount,
                               moveTimeNs, moveNames,
                               moveDim = rep(1L, length(currentWeights)),
                               pinnedWeights,
                               warmupProgress, tStart = 2.0, tEnd = 0.5,
                               wMin = 0.01, wMinScalar = 0.02,
                               scalarFloorMoves = character(0L),
                               minProposals = 20L) {
  nMoves <- length(currentWeights)
  stopifnot(length(acceptCount) == nMoves,
            length(proposeCount) == nMoves,
            length(moveTimeNs) == nMoves)

  # Identify pinned and free moves
  pinnedIdx <- integer(0)
  if (!is.null(pinnedWeights)) {
    pinnedIdx <- match(names(pinnedWeights), moveNames)
    pinnedIdx <- pinnedIdx[!is.na(pinnedIdx)]
  }
  freeIdx <- setdiff(seq_len(nMoves), pinnedIdx)
  if (length(freeIdx) == 0L) return(currentWeights)

  budget <- if (length(pinnedIdx) > 0L) {
    1.0 - sum(pinnedWeights)
  } else {
    1.0
  }
  if (budget < 1e-12) return(currentWeights)

  # Identify scoreable free moves (enough proposals)
  scoreableIdx <- freeIdx[proposeCount[freeIdx] >= minProposals]

  if (length(scoreableIdx) == 0L) return(currentWeights)

  # Compute scores: dim-adjusted acceptances per second. log-scores avoid
  # overflow when accept_rate*dim/cost_s spans many orders of magnitude.
  acceptRate <- acceptCount[scoreableIdx] / proposeCount[scoreableIdx]
  dimAdj <- pmax(moveDim[scoreableIdx], 1L)
  meanCostS <- moveTimeNs[scoreableIdx] /
    (proposeCount[scoreableIdx] * 1e9)
  meanCostS <- pmax(meanCostS, 1e-9)
  logScores <- log(pmax(acceptRate, 1e-12)) + log(dimAdj) - log(meanCostS)

  # Softmax with annealed temperature
  temp <- tStart + (tEnd - tStart) * min(1, warmupProgress)
  scaledLogScores <- logScores / temp
  # Overflow guard
  scaledLogScores <- scaledLogScores - max(scaledLogScores)
  rawWeights <- exp(scaledLogScores)

  # Allocate budget: scoreable get softmax, non-scoreable keep current
  nonScoreableIdx <- setdiff(freeIdx, scoreableIdx)
  nonScoreableShare <- sum(currentWeights[nonScoreableIdx])

  scoreableBudget <- budget - nonScoreableShare
  if (scoreableBudget < 1e-12) return(currentWeights)

  # Apply per-move floor: scoreable moves named in scalarFloorMoves get
  # `wMinScalar`, others get the global `wMin`. SBC-WARMUP-002: an
  # essential scalar-target move whose final weight drops to `wMin` cannot
  # mix its target parameter; the scoreable scalar moves get a slightly
  # higher floor to guarantee enough proposals in the sample phase.
  floorVec <- rep(wMin, length(rawWeights))
  if (length(scalarFloorMoves) > 0L) {
    scoreableNames <- moveNames[scoreableIdx]
    floorVec[scoreableNames %in% scalarFloorMoves] <-
      max(wMin, wMinScalar)
  }
  softmaxWeights <- .ProjectOntoFloors(rawWeights, floorVec, scoreableBudget)

  newWeights <- currentWeights
  newWeights[scoreableIdx] <- softmaxWeights
  # Enforce pinned values
  if (length(pinnedIdx) > 0L) {
    for (nm in names(pinnedWeights)) {
      idx <- match(nm, moveNames)
      if (!is.na(idx)) newWeights[idx] <- pinnedWeights[nm]
    }
  }
  newWeights
}


# Shares `budget` in proportion to `rawWeights`, except that no entry falls
# below its `floorVec` entry. Raising one entry to its floor shrinks the rest,
# which can push another below its own, so repeat until nothing new is floored;
# floored entries only accumulate, so this ends within length(rawWeights)
# passes. When the floors alone exceed the budget no share can honour them all,
# and each entry gets the same fraction of its floor.
.ProjectOntoFloors <- function(rawWeights, floorVec, budget) {
  floorTotal <- sum(floorVec)
  if (floorTotal >= budget) {
    return(floorVec / floorTotal * budget)
  }
  floored <- logical(length(rawWeights))
  weights <- rawWeights / sum(rawWeights) * budget
  repeat {
    newlyFloored <- !floored & weights < floorVec
    if (!any(newlyFloored)) break
    floored <- floored | newlyFloored
    weights[floored] <- floorVec[floored]
    free <- !floored
    weights[free] <- rawWeights[free] / sum(rawWeights[free]) *
      (budget - sum(floorVec[floored]))
  }
  weights
}


# --- M-171: Warmup Gibbs kPrime sweep frequency reduction ---

#' Cap gibbs_kPrime weight during warmup.
#'
#' Reduces the `gibbs_kPrime` move weight to `factor` times its pinned value,
#' redistributing the freed weight proportionally to non-pinned moves.
#' No-op if `factor >= 1`, no transformational characters, or `pinnedWeights`
#' is NULL.
#'
#' @param factor Numeric scalar in (0, 1]. Default `1/3`.
#' @keywords internal
.WarmupGibbsCap <- function(weights, pinnedWeights, gibbsKpIdx, factor = 1/3) {
  if (is.na(gibbsKpIdx) || is.null(pinnedWeights) || factor >= 1) return(weights)
  gibbsPin <- pinnedWeights[["gibbs_kPrime"]]
  if (is.null(gibbsPin)) return(weights)

  gibbsTarget <- gibbsPin * factor
  delta <- weights[[gibbsKpIdx]] - gibbsTarget
  if (delta < 1e-12) return(weights)

  # Redistribute to free (non-pinned) moves
  pinnedIdx <- match(names(pinnedWeights), names(weights))
  pinnedIdx <- pinnedIdx[!is.na(pinnedIdx)]
  freeIdx   <- setdiff(seq_along(weights), pinnedIdx)
  freeSum   <- sum(weights[freeIdx])

  weights[[gibbsKpIdx]] <- gibbsTarget
  if (length(freeIdx) > 0L && freeSum > 1e-12) {
    weights[freeIdx] <- weights[freeIdx] + delta * weights[freeIdx] / freeSum
  } else {
    # No free move can absorb the freed weight. Renormalizing yields the
    # schedule mcmc.cpp samples from anyway, so the cap still binds -- but
    # the vector printed, logged, checkpointed and returned as
    # `MkPosterior$moveWeights` stays a probability vector.
    weights <- weights / sum(weights)
  }
  weights
}

#' Restore gibbs_kPrime to its pinned weight at the Warmup->Tuning/Sample transition.
#'
#' Undoes the reduction applied by `.WarmupGibbsCap()`. Excess weight is reclaimed
#' proportionally from non-pinned moves; if the pins fill the whole budget, the
#' pinned schedule is rebuilt exactly.
#'
#' @keywords internal
.RestoreGibbsCap <- function(weights, pinnedWeights, gibbsKpIdx) {
  if (is.na(gibbsKpIdx) || is.null(pinnedWeights)) return(weights)
  gibbsPin <- pinnedWeights[["gibbs_kPrime"]]
  if (is.null(gibbsPin)) return(weights)

  delta <- gibbsPin - weights[[gibbsKpIdx]]
  if (delta < 1e-12) return(weights)

  pinnedIdx <- match(names(pinnedWeights), names(weights))
  pinnedIdx <- pinnedIdx[!is.na(pinnedIdx)]
  freeIdx   <- setdiff(seq_along(weights), pinnedIdx)
  freeSum   <- sum(weights[freeIdx])

  if (length(freeIdx) == 0L || sum(pinnedWeights) > 1 - 1e-12) {
    # The pins fill the whole budget, so the cap's renormalization moved every
    # pin; undoing only gibbs_kPrime's would leave the others displaced.
    return(.NormalizeMoveWeights(weights, pinnedWeights))
  }

  weights[[gibbsKpIdx]] <- gibbsPin
  if (freeSum > delta) {
    weights[freeIdx] <- weights[freeIdx] * (freeSum - delta) / freeSum
  } else {
    # As in .WarmupGibbsCap: the free moves cannot fund the restoration.
    weights <- weights / sum(weights)
  }
  weights
}


#' Format move weights as a compact string for display.
#'
#' Colour-coded via cli (tidyverse-style): headings white, move names
#' blue, values green/yellow/silver by weight (u.124).
#' @keywords internal
.moveCategoryMap <- c(
  nni = "Topology", spr = "Topology", tbr = "Topology", pspr = "Topology",
  gibbs_spr = "Topology", gibbs_subtree_swap = "Topology",
  weighted_spr = "Topology", weighted_subtree_swap = "Topology",

  tree_length = "Branches", branch_lengths = "Branches",
  dirichlet_branch = "Branches", local_dirichlet = "Branches",
  block_gibbs_branch = "Branches", weighted_branch_lengths = "Branches",

  slice_tree_length = "Branches",

  kPrime = "Characters", gibbs_kPrime = "Characters",
  block_kPrime = "Characters", p = "Characters",
  mh_logit_p = "Characters", gibbs_p_marginal = "Characters",
  slice_kprime_s = "Characters", slice_kprime_r = "Characters",

  rate_loss = "Rates", rate_neo = "Rates", rate_log_sd = "Rates",
  beta_scale = "Rates",
  slice_rate_loss = "Rates", slice_rate_neo = "Rates",
  slice_rate_log_sd = "Rates", slice_beta_scale = "Rates",
  joint_tl_rls = "Rates", joint_tl_rl = "Rates", joint_tl_rn = "Rates",
  scale_class_rate_log_sd = "Rates", scale_hyper_tau = "Rates",
  dirichlet_simplex_class_w = "Rates"
)

.moveCategoryOrder <- c("Topology", "Branches", "Characters", "Rates")

# Display category of each move, or `NA` for an unmapped one. Per-class
# instances (`<type>_<classIdx>`) take their type's category.
.MoveCategory <- function(moveNames) {
  perClass <- paste0("^(", paste(.kPerClassMoveTypes, collapse = "|"),
                     ")_[0-9]+$")
  unname(.moveCategoryMap[sub(perClass, "\\1", moveNames)])
}

#' Format move weights as styled, categorized lines
#'
#' Returns a character vector (one element per category line).
#' Within each category, moves are sorted from highest to lowest weight.
#' Headings white, names blue, values green (>=10%), yellow (5-10%), silver (<5%).
#' @keywords internal
.FormatMoveWeights <- function(weights, moveNames) {
  pct <- weights * 100
  cats <- .MoveCategory(moveNames)
  cats[is.na(cats)] <- "Other"

  presentCats <- intersect(.moveCategoryOrder, unique(cats))
  if (any(cats == "Other")) presentCats <- c(presentCats, "Other")

  vapply(presentCats, function(cat) {
    idx <- which(cats == cat)
    idx <- idx[order(pct[idx], decreasing = TRUE)]
    parts <- vapply(idx, function(i) {
      name <- cli::col_blue(paste0(moveNames[i], ":"))
      val  <- sprintf("%.1f%%", pct[i])
      val  <- if (pct[i] >= 10) {
        cli::col_green(val)
      } else if (pct[i] >= 5) {
        cli::col_yellow(val)
      } else {
        cli::col_silver(val)
      }
      paste0(name, val)
    }, character(1))
    paste0(cli::col_white(paste0(cat, ": ")), paste(parts, collapse = " "))
  }, character(1), USE.NAMES = FALSE)
}

#' Format move weights as plain text (for log files).
#'
#' Categorized and sorted to match the styled version.
#' @keywords internal
.FormatMoveWeightsPlain <- function(weights, moveNames) {
  pct <- weights * 100
  cats <- .MoveCategory(moveNames)
  cats[is.na(cats)] <- "Other"

  presentCats <- intersect(.moveCategoryOrder, unique(cats))
  if (any(cats == "Other")) presentCats <- c(presentCats, "Other")

  lines <- vapply(presentCats, function(cat) {
    idx <- which(cats == cat)
    idx <- idx[order(pct[idx], decreasing = TRUE)]
    entries <- paste0(moveNames[idx], ":", sprintf("%.1f%%", pct[idx]))
    paste0(cat, ": ", paste(entries, collapse = " "))
  }, character(1), USE.NAMES = FALSE)
  paste(lines, collapse = "\n")
}

#' Print styled move weights to console (multi-line)
#' @keywords internal
.PrintMoveWeights <- function(weights, moveNames) {
  lines <- .FormatMoveWeights(weights, moveNames)
  .AlertInfo("Move weights frozen:")
  for (line in lines) .Text("
 {line}")
}


#' Write adapted move weights as a comment in the log file.
#' @keywords internal
.LogMoveWeights <- function(weights, moveNames, logFilePaths) {
  plain <- .FormatMoveWeightsPlain(weights, moveNames)
  lines <- paste0("# ", strsplit(plain, "\n", fixed = TRUE)[[1]])
  block <- paste0(paste(lines, collapse = "\n"), "\n")
  for (p in logFilePaths) {
    .AppendText(block, p)
  }
}


# Integer window handed to a k' walk. The tuner stores it continuous; a
# window below 1 would make every proposed delta 0.
.IntWalkWindow <- function(window) {
  max(1L, as.integer(round(window %||% 1)))
}


# The tuning parameter each move's acceptance rate adapts; NA for none.
.kTuningKeys <- c(
  tree_length = "scale_tree_length",
  branch_lengths = "beta_simplex",
  nni = NA_character_,
  spr = NA_character_,
  kPrime = "int_walk_window",
  p = NA_character_,       # Gibbs move: no tuning needed
  mh_logit_p = "scale_logit_p",  # MH move: tune the logit-scale step
  rate_loss = "scale_rate_loss",
  rate_log_sd = "scale_rate_log_sd",
  rate_neo = "scale_rate_neo",
  pspr = NA_character_,
  joint_tl_rls = "scale_joint_tl_rls",
  joint_tl_rl = "scale_joint_tl_rl",
  joint_tl_rn = "scale_joint_tl_rn",
  scale_class_rate_log_sd = "scale_class_rate_log_sd",
  scale_hyper_tau = "scale_hyper_tau",
  dirichlet_branch = "dirichlet_alpha",
  local_dirichlet = "local_dirichlet_alpha",
  dirichlet_simplex_class_w = "dirichlet_class_w_alpha",
  # Gibbs/weighted/block/kPrime/slice moves: no tuning to adapt
  gibbs_kPrime = NA_character_,
  block_kPrime = "block_kprime_window",
  gibbs_spr = NA_character_, gibbs_subtree_swap = NA_character_,
  weighted_branch_lengths = NA_character_,
  weighted_spr = NA_character_, weighted_subtree_swap = NA_character_,
  block_gibbs_branch = NA_character_,
  beta_scale = "scale_beta_scale",
  slice_rate_loss = NA_character_, slice_rate_neo = NA_character_,
  slice_rate_log_sd = NA_character_, slice_tree_length = NA_character_,
  slice_beta_scale = NA_character_
)


# The key under which .AdaptTuning() pools each move's counts: per-class
# instances ("<type>_<c>") share their type's rule and step size. Each
# scale_param move has a step size of its own, so pools nothing.
.TuningRuleKeys <- function(moves) {
  vapply(moves, function(m) {
    if (m$name %in% names(.kTuningKeys) || identical(m$type, "scale_param")) {
      m$name
    } else {
      m$type %||% m$name
    }
  }, character(1))
}


# Which moves' counts the warmup controllers used, and so start afresh: those
# whose pooled rule (or, for a slice move, whose own count) reached the
# 10-proposal gate. Below it, counts accumulate across batches, so a move
# proposed a few times a batch still adapts (#304).
.TuningWindowSpent <- function(proposeCount, moves) {
  moveNames <- vapply(moves, `[[`, character(1), "name")
  ruleKeys <- .TuningRuleKeys(moves)
  pooled <- vapply(ruleKeys, function(nm) sum(proposeCount[ruleKeys == nm]),
                   numeric(1))
  ifelse(moveNames %in% names(.kSliceWidthKeys), proposeCount >= 10,
         pooled >= 10)
}


#' Adapt tuning parameters based on acceptance rates
#' @keywords internal
.AdaptTuning <- function(tuning, acceptCount, proposeCount, moves) {
  targets <- c(
    tree_length = 0.35, branch_lengths = 0.23,
    nni = 0.23, spr = 0.10,
    kPrime = 0.35,
    # 0.35, not the 0.44 Gaussian 1-D optimum: these moves use a Bactrian
    # kernel, whose 1-D ESS/iteration peaks near 0.30 acceptance (see #5).
    p = 0.35, mh_logit_p = 0.35,
    rate_loss = 0.35, rate_log_sd = 0.35,
    rate_neo = 0.35,
    beta_scale = 0.35,
    pspr = 0.10,
    dirichlet_branch = 0.234,
    local_dirichlet = 0.234,
    dirichlet_simplex_class_w = 0.234,
    joint_tl_rls = 0.25, joint_tl_rl = 0.25, joint_tl_rn = 0.25,
    scale_class_rate_log_sd = 0.35, scale_hyper_tau = 0.35,
    # Gibbs/weighted/block/kPrime/slice moves: no MH tuning to adapt
    gibbs_kPrime = NA_real_, block_kPrime = 0.234,
    gibbs_spr = NA_real_, gibbs_subtree_swap = NA_real_,
    weighted_branch_lengths = NA_real_,
    weighted_spr = NA_real_, weighted_subtree_swap = NA_real_,
    block_gibbs_branch = NA_real_,
    slice_rate_loss = NA_real_, slice_rate_neo = NA_real_,
    slice_rate_log_sd = NA_real_, slice_tree_length = NA_real_,
    slice_beta_scale = NA_real_,
    slice_kprime_s = NA_real_, slice_kprime_r = NA_real_
  )

  # Checkpoints written before block_kPrime had its own window lack the key.
  tuning$block_kprime_window <- tuning$block_kprime_window %||% 1

  moveNames <- vapply(moves, `[[`, character(1), "name")
  ruleKeys <- .TuningRuleKeys(moves)

  for (nm in unique(ruleKeys)) {
    ruleMoves <- moveNames[ruleKeys == nm]
    proposed <- sum(proposeCount[ruleMoves])
    if (proposed < 10) next
    rate <- sum(acceptCount[ruleMoves]) / proposed
    target <- targets[nm]
    tk <- .kTuningKeys[nm]

    if (!is.na(tk) && !is.null(tuning[[tk]])) {
      adj <- exp(0.5 * (rate - target))
      if (nm %in% c("kPrime", "block_kPrime")) {
        # Held continuous and rounded only at use (.IntWalkWindow): adj never
        # reaches 1.5, so a window rounded here could never leave 1. The cap
        # stops a flat conditional from widening it without limit.
        tuning[[tk]] <- max(1, min(tuning[[tk]] * adj, 50))
      } else if (nm == "branch_lengths") {
        tuning[[tk]] <- tuning[[tk]] / adj
        tuning[[tk]] <- max(2, tuning[[tk]])
      } else if (nm %in% c("dirichlet_branch", "local_dirichlet",
                           "dirichlet_simplex_class_w")) {
        # Inverted: higher alpha = tighter concentration = more conservative
        tuning[[tk]] <- tuning[[tk]] / adj
        tuning[[tk]] <- max(1.0, min(tuning[[tk]], 1000))
      } else {
        # Cap as well as floor: a direction whose acceptance stays high at
        # any step size otherwise grows the step without limit, eventually
        # to a value that overflows or proposes non-finite values.
        tuning[[tk]] <- max(0.01, min(tuning[[tk]] * adj, 10))
      }
    }
  }
  # Scale moves on registered scalars (extension parameters): one step size
  # per move, kept under the move's own name.
  for (m in moves) {
    if (!identical(m$type, "scale_param")) next
    proposed <- proposeCount[m$name]
    if (is.na(proposed) || proposed < 10) next
    rate <- acceptCount[m$name] / proposed
    step <- tuning[[m$name]] %||% 0.5
    tuning[[m$name]] <- max(0.01, min(step * exp(0.5 * (rate - 0.35)), 10))
  }

  tuning
}


# The width each slice move adapts.
.kSliceWidthKeys <- c(
  slice_rate_loss    = "slice_width_rate_loss",
  slice_rate_neo     = "slice_width_rate_neo",
  slice_rate_log_sd  = "slice_width_rate_log_sd",
  slice_tree_length  = "slice_width_tree_length",
  slice_beta_scale   = "slice_width_beta_scale",
  slice_kprime_s = "slice_width_kprime_s",
  slice_kprime_r = "slice_width_kprime_r"
)


#' Adapt slice sampler widths based on stepping-out expansion counts
#'
#' Targets ~3 total expansions (left + right) per slice call. Fewer
#' expansions means the width is too wide; more means too narrow.
#'
#' @param tuning Per-chain tuning list (modified in place conceptually).
#' @param proposeCount Named integer vector of cumulative proposal counts.
#' @param sliceExpCount Named numeric vector of cumulative expansion counts.
#' @param moves List of move specifications.
#' @param target Target average expansions per slice call.
#' @return Updated tuning list.
#' @keywords internal
.AdaptSliceWidths <- function(tuning, proposeCount, sliceExpCount,
                               moves, target = 3.0) {
  for (move in moves) {
    nm <- move$name
    tk <- .kSliceWidthKeys[nm]
    if (is.na(tk) || is.null(tuning[[tk]])) next
    nProp <- proposeCount[nm]
    if (nProp < 10) next
    avgExp <- sliceExpCount[nm] / nProp
    ratio <- avgExp / target
    ratio <- max(0.25, min(ratio, 4.0))
    tuning[[tk]] <- tuning[[tk]] * ratio
    tuning[[tk]] <- max(0.05, min(tuning[[tk]], 10.0))
  }
  tuning
}


# --- Stabilisation detector ---

#' Check whether the MCMC chain has reached stationarity.
#'
#' Uses a Geweke-style z-score comparing recent and previous windows of
#' cold-chain log-posterior values. Returns `TRUE` when `|z| < zThreshold`
#' for `nStableRequired` consecutive checks.
#'
#' @param logPostHistory Numeric vector of log-posterior snapshots
#'   (one per warmup batch endpoint, chronological order).
#' @param nStableConsecutive Integer counter of consecutive stable checks
#'   so far (carried across calls).
#' @param windowSize Number of snapshots per comparison window.
#'   Default 10 (= 10 x 500 = 5000 iterations at default batch size).
#' @param zThreshold Absolute z-score threshold for declaring stability.
#'   Default 1.5.
#' @param nStableRequired Number of consecutive stable checks required.
#'   Default 3.
#'
#' @return A list with `stable` (logical) and `nStableConsecutive`
#'   (updated counter).
#' @keywords internal
.CheckStabilisation <- function(logPostHistory, nStableConsecutive,
                                 windowSize = 10L, zThreshold = 1.5,
                                 nStableRequired = 3L) {
  n <- length(logPostHistory)
  # Need at least 2 full windows

if (n < 2L * windowSize) {
    return(list(stable = FALSE, nStableConsecutive = 0L))
  }

  recent <- logPostHistory[(n - windowSize + 1L):n]
  prev   <- logPostHistory[(n - 2L * windowSize + 1L):(n - windowSize)]

  meanR <- mean(recent)
  meanP <- mean(prev)
  varR  <- var(recent)
  varP  <- var(prev)
  nR    <- length(recent)
  nP    <- length(prev)

  denom <- sqrt(varR / nR + varP / nP)
  # If both windows have zero variance, chain is flat -> stable
  if (denom < .Machine$double.eps) {
    nStableConsecutive <- nStableConsecutive + 1L
  } else {
    z <- (meanR - meanP) / denom
    if (abs(z) < zThreshold) {
      nStableConsecutive <- nStableConsecutive + 1L
    } else {
      nStableConsecutive <- 0L
    }
  }

  list(stable = nStableConsecutive >= nStableRequired,
       nStableConsecutive = nStableConsecutive)
}


# --- Tuning-phase bandit (min-ESS/s optimisation) ---

#' Compute min-ESS/s for a set of samples collected over a known wall-time.
#'
#' @param sampleMatrix Numeric matrix (rows = samples, columns = parameters).
#' @param wallTimeSec Seconds the window's MCMC batches took.
#' @param tuningTrees List of sampled topologies whose tree ESS enters the
#'   minimum, giving topology moves credit in the bandit (M-152). Where
#'   `sampleMatrix` has a `topo_hash` column, the tree ESS is capped at one
#'   more than the number of topology changes it records.
#' @param fixedCols Character vector naming the columns no move updates.
#'
#' @return `.MinEssRate()` a list with the `rate` min(ESS)/`wallTimeSec`, the
#' `ess` it came from, and `frozen`: `TRUE` where the window never changed
#' topology, `FALSE` where it did, `NA` where no trees were scored;
#' `.MinEssPerSec()` the rate alone. The rate is `NA` where a gate
#' ESS cannot be computed: a window that froze a parameter is unassessable,
#' not the best. A window that froze the topology is scored on its scalar ESS
#' and flagged `frozen`, so that `.BeatsIncumbent()` can rank it below any
#' window that moved the topology without leaving tuning with nothing to
#' compare when no candidate moves it.
#' @keywords internal
.MinEssRate <- function(sampleMatrix, wallTimeSec, tuningTrees = NULL,
                        fixedCols = NULL) {
  noRate <- list(rate = NA_real_, ess = NA_real_, frozen = NA)
  if (nrow(sampleMatrix) < 10L || wallTimeSec < 1e-6) return(noRate)

  keyCols <- .GateCols(colnames(sampleMatrix), fixedCols)
  if (length(keyCols) == 0L) return(noRate)

  ess <- .EssMatrix(sampleMatrix[, keyCols, drop = FALSE])

  minEss <- .MinOrNA(ess, dropNA = FALSE)
  if (!is.finite(minEss)) return(noRate)

  # Include tree ESS in the minimum when topology trees are available.
  # This gives topology moves credit in the bandit, preventing the
  # starvation that M-152 described.
  frozen <- NA
  if (!is.null(tuningTrees) && length(tuningTrees) >= 20L) {
    trees <- structure(tuningTrees, class = "multiPhylo")
    treeEss <- tryCatch(
      TreeESS(trees, dist_fn = TreeDist::RobinsonFoulds,
              frechet = FALSE)[["medianPseudoESS"]],
      error = function(e) NULL
    )
    if (is.null(treeEss)) return(noRate)
    frozen <- !is.finite(treeEss)
    # A window that flips topology once can report a pseudo-ESS near its
    # length (#219): it earns credit only for the moves it made.
    if ("topo_hash" %in% colnames(sampleMatrix)) {
      hash <- sampleMatrix[seq_along(tuningTrees), "topo_hash"]
      treeEss <- min(treeEss, sum(diff(hash) != 0) + 1)
    }
    if (!frozen) minEss <- min(minEss, treeEss)
  }

  # Return:
  list(rate = minEss / wallTimeSec, ess = minEss, frozen = frozen)
}


#' @rdname dot-MinEssRate
#' @keywords internal
.MinEssPerSec <- function(sampleMatrix, wallTimeSec, tuningTrees = NULL,
                          fixedCols = NULL) {
  .MinEssRate(sampleMatrix, wallTimeSec, tuningTrees, fixedCols)[["rate"]]
}


#' Estimate optimal thinning interval from observed autocorrelation
#'
#' Computes per-parameter integrated autocorrelation time (ACT) for key
#' scalar parameters and returns `max(nMoves, round(maxACT * log(2)))`.
#' The `log(2)` factor targets ~50% correlation between consecutive stored
#' samples.
#'
#' @param sampleMatrix Matrix of posterior samples (rows = draws, cols =
#'   parameters).
#' @param currentThin Current thinning interval (iterations per stored
#'   sample).
#' @param nMoves Number of active MCMC moves (floor for thinning).
#' @return Integer thinning interval.
#' @keywords internal
.AdaptThinning <- function(sampleMatrix, currentThin, nMoves) {
  n <- nrow(sampleMatrix)
  if (n < 50L) return(currentThin)

  keyCols <- .GateCols(colnames(sampleMatrix))
  if (length(keyCols) == 0L) return(currentThin)

  ess <- .EssMatrix(sampleMatrix[, keyCols, drop = FALSE])
  ess <- ess[is.finite(ess) & ess > 0]
  if (length(ess) == 0L) return(currentThin)

  # ACT in iterations for the worst-mixing parameter
  maxAct <- max(n / ess) * currentThin
  newThin <- as.integer(max(nMoves, round(maxAct * log(2))))

  # Cap: never more than 50x the move count
  newThin <- min(newThin, 50L * as.integer(nMoves))
  newThin
}


#' Generate perturbed move weight vectors.
#'
#' Produces `nPerturbations` candidate weight vectors by randomly
#' shifting one free (unpinned) move's weight by a small delta and
#' renormalising.
#'
#' @param currentWeights Named numeric vector (sums to 1).
#' @param pinnedWeights Named numeric vector or `NULL`.
#' @param moveNames Character vector of move names.
#' @param nPerturbations Number of candidates to generate.
#' @param deltaRange Numeric length-2 vector: range of absolute
#'   perturbation magnitude. Default `c(0.02, 0.10)`.
#' @param wMin Floor per free move. Default 0.01.
#' @inheritParams .AdaptMoveWeights
#'
#' @return A list of `nPerturbations` named numeric vectors.
#' @keywords internal
.PerturbMoveWeights <- function(currentWeights, pinnedWeights, moveNames,
                                 nPerturbations = 3L,
                                 deltaRange = c(0.02, 0.10),
                                 wMin = 0.01, wMinScalar = 0.02,
                                 scalarFloorMoves = character(0)) {
  pinnedIdx <- integer(0)
  if (!is.null(pinnedWeights)) {
    pinnedIdx <- match(names(pinnedWeights), moveNames)
    pinnedIdx <- pinnedIdx[!is.na(pinnedIdx)]
  }
  freeIdx <- setdiff(seq_along(currentWeights), pinnedIdx)
  budget <- if (length(pinnedIdx) > 0L) 1.0 - sum(pinnedWeights) else 1.0
  if (length(freeIdx) < 2L || budget < 1e-12) {
    # Can't meaningfully perturb with fewer than 2 free moves, or with no
    # budget to share among them
    return(list())
  }

  floorVec <- ifelse(moveNames[freeIdx] %in% scalarFloorMoves,
                     max(wMin, wMinScalar), wMin)
  candidates <- vector("list", nPerturbations)
  for (i in seq_len(nPerturbations)) {
    w <- currentWeights
    # Pick a random free move to perturb
    target <- sample(freeIdx, 1L)
    delta <- runif(1, deltaRange[1], deltaRange[2]) * sample(c(-1, 1), 1)
    w[target] <- w[target] + delta

    # Renormalising after flooring would take floored moves below the floor.
    w[freeIdx] <- .ProjectOntoFloors(pmax(w[freeIdx], 0), floorVec, budget)
    # Restore pinned
    if (length(pinnedIdx) > 0L) {
      for (nm in names(pinnedWeights)) {
        idx <- match(nm, moveNames)
        if (!is.na(idx)) w[idx] <- pinnedWeights[nm]
      }
    }
    names(w) <- moveNames
    candidates[[i]] <- w
  }
  candidates
}


# Warn when an auto-resume ignores a partition, unlink, fixTopology or
# initValues request that differs from what the checkpoint holds. Defaults
# never warn, so repeating the original call to resume stays quiet.
.WarnIgnoredResumeArgs <- function(cpFile, data, neomorphic, knownStates,
                                   partition, unlink, fixTopology,
                                   initValues = NULL) {
  stored <- tryCatch(readRDS(cpFile), error = function(e) NULL)
  storedSpec <- stored$mcmc$partitionSpec
  ignored <- character(0)

  if (!is.null(partition)) {
    same <- identical(as.integer(partition), storedSpec$partition)
    if (!same && identical(stored$model$coding, "informative")) {
      same <- tryCatch({
        mkd <- if (inherits(data, "MkPrimeData")) data else
          MkPrimeData(data, neomorphic = neomorphic, knownStates = knownStates)
        identical(as.integer(partition[.Informable(mkd)]), storedSpec$partition)
      }, error = function(e) FALSE)
    }
    if (!same) ignored <- c(ignored, "partition")
  }
  if (length(unlink) &&
      !setequal(unlink, storedSpec$unlink %||% character(0))) {
    ignored <- c(ignored, "unlink")
  }
  if (isTRUE(fixTopology) && !isTRUE(stored$mcmc$fixTopology)) {
    ignored <- c(ignored, "fixTopology")
  }
  if (length(initValues) && !identical(initValues, stored$mcmc$initValues)) {
    ignored <- c(ignored, "initValues")
  }
  if (length(ignored)) {
    cli::cli_warn(c(
      "Resuming from the checkpoint, which ignores {.arg {ignored}} from \\
       this call.",
      "i" = "{.arg partition}, {.arg unlink}, {.arg fixTopology} and \\
             {.arg initValues} are fixed when a run starts. Use \\
             {.code overwrite = TRUE} to start a fresh run with \\
             {cli::qty(length(ignored))}{?this/these}."
    ))
  }
  invisible(NULL)
}
