# R/BayesianModule.R
# Reusable Shiny module: launch MkPrime MCMC as a detached Rscript process,
# poll TSV log files for live progress, and support Reconnect after a session
# restart.  Depends on M-075 (logFile streaming) and M-081 (cancelFile).

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# Split a list of character numbers into tokens, closing up spaced ranges.
# @keywords internal
.IntTokens <- function(text) {
  text <- gsub("[[:space:]]*-[[:space:]]*", "-", text)
  tokens <- strsplit(text, "[,;[:space:]]+")[[1]]
  tokens[nzchar(tokens)]
}

# @keywords internal
.IsIntToken <- function(tokens) {
  grepl("^[0-9]{1,6}(-[0-9]{1,6})?$", tokens)
}

# Integers in a comma/semicolon/space-separated list, which may hold ranges such
# as "1-3". Other tokens are dropped.
# @keywords internal
.ParseIntList <- function(text) {
  tokens <- .IntTokens(text)
  vals <- lapply(tokens[.IsIntToken(tokens)], function(token) {
    ends <- as.integer(strsplit(token, "-", fixed = TRUE)[[1]])
    seq(ends[1], ends[length(ends)])
  })
  as.integer(unlist(vals))
}

# `x`, from a numericInput (`NA` when blank), as an integer of at least `min`.
# @keywords internal
.CheckCount <- function(x, label, min = 1L) {
  if (length(x) != 1L || is.na(x) || x < min || x != round(x)) {
    stop(label, " must be a whole number, at least ", min, ".", call. = FALSE)
  }
  as.integer(x)
}

# The app runs from its installed folder, where a relative path would land.
# @keywords internal
.ResolveLogDir <- function(path) {
  path <- trimws(path)
  if (!nzchar(path) || .IsAbsolutePath(path)) return(path.expand(path))
  base <- getOption("MkPrime.guiBaseDir")
  if (is.null(base)) {
    stop("Give the log directory as a full path.", call. = FALSE)
  }
  file.path(base, path)
}

# Whether two paths reach one directory: a drive may also be mounted or shared
# under another name.
# @keywords internal
.SameDir <- function(a, b) {
  probe <- tempfile("mkp_probe_", tmpdir = b)
  if (!suppressWarnings(file.create(probe))) return(identical(a, b))
  on.exit(unlink(probe))
  file.exists(file.path(a, basename(probe)))
}

# Point a job at the directory its job.rds was read from. A moved job records
# where it started: its script, inputs and checkpoint still name that directory.
# @keywords internal
.RelocateJob <- function(job, logDir) {
  if (.SameDir(job$logDir, logDir)) return(job)
  job$movedFrom <- job$logDir
  job$logDir <- logDir
  for (f in c("logFiles", "cancelFile", "checkpointFile", "scriptFile")) {
    if (length(job[[f]])) job[[f]] <- file.path(logDir, basename(job[[f]]))
  }
  job$pid <- NA_integer_
  job
}

# The result the launch script saved in `logDir`.
# @keywords internal
.ReadResult <- function(logDir) {
  result <- readRDS(file.path(logDir, "result.rds"))
  # A streamed run returns no samples: reload them from its logs
  if (!is.null(result$logFile) && !NROW(result$samples)) {
    logs <- file.path(logDir, basename(result$logFile))
    samples <- tryCatch(ReadMkLog(logs), error = function(e) NULL)
    if (!is.null(samples)) result$samples <- samples
  }
  result
}

# Try to read one or more log files and row-bind the results.
# Silently skips missing or unreadable files.
# @keywords internal
.ReadAllLogs <- function(logFiles) {
  mats <- lapply(logFiles, function(f) {
    if (!file.exists(f)) return(NULL)
    tryCatch(ReadMkLog(f), error = function(e) NULL)
  })
  mats <- Filter(Negate(is.null), mats)
  if (!length(mats)) return(NULL)
  out <- do.call(rbind, mats)
  attr(out, "runRows") <- vapply(mats, nrow, integer(1))
  out
}

# Last `n` rows of each run in a `.ReadAllLogs()` result, as a list of matrices.
# @keywords internal
.TraceTails <- function(samp, n = 500L) {
  runRows <- attr(samp, "runRows")
  if (is.null(runRows)) runRows <- nrow(samp)
  ends <- cumsum(runRows)
  starts <- ends - runRows + 1L
  tails <- Map(function(from, to) {
    if (to < from) return(NULL)
    samp[max(from, to - n + 1L):to, , drop = FALSE]
  }, starts, ends)
  Filter(Negate(is.null), tails)
}

# Is the job recorded in `logDir` still running?
# @keywords internal
.JobIsLive <- function(logDir) {
  jobFile <- file.path(logDir, "job.rds")
  if (!file.exists(jobFile)) return(FALSE)
  job <- tryCatch(readRDS(jobFile), error = function(e) NULL)
  !is.null(job) && .PidIsAlive(job$pid, job$startTime)
}

# Check whether the process `pid`, started at `startTime`, is still alive.
# Uses the ps package when available; falls back to platform-specific methods.
# Returns FALSE for NA/invalid PIDs so callers can treat them as dead.
# @keywords internal
.PidIsAlive <- function(pid, startTime = NULL) {
  if (is.null(pid) || is.na(pid) || pid <= 0L) return(FALSE)
  if (requireNamespace("ps", quietly = TRUE)) {
    h <- tryCatch(ps::ps_handle(pid = as.integer(pid)), error = function(e) NULL)
    if (is.null(h)) return(FALSE)
    return(tryCatch(
      ps::ps_is_running(h) && ps::ps_status(h) != "zombie" &&
        # A process born after the job started has reused its PID. A stepped
        # clock can make the job's own look so, hence the second test.
        (is.null(startTime) || ps::ps_create_time(h) <= startTime + 60 ||
           any(grepl("mkp_run.R", ps::ps_cmdline(h), fixed = TRUE))),
      error = function(e) FALSE
    ))
  }
  .PidIsAliveNoPs(pid)
}

# `.PidIsAlive()` without the ps package
# @keywords internal
.PidIsAliveNoPs <- function(pid) {
  # Windows fallback: tasklist /FI
  if (.Platform$OS.type == "windows") {
    out <- tryCatch(
      system2("tasklist",
              c("/FI", shQuote(sprintf("PID eq %d", as.integer(pid)), "cmd"),
                "/NH"),
              stdout = TRUE, stderr = FALSE),
      error = function(e) character(0)
    )
    return(any(grepl(as.character(as.integer(pid)), out, fixed = TRUE)))
  }
  # POSIX fallback: signal 0 checks existence without killing
  tryCatch(isTRUE(tools::pskill(as.integer(pid), 0L)),
           error = function(e) FALSE)
}

# Start `scriptFile` in an Rscript process, logging its output to `logDir`.
# @keywords internal
.LaunchRscript <- function(scriptFile, logDir) {
  processx::process$new(
    file.path(R.home("bin"), "Rscript"),
    args      = scriptFile,
    # Otherwise collecting the handle, or quitting R, kills the job
    cleanup   = FALSE,
    supervise = FALSE,
    stdout    = file.path(logDir, "mkp_stdout.txt"),
    stderr    = file.path(logDir, "mkp_stderr.txt")
  )
}

# Relaunch a stopped run from its checkpoint.
# Clears stale signal files, relaunches the existing mkp_run.R script
# (which calls RunMkPrime with overwrite=FALSE once mkp_resume.flag exists,
# auto-resuming from the checkpoint stored in input_mcmc.rds), and updates
# rv + job.rds.
# Returns TRUE on success, FALSE if processx is unavailable or scriptFile
# is missing.
# @keywords internal
.RelaunchFromCheckpoint <- function(job, rv) {
  if (!requireNamespace("processx", quietly = TRUE)) return(FALSE)

  scriptFile <- job$scriptFile
  if (is.null(scriptFile) || !file.exists(scriptFile)) return(FALSE)

  # Clear stale signals so the fresh process starts clean
  for (sig in c(job$cancelFile,
                file.path(job$logDir, "mkp_done.signal"),
                file.path(job$logDir, "mkp_error.txt"))) {
    if (!is.null(sig) && file.exists(sig)) file.remove(sig)
  }
  file.create(.MkResumeFlagPath(job$logDir))

  proc <- .LaunchRscript(scriptFile, job$logDir)

  job$pid       <- proc$get_pid()
  job$startTime <- Sys.time()
  saveRDS(job, file.path(job$logDir, "job.rds"))

  rv$job      <- job
  rv$proc     <- proc
  rv$status   <- "running"
  rv$errorMsg <- NULL
  rv$result   <- NULL
  # Keep rv$logSamples: existing partial data stays visible during resume
  TRUE
}

# Errors a resume from the same checkpoint would raise again: the checkpoint
# is refused, or no longer matches the data, model or move set.
# @keywords internal
.IsDeterministicError <- function(msg) {
  grepl(paste(
    "different likelihood", "Unsupported checkpoint version",
    "does not match", "do not match", "move set differs", "Cannot resume",
    "Cannot find the log files", "Checkpoint holds state",
    "indices must be between",
    "in the checkpoint", "fingerprint", "differs from the model",
    "differs from the data", "holds different taxa",
    sep = "|"
  ), msg)
}

# Flag file whose presence makes the launch script resume from the checkpoint;
# without it, Run starts afresh (overwrite = TRUE).
# @keywords internal
.MkResumeFlagPath <- function(logDir) file.path(logDir, "mkp_resume.flag")

# Base log path the GUI hands to MkPrimeMCMC(); MkPrimeMCMC appends ".log" to
# an extensionless name, so name the extension here to keep job$logFiles in
# step with the files RunMkPrime writes.
# @keywords internal
.MkLogBase <- function(logDir) file.path(logDir, "run.log")

# Final lines of a text file, or NULL if it is missing or empty.
# @keywords internal
.TailFile <- function(path, n = 10L) {
  if (!file.exists(path)) return(NULL)
  lines <- readLines(path, warn = FALSE)
  if (!length(lines)) return(NULL)
  utils::tail(lines, n)
}

# Why a finished job stopped, from the done signal the launch script writes
# (the result's stop_reason). NULL when there is no signal; "" for a signal
# from an older launch script, which recorded nothing.
# @keywords internal
.MkDoneReason <- function(logDir) {
  sig <- file.path(logDir, "mkp_done.signal")
  if (!file.exists(sig)) return(NULL)
  paste(readLines(sig, n = 1L, warn = FALSE), collapse = "")
}

# TRUE when the done signal says the run was stopped by its cancel file. A
# complete result is not cancelled, whatever the cancel file says: Stop can
# land after the run's last poll.
# @keywords internal
.MkCancelledRun <- function(logDir, cancelFile) {
  reason <- .MkDoneReason(logDir)
  if (is.null(reason)) {
    return(!is.null(cancelFile) && file.exists(cancelFile))
  }
  if (!nzchar(reason)) return(!is.null(cancelFile) && file.exists(cancelFile))
  identical(reason, "cancelled")
}

# Classify a job from its signal files and process liveness.
# `procAlive` is NA when liveness is unknown.  A cancelled run still writes
# the done signal, so that signal's reason decides between the two.
# @keywords internal
.MkJobStatus <- function(logDir, cancelFile, procAlive = NA) {
  if (file.exists(file.path(logDir, "mkp_error.txt"))) return("error")
  if (!is.null(.MkDoneReason(logDir)) &&
      !.MkCancelledRun(logDir, cancelFile)) {
    return("done")
  }
  if (!is.null(cancelFile) && file.exists(cancelFile)) {
    return(if (isTRUE(procAlive)) "running" else "cancelled")
  }
  if (!is.null(.MkDoneReason(logDir))) return("cancelled")
  if (isFALSE(procAlive)) return("failed")
  "running"
}

# Build the R script run by the detached Rscript process.
# All inputs are read from RDS files in logDir.
# @keywords internal
.MkLaunchScript <- function(logDir, libPaths = .libPaths()) {
  c(
    sprintf('.libPaths(%s)', paste(deparse(libPaths), collapse = "")),
    'suppressPackageStartupMessages(library("MkPrime"))',
    sprintf('.d <- %s', paste(deparse(logDir), collapse = "")),
    'data <- readRDS(file.path(.d, "input_data.rds"))',
    'tree <- readRDS(file.path(.d, "input_tree.rds"))',
    'neo  <- readRDS(file.path(.d, "input_neo.rds"))',
    'mcmc <- readRDS(file.path(.d, "input_mcmc.rds"))',
    'result <- tryCatch(',
    '  RunMkPrime(data, tree, neomorphic = neo, mcmc = mcmc,',
    '             overwrite = !file.exists(file.path(.d, "mkp_resume.flag"))),',
    '  error = function(e) {',
    '    writeLines(conditionMessage(e), file.path(.d, "mkp_error.txt"))',
    '    NULL',
    '  }',
    ')',
    'if (!is.null(result)) {',
    '  # Write to a temp file then rename so result.rds is either complete or',
    '  # absent -- prevents a partial file if the process is killed during saveRDS.',
    '  tmp <- paste0(file.path(.d, "result.rds"), ".tmp")',
    '  saveRDS(result, tmp)',
    '  file.rename(tmp, file.path(.d, "result.rds"))',
    '  .why <- result$stop_reason',
    '  writeLines(if (is.null(.why)) "" else as.character(.why)[1L],',
    '             file.path(.d, "mkp_done.signal"))',
    '}'
  )
}


# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------

#' Shiny UI module for Bayesian Mk' analysis
#'
#' Renders an accordion with MCMC configuration, output settings, and
#' character-type overrides, together with Run / Stop / Reconnect controls
#' and a live progress area (trace plot + ESS table polled from disk log
#' files).  Pair with [MkBayesianServer()].
#'
#' @param id Shiny module namespace ID (character scalar).
#' @return A `tagList` suitable for embedding in a sidebar or tab panel.
#' @seealso [MkBayesianServer()], [RunMkPrime()], [MkPrimeMCMC()]
#' @family running analyses
#' @export
MkBayesianUi <- function(id) {
  ns <- shiny::NS(id)

  shiny::tagList(
    bslib::accordion(
      id       = ns("settings"),
      open     = c("MCMC", "Output"),
      multiple = TRUE,

      bslib::accordion_panel(
        "MCMC",
        shiny::numericInput(ns("nRuns"),   "Independent runs",   2L,
                            min = 1L, max = 20L, step = 1L),
        shiny::numericInput(ns("nChains"), "Chains per run",     1L,
                            min = 1L, max = 8L,  step = 1L),
        shiny::conditionalPanel(
          paste0("input['", ns("nChains"), "'] > 1"),
          shiny::sliderInput(ns("heat"), "Heat",
                             min = 0.05, max = 0.95, value = 0.2, step = 0.05)
        ),
        shiny::numericInput(ns("warmup"),  "Warmup iterations", 5000L,
                            min = 0L, step = 500L),
        shiny::numericInput(ns("minEss"),  "Target ESS",         200L,
                            min = 10L, step = 50L),
        shiny::numericInput(ns("maxTimeMins"), "Max time (min)",  NA_real_,
                            min = 1)
      ),

      bslib::accordion_panel(
        "Output",
        shiny::textInput(ns("logDir"), "Log directory",
                         placeholder = "Folder for log files and checkpoint")
      ),

      bslib::accordion_panel(
        "Characters",
        shiny::textInput(ns("neomorphic"), "Neomorphic characters",
                         placeholder = "e.g., 1,3,5"),
        shiny::uiOutput(ns("charInfo"))
      )
    ),

    shiny::br(),

    shiny::fluidRow(
      shiny::column(4, shiny::actionButton(
        ns("run"), "Run", class = "btn-primary btn-sm w-100")),
      shiny::column(4, shiny::actionButton(
        ns("stop"), "Stop", class = "btn-outline-danger btn-sm w-100")),
      shiny::column(4, shiny::actionButton(
        ns("reconnect"), "Reconnect", class = "btn-outline-secondary btn-sm w-100"))
    ),

    shiny::uiOutput(ns("statusBadge")),
    shiny::hr(),
    shiny::plotOutput(ns("tracePlot"), height = "260px"),
    shiny::tableOutput(ns("essTable"))
  )
}


# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------

#' Shiny server module for Bayesian Mk' analysis
#'
#' Launches MCMC as a detached `Rscript` process (survives Shiny session
#' close / browser reload), writes a `job.rds` alongside the log files so
#' the "Reconnect" button can resume monitoring after a session restart.
#' For a stopped run, "Reconnect" shows its results; pressing it again resumes
#' sampling.
#' Progress is polled every five seconds by reading the streaming TSV log
#' files produced by [RunMkPrime()].
#'
#' @param id Shiny module namespace ID -- must match the `id` passed to
#'   [MkBayesianUi()].
#' @param dataset A *reactive* that returns a `phyDat` object, or `NULL`
#'   when no dataset is loaded.  Supplied by the host app.
#' @param startTree A *reactive* that returns a starting `phylo`, or
#'   `NULL` to generate a random unrooted tree.  Optional.
#'
#' @return A named list of reactives:
#'   \describe{
#'     \item{`jobFile`}{Path to `job.rds` for the current or most recent
#'       run, or `NULL` if no run has been started.}
#'     \item{`trees`}{A `multiPhylo` of sampled trees once the run has
#'       completed or been stopped, otherwise `NULL`.}
#'     \item{`result`}{The corresponding `MkPosterior` object, or `NULL`.}
#'     \item{`status`}{Character scalar: `"idle"`, `"running"`,
#'       `"stopping"`, `"done"`, `"cancelled"`, or `"error"`.}
#'   }
#'
#' @section Requirements:
#' The `processx` package must be installed.  Add it via
#' `install.packages("processx")`.
#'
#' @seealso [MkBayesianUi()], [RunMkPrime()], [MkPrimeMCMC()],
#'   [ReadMkLog()], [MkCancelPath()]
#' @family running analyses
#' @export
MkBayesianServer <- function(id, dataset, startTree = NULL) {
  shiny::moduleServer(id, function(input, output, session) {

    rv <- shiny::reactiveValues(
      status     = "idle",  # idle|running|stopping|done|cancelled|error
      job        = NULL,    # list: logDir, logFiles, cancelFile, checkpointFile, nRuns, startTime, pid
      proc       = NULL,    # processx::process handle (NULL after session restart)
      logSamples = NULL,    # matrix from .ReadAllLogs() -- latest poll
      result     = NULL,    # MkPosterior of a finished or stopped run
      errorMsg   = NULL
    )

    # ---- Auto-populate neomorphic from dataset --------------------------------

    shiny::observeEvent(dataset(), {
      dat <- dataset()
      if (is.null(dat)) return()
      neo <- tryCatch(AutoDetectNeomorphic(dat), error = function(e) integer(0))
      shiny::updateTextInput(session, "neomorphic",
                             value = paste(neo, collapse = ", "))
      if (length(neo)) {
        shiny::showNotification(
          sprintf("Auto-detected %d neomorphic character%s.",
                  length(neo), if (length(neo) == 1L) "" else "s"),
          type = "message", duration = 5
        )
      }
    }, ignoreNULL = TRUE)

    # ---- Character info summary -----------------------------------------------

    output$charInfo <- shiny::renderUI({
      dat <- dataset()
      if (is.null(dat)) return(NULL)
      neo <- .ParseIntList(input$neomorphic)
      mkd <- tryCatch(
        withCallingHandlers(
          MkPrimeData(dat, neomorphic = neo),
          warning = function(w) invokeRestart("muffleWarning")
        ),
        error = function(e) NULL
      )
      if (is.null(mkd)) return(NULL)
      types <- table(mkd$type)
      shiny::tags$p(
        class = "text-muted small mt-1",
        sprintf("%d characters: %s", mkd$nChar,
                paste(sprintf("%d %s", types, names(types)), collapse = ", "))
      )
    })

    # ---- Run -----------------------------------------------------------------

    shiny::observeEvent(input$run, {
      if (rv$status %in% c("running", "stopping")) {
        shiny::showNotification(
          "MCMC is already running. Stop it before starting a new run.",
          type = "warning")
        return()
      }

      dat <- dataset()
      if (is.null(dat)) {
        shiny::showNotification("Load a dataset before running.", type = "warning")
        return()
      }

      if (!requireNamespace("processx", quietly = TRUE)) {
        shiny::showNotification(
          "The 'processx' package is required. Install it with install.packages('processx').",
          type = "error", duration = 10)
        return()
      }

      tryCatch(
        launchRun(dat),
        shiny.silent.error = function(e) stop(e),
        error = function(e) {
          shiny::showNotification(
            paste("Could not start the analysis:", conditionMessage(e)),
            type = "error", duration = 10)
        }
      )
    })

    # An error must leave any previous run's files as they were
    launchRun <- function(dat) {
      logDir <- .ResolveLogDir(input$logDir)
      if (!nzchar(logDir)) {
        shiny::showNotification("Specify a log directory.", type = "warning")
        return()
      }
      if (!dir.exists(logDir) &&
          !dir.create(logDir, recursive = TRUE, showWarnings = FALSE)) {
        stop("Cannot create the log directory ", logDir, call. = FALSE)
      }
      if (.JobIsLive(logDir)) {
        shiny::showNotification(
          paste0("A job in this log directory is still running. Wait for it to",
                 " stop, or use Reconnect to monitor it."),
          type = "error", duration = 10)
        return()
      }

      # Starting tree
      tree <- if (is.function(startTree) || shiny::is.reactive(startTree)) {
        startTree()
      } else {
        startTree
      }
      if (is.null(tree)) {
        taxa <- names(dat)
        tree <- ape::unroot(ape::rtree(length(taxa), tip.label = taxa))
      }

      # Collect MCMC settings
      nRuns     <- .CheckCount(input$nRuns, "Independent runs")
      nChains   <- .CheckCount(input$nChains, "Chains per run")
      heat      <- if (nChains > 1L) input$heat else 0.2
      maxWarmup <- .CheckCount(input$warmup, "Warmup iterations", 0L)
      minEss    <- .CheckCount(input$minEss, "Target ESS")
      maxTimeMins <- input$maxTimeMins
      maxTime <- NULL
      if (!is.null(maxTimeMins) && !is.na(maxTimeMins)) {
        if (maxTimeMins <= 0) {
          stop("Max time (min) must be positive.", call. = FALSE)
        }
        maxTime <- maxTimeMins * 60
      }
      tokens <- .IntTokens(input$neomorphic)
      unread <- tokens[!.IsIntToken(tokens)]
      if (length(unread)) {
        stop("Cannot read neomorphic characters: ",
             paste(unread, collapse = ", "), call. = FALSE)
      }
      neo <- .ParseIntList(input$neomorphic)
      # Reject here what the job would reject, after clearing files
      .CheckTipLabels(tree, withCallingHandlers(
        MkPrimeData(dat, neomorphic = neo),
        warning = function(w) invokeRestart("muffleWarning")
      ))

      cancelFile     <- MkCancelPath(logDir)
      checkpointFile <- file.path(logDir, "checkpoint.rds")
      logBase        <- .MkLogBase(logDir)
      logFiles       <- MkLogPaths(logBase, nRuns)

      mcmc <- MkPrimeMCMC(
        nRuns          = nRuns,
        nChains        = nChains,
        heat           = heat,
        minWarmup      = min(2000L, maxWarmup),
        maxWarmup      = maxWarmup,
        minEss         = minEss,
        maxTime        = maxTime,
        logFile        = logBase,
        cancelFile     = cancelFile,
        checkpointFile = checkpointFile,
        # The job is headless, whatever this session is
        plotEvery      = NULL,
        progressFn     = NULL
      )

      # Clear any stale signals from a previous run
      for (sig in c(cancelFile,
                    file.path(logDir, "mkp_done.signal"),
                    file.path(logDir, "mkp_error.txt"),
                    .MkResumeFlagPath(logDir))) {
        if (file.exists(sig)) file.remove(sig)
      }

      # Serialise inputs for the detached script
      saveRDS(dat,  file.path(logDir, "input_data.rds"))
      saveRDS(tree, file.path(logDir, "input_tree.rds"))
      saveRDS(neo,  file.path(logDir, "input_neo.rds"))
      saveRDS(mcmc, file.path(logDir, "input_mcmc.rds"))

      # Write the launcher script
      scriptFile <- file.path(logDir, "mkp_run.R")
      writeLines(.MkLaunchScript(logDir), scriptFile)

      # Write job.rds before launching (status inferred from signal files, not stored)
      job <- list(
        logDir         = logDir,
        logFiles       = logFiles,
        cancelFile     = cancelFile,
        checkpointFile = checkpointFile,
        scriptFile     = scriptFile,
        nRuns          = nRuns,
        startTime      = Sys.time(),
        pid            = NA_integer_
      )
      jobFile <- file.path(logDir, "job.rds")
      saveRDS(job, jobFile)

      # Launch detached Rscript
      proc <- .LaunchRscript(scriptFile, logDir)
      job$pid <- proc$get_pid()
      saveRDS(job, jobFile)

      rv$job        <- job
      rv$proc       <- proc
      rv$status     <- "running"
      rv$logSamples <- NULL
      rv$result     <- NULL
      rv$errorMsg   <- NULL

      shiny::showNotification(
        sprintf("MCMC started (PID %d).", job$pid), type = "message")
    }

    # Record the end of a job, loading its result if it wrote one. Returns the
    # status recorded.
    finishJob <- function(job, status) {
      rv$logSamples <- .ReadAllLogs(job$logFiles)
      rv$result <- NULL
      reason <- .MkDoneReason(job$logDir)
      if (!is.null(reason) &&
          (nzchar(reason) ||
             file.exists(file.path(job$logDir, "result.rds")))) {
        result <- tryCatch(suppressWarnings(.ReadResult(job$logDir)),
                           error = function(e) e)
        if (inherits(result, "error")) {
          rv$errorMsg <- paste("Cannot read result.rds:",
                               conditionMessage(result))
          shiny::showNotification(rv$errorMsg, type = "error", duration = 15)
          status <- "error"
        } else {
          rv$result <- result
        }
      }
      rv$status <- status
      status
    }

    # ---- Stop ----------------------------------------------------------------

    shiny::observeEvent(input$stop, {
      if (rv$status != "running") return()
      job <- rv$job
      if (!is.null(job)) {
        file.create(job$cancelFile)
        rv$status <- "stopping"
        shiny::showNotification(
          "Cancel signal sent \u2014 MCMC will stop cleanly at the next checkpoint.",
          type = "warning")
      }
    })

    # ---- Reconnect -----------------------------------------------------------
    # Decision tree:
    #   error file          -> relaunch from checkpoint if present, else "error"
    #   cancel signal, PID alive -> "stopping" (never relaunch over a live job)
    #   cancel signal       -> "cancelled", showing any results; relaunch from
    #                          checkpoint if already shown, or if there are none
    #   done signal         -> "done"  (no relaunch; tested after the cancel file)
    #   moved directory     -> never relaunched: results are viewable only
    #   no signals, PID alive  -> "running" (re-attach monitoring)
    #   no signals, PID dead   -> relaunch from checkpoint if present, else "error"

    shiny::observeEvent(input$reconnect, {
      logDir <- tryCatch(.ResolveLogDir(input$logDir), error = function(e) {
        shiny::showNotification(conditionMessage(e), type = "error")
        NULL
      })
      if (is.null(logDir)) return()
      jobFile <- file.path(logDir, "job.rds")

      if (!nzchar(logDir) || !file.exists(jobFile)) {
        shiny::showNotification(
          "No job.rds found in the specified log directory.", type = "error")
        return()
      }

      job <- tryCatch(readRDS(jobFile), error = function(e) {
        shiny::showNotification(
          paste("Cannot read job.rds:", conditionMessage(e)), type = "error")
        NULL
      })
      if (is.null(job)) return()
      job <- .RelocateJob(job, logDir)
      # Whether this session has already shown this job as stopped
      shown <- rv$status %in% c("cancelled", "error") &&
        identical(rv$job$logDir, job$logDir)

      rv$job        <- job
      rv$proc       <- NULL  # process object is lost after session restart
      rv$logSamples <- .ReadAllLogs(job$logFiles)
      rv$result     <- NULL
      rv$errorMsg   <- NULL

      moved <- !is.null(job$movedFrom)
      movedMsg <- if (moved) sprintf(
        "This job was started in %s. Move it back there to resume it.",
        job$movedFrom)
      cpFile <- job$checkpointFile  # NULL on old job.rds
      haveCp <- !moved && !is.null(cpFile) && file.exists(cpFile)
      noResume <- if (moved) movedMsg else "no checkpoint to resume from."

      cancelled <- !file.exists(file.path(job$logDir, "mkp_error.txt")) &&
        .MkCancelledRun(job$logDir, job$cancelFile)

      if (!cancelled && file.exists(file.path(job$logDir, "mkp_done.signal"))) {
        # ---- Complete --------------------------------------------------------
        if (finishJob(job, "done") == "done") {
          shiny::showNotification("Reconnected: analysis complete.",
                                  type = "message")
        }

      } else if (file.exists(file.path(job$logDir, "mkp_error.txt"))) {
        # ---- R-level error ---------------------------------------------------
        rv$errorMsg <- paste(
          readLines(file.path(job$logDir, "mkp_error.txt"), warn = FALSE),
          collapse = "\n"
        )
        if (haveCp && !.IsDeterministicError(rv$errorMsg)) {
          shiny::showNotification(
            paste0("Prior run ended with an error \u2014 resuming from checkpoint.\n",
                   rv$errorMsg),
            type = "warning", duration = 10)
          .RelaunchFromCheckpoint(job, rv)
        } else {
          rv$status <- "error"
          shiny::showNotification(
            paste0(if (haveCp) {
              "Prior run ended with an error that resuming would repeat.\n"
            } else {
              paste0("Prior run ended with an error; ", noResume, "\n")
            }, rv$errorMsg),
            type = "error", duration = 15)
        }

      } else if (cancelled) {
        # ---- Cancelled -------------------------------------------------------
        if (.PidIsAlive(job$pid, job$startTime)) {
          rv$status <- "stopping"
          shiny::showNotification(
            "Prior run is still stopping; it will be resumable once it exits.",
            type = "message")
        } else if (haveCp &&
                   (shown || !file.exists(file.path(job$logDir, "result.rds")))) {
          shiny::showNotification(
            "Prior run was cancelled \u2014 resuming from checkpoint.",
            type = "message")
          .RelaunchFromCheckpoint(job, rv)
        } else {
          finishJob(job, "cancelled")
          shiny::showNotification(
            paste0("Prior run was cancelled; ",
                   if (haveCp) "Reconnect again to resume it." else noResume),
            type = "warning")
        }

      } else {
        # ---- No signal files: check PID liveness (M-093) --------------------
        if (.PidIsAlive(job$pid, job$startTime)) {
          rv$status <- "running"
          shiny::showNotification("Reconnected: monitoring running analysis.",
                                  type = "message")
        } else if (haveCp) {
          shiny::showNotification(
            sprintf(paste0("Process PID %d is no longer running",
                           " \u2014 resuming from checkpoint."),
                    as.integer(job$pid)),
            type = "warning")
          .RelaunchFromCheckpoint(job, rv)
        } else {
          rv$status <- "error"
          rv$errorMsg <- if (moved) movedMsg else sprintf(
            paste0("Process PID %d is no longer running and left no",
                   " checkpoint. The run may have been killed by the OS.",
                   " Partial log data (if any) is available in:\n%s"),
            as.integer(job$pid), job$logDir)
          shiny::showNotification(rv$errorMsg, type = "error", duration = 20)
        }
      }
    })

    # ---- Poll background process ---------------------------------------------

    shiny::observe({
      if (!rv$status %in% c("running", "stopping")) return()
      shiny::invalidateLater(5000)

      job <- rv$job
      if (is.null(job)) return()

      procAlive <- if (!is.null(rv$proc)) rv$proc$is_alive()
                   else if (!is.null(job$pid) && !is.na(job$pid)) {
                     .PidIsAlive(job$pid, job$startTime)
                   }
                   else NA
      status <- .MkJobStatus(job$logDir, job$cancelFile, procAlive)

      if (status == "done") {
        if (finishJob(job, "done") == "done") {
          shiny::showNotification("MCMC complete!", type = "message")
        }
        return()
      }

      if (status == "error") {
        rv$errorMsg <- paste(
          readLines(file.path(job$logDir, "mkp_error.txt"), warn = FALSE),
          collapse = "\n")
        rv$status <- "error"
        shiny::showNotification(
          paste("MCMC error:", rv$errorMsg), type = "error", duration = 15)
        return()
      }

      if (status == "cancelled") {
        finishJob(job, "cancelled")
        return()
      }

      if (status == "failed") {
        rv$logSamples <- .ReadAllLogs(job$logFiles)
        stderrTail <- .TailFile(file.path(job$logDir, "mkp_stderr.txt"))
        rv$errorMsg <- paste(
          c("The analysis process exited without finishing.", stderrTail),
          collapse = "\n")
        rv$status <- "error"
        shiny::showNotification(rv$errorMsg, type = "error", duration = 20)
        return()
      }

      # Still running or stopping: refresh log samples for plot and ESS table
      rv$logSamples <- .ReadAllLogs(job$logFiles)
    })

    # ---- Status badge --------------------------------------------------------

    output$statusBadge <- shiny::renderUI({
      cls <- switch(rv$status,
        idle      = "bg-secondary",
        running   = "bg-warning text-dark",
        stopping  = "bg-warning text-dark",
        done      = "bg-success",
        cancelled = "bg-info text-dark",
        error     = "bg-danger",
        "bg-secondary"
      )
      label <- switch(rv$status,
        idle      = "Idle",
        running   = "Running\u2026",
        stopping  = "Stopping\u2026",
        done      = "Complete",
        cancelled = "Cancelled",
        error     = "Error",
        "Unknown"
      )
      shiny::tags$div(
        class = "mt-2 mb-1 text-center",
        shiny::tags$span(class = paste("badge", cls), label)
      )
    })

    # ---- Trace plot ----------------------------------------------------------

    output$tracePlot <- shiny::renderPlot({
      samp <- rv$logSamples
      if (is.null(samp) || nrow(samp) < 2L) return(NULL)

      # Key scalar parameters only (exclude br_ and Sample columns)
      keep <- !grepl("^(Sample|br_)", colnames(samp))
      if (!any(keep)) return(NULL)
      mat <- samp[, keep, drop = FALSE]

      # Cap at last 500 rows of each run and 6 panels
      attr(mat, "runRows") <- attr(samp, "runRows")
      tails <- .TraceTails(mat)
      nc  <- min(ncol(mat), 6L)

      oldpar <- graphics::par(mfrow = c(nc, 1L), mar = c(2, 4, 1, 1),
                              oma = c(0, 0, 0, 0))
      on.exit(graphics::par(oldpar), add = TRUE)
      for (i in seq_len(nc)) {
        vals <- lapply(tails, function(m) m[, i])
        graphics::plot(NA, xlim = c(1, max(lengths(vals))),
                       ylim = range(unlist(vals), finite = TRUE),
                       ylab = colnames(mat)[i], xlab = "")
        for (k in seq_along(vals)) {
          graphics::lines(vals[[k]], col = k + 1L, lwd = 0.8)
        }
        if (i == 1L && length(vals) > 1L) {
          graphics::legend("topleft", legend = paste("Run", seq_along(vals)),
                           col = seq_along(vals) + 1L, lty = 1L, bty = "n",
                           horiz = TRUE)
        }
      }
    })

    # ---- ESS table -----------------------------------------------------------

    output$essTable <- shiny::renderTable({
      samp <- rv$logSamples
      if (is.null(samp) || nrow(samp) < 10L) return(NULL)

      keep <- !grepl("^(Sample|br_)", colnames(samp))
      mat  <- samp[, keep, drop = FALSE]

      ess <- round(.EssMatrix(mat))

      data.frame(
        Parameter = colnames(mat),
        Samples   = nrow(mat),
        ESS       = ess,
        stringsAsFactors = FALSE
      )
    }, digits = 0)

    # ---- Return value --------------------------------------------------------

    list(
      jobFile = shiny::reactive({
        job <- rv$job
        if (is.null(job)) return(NULL)
        file.path(job$logDir, "job.rds")
      }),
      trees = shiny::reactive({
        trees <- rv$result$trees
        if (length(trees)) structure(trees, class = "multiPhylo")
      }),
      result = shiny::reactive(rv$result),
      status = shiny::reactive(rv$status)
    )
  })
}
