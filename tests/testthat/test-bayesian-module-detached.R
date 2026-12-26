# GUI jobs must outlive the R process, and the handle, that launched them.

.KillJob <- function(pid) {
  h <- tryCatch(ps::ps_handle(as.integer(pid)), error = function(e) NULL)
  if (is.null(h)) return(invisible())
  for (p in c(ps::ps_children(h, recursive = TRUE), list(h))) {
    try(ps::ps_kill(p), silent = TRUE)
  }
}

.WaitFor <- function(condition, seconds = 60) {
  deadline <- Sys.time() + seconds
  while (!condition() && Sys.time() < deadline) Sys.sleep(0.2)
  condition()
}

.SleepJob <- function(envir = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = envir)
  # The job may still hold its log files when the directory is removed
  script <- file.path(dir, "mkp_run.R")
  writeLines("Sys.sleep(120)", script)
  list(dir = dir, script = script)
}


test_that("A relaunched job survives its handle being collected", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("processx")
  skip_if_not_installed("ps")
  job <- .SleepJob()
  saveRDS(list(logDir = job$dir, logFiles = character(0),
               cancelFile = file.path(job$dir, "mkp_cancel.signal"),
               checkpointFile = file.path(job$dir, "checkpoint.rds"),
               scriptFile = job$script, nRuns = 1L, startTime = Sys.time(),
               pid = .Machine$integer.max),
          file.path(job$dir, "job.rds"))
  file.create(file.path(job$dir, "checkpoint.rds"))
  pid <- NULL
  withr::defer(if (!is.null(pid)) .KillJob(pid))

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = {
      session$setInputs(logDir = job$dir, reconnect = 1L)
      pid <<- rv$proc$get_pid()
      expect_true(.PidIsAlive(pid))
      rv$proc <- NULL
    }
  )
  gc()
  gc()
  Sys.sleep(1)
  expect_true(.PidIsAlive(pid))
})


test_that("A job survives the R process that launched it quitting", {
  skip_on_cran()
  skip_if_not_installed("processx")
  skip_if_not_installed("ps")
  job <- .SleepJob()
  pidFile <- file.path(job$dir, "pid.txt")
  launcher <- file.path(job$dir, "launcher.R")
  pkg <- environmentName(environment(.LaunchRscript))
  writeLines(c(
    paste(".libPaths(", paste(deparse(.libPaths()), collapse = ""), ")"),
    sprintf('launch <- get(".LaunchRscript", loadNamespace("%s"))', pkg),
    sprintf("p <- launch(%s, %s)", deparse(job$script), deparse(job$dir)),
    sprintf("writeLines(as.character(p$get_pid()), %s)", deparse(pidFile))
  ), launcher)
  withr::defer(
    if (file.exists(pidFile)) .KillJob(readLines(pidFile, warn = FALSE)))

  # system2(timeout = ) would wait for the job too
  r <- processx::process$new(file.path(R.home("bin"), "Rscript"), launcher,
                             cleanup = FALSE)
  withr::defer(try(r$kill(), silent = TRUE))
  r$wait(60000)
  expect_identical(r$get_exit_status(), 0L)
  Sys.sleep(1)
  expect_true(.PidIsAlive(as.integer(readLines(pidFile))))
})


test_that("A real job outlives its handle and still obeys Stop", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("processx")
  skip_if_not_installed("ps")
  # The job loads "MkPrime", which must be the package under test
  skip_if_not(environmentName(environment(.LaunchRscript)) == "MkPrime")

  dir <- withr::local_tempdir()
  taxa <- paste0("t", 1:6)
  withr::local_seed(1)
  dat <- MatrixToPhyDat(matrix(
    sample(c("0", "1"), 6 * 20, replace = TRUE), 6,
    dimnames = list(taxa, NULL)))
  pid <- NULL
  withr::defer(if (!is.null(pid)) .KillJob(pid))

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(dat)),
    expr = {
      session$setInputs(logDir = dir, nRuns = 1L, nChains = 1L, heat = 0.2,
                        warmup = 200L, minEss = 100000L, maxTimeMins = 10,
                        neomorphic = "", run = 1L)
      pid <<- rv$job$pid
      expect_true(.PidIsAlive(pid))
      rows <- function() NROW(.ReadAllLogs(rv$job$logFiles))
      expect_true(.WaitFor(function() rows() > 0L, 300))

      rv$proc <- NULL
      gc()
      gc()
      Sys.sleep(1)
      expect_true(.PidIsAlive(pid))

      session$setInputs(stop = 1L)
      expect_true(rv$status %in% c("stopping", "cancelled"))
      expect_true(.WaitFor(function() !.PidIsAlive(pid), 300))
      expect_identical(.MkDoneReason(dir), "cancelled")

      session$elapse(5000)
      expect_equal(rv$status, "cancelled")
      result <- session$getReturned()$result()
      expect_gt(nrow(result$samples), 0L)
      expect_s3_class(session$getReturned()$trees(), "multiPhylo")
      grDevices::pdf(NULL)
      expect_prints(summary(result))
      expect_no_error(plot(result))
      expect_no_error(ape::consensus(session$getReturned()$trees(), p = 0.5))
      grDevices::dev.off()
    }
  )
})


test_that("A clock step does not make a live job look like a reused PID", {
  skip_on_cran()
  skip_if_not_installed("processx")
  skip_if_not_installed("ps")
  job <- .SleepJob()
  p <- .LaunchRscript(job$script, job$dir)
  withr::defer(.KillJob(p$get_pid()))
  expect_true(.WaitFor(
    function() file.info(job$script)$size > 0 && p$is_alive(), 10))
  Sys.sleep(2)
  expect_true(.PidIsAlive(p$get_pid(), Sys.time() - 3600))
})
