# Run, Reconnect and result display in the Shiny module and app.

.GuiData <- function() {
  # The last character is invariant; the first two share a site pattern
  MatrixToPhyDat(matrix(
    c("0", "0", "1", "0",
      "0", "0", "0", "0",
      "1", "1", "0", "0",
      "1", "1", "1", "0"),
    4, byrow = TRUE, dimnames = list(paste0("t", 1:4), NULL)))
}

# Stands in for .LaunchRscript(), recording each call
.FakeLauncher <- function(envir = parent.frame()) {
  calls <- new.env()
  calls$n <- 0L
  testthat::local_mocked_bindings(
    .LaunchRscript = function(scriptFile, logDir) {
      calls$n <- calls$n + 1L
      list(get_pid = function() .Machine$integer.max,
           is_alive = function() TRUE)
    },
    .package = "MkPrime", .env = envir)
  calls
}

.RunInputs <- function(session, logDir, ..., prefix = "") {
  inputs <- list(logDir = logDir, nRuns = 1L, nChains = 1L, heat = 0.2,
                 warmup = 3000L, minEss = 10L, maxTimeMins = 1,
                 neomorphic = "", run = 1L)
  inputs[...names()] <- list(...)
  names(inputs) <- paste0(prefix, names(inputs))
  do.call(session$setInputs, inputs)
}

# A stopped job, as the launch script leaves it
.StoppedJob <- function(dir, recordedDir = dir, checkpoint = FALSE) {
  trees <- list(ape::read.tree(text = "((t1,t2),t3,t4);"),
                ape::read.tree(text = "((t1,t3),t2,t4);"))
  log <- file.path(dir, "run.log")
  writeLines(c("Sample\tlog_likelihood", "1\t-10", "2\t-11"), log)
  saveRDS(list(trees = trees, samples = cbind(log_likelihood = c(-10, -11))),
          file.path(dir, "result.rds"))
  writeLines("cancelled", file.path(dir, "mkp_done.signal"))
  if (checkpoint) file.create(file.path(dir, "checkpoint.rds"))
  writeLines("stop", file.path(dir, "mkp_run.R"))
  saveRDS(list(logDir = recordedDir,
               logFiles = file.path(recordedDir, "run.log"),
               cancelFile = file.path(recordedDir, "mkp_cancel.signal"),
               checkpointFile = file.path(recordedDir, "checkpoint.rds"),
               scriptFile = file.path(recordedDir, "mkp_run.R"),
               nRuns = 1L, startTime = Sys.time(), pid = .Machine$integer.max),
          file.path(dir, "job.rds"))
}

.SkipUnlessGui <- function() {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("processx")
}

.AppDir <- function() {
  # app.R attaches "MkPrime", which must be the package under test
  skip_if_not(environmentName(environment(MkBayesianServer)) == "MkPrime")
  system.file("MkPrime", package = "MkPrime")
}


test_that("GUI jobs run with this R's Rscript, not the first on PATH", {
  skip_on_cran()
  skip_if_not_installed("processx")
  dir <- withr::local_tempdir()
  decoy <- withr::local_tempdir()
  if (.Platform$OS.type == "windows") {
    file.copy(file.path(Sys.getenv("SystemRoot"), "System32", "where.exe"),
              file.path(decoy, "Rscript.exe"))
  } else {
    writeLines(c("#!/bin/sh", "exit 1"), file.path(decoy, "Rscript"))
    Sys.chmod(file.path(decoy, "Rscript"), "755")
  }
  withr::local_path(decoy)
  marker <- file.path(dir, "marker")
  script <- file.path(dir, "mkp_run.R")
  writeLines(sprintf("file.create(%s)", deparse(marker)), script)

  p <- .LaunchRscript(script, dir)
  p$wait(60000)
  expect_true(file.exists(marker))
})


test_that("GUI jobs neither plot nor warn about warmup", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  # As MkPrimeMCMC() behaves in an interactive session
  Mcmc <- MkPrimeMCMC
  local_mocked_bindings(
    MkPrimeMCMC = function(...) {
      args <- list(...)
      if (!any(c("plotEvery", "progressFn") %in% names(args))) {
        args <- c(args, list(plotEvery = 1000L, progressFn = MkpTracePlot))
      }
      do.call(Mcmc, args)
    }, .package = "MkPrime")
  dir <- withr::local_tempdir()

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(.GuiData())),
    expr = {
      expect_no_warning(.RunInputs(session, dir, warmup = 200L))
      expect_equal(rv$status, "running")
    }
  )
  mcmc <- readRDS(file.path(dir, "input_mcmc.rds"))
  expect_null(mcmc$plotEvery)
  expect_null(mcmc$progressFn)
  expect_equal(mcmc$maxWarmup, 200L)
  expect_equal(mcmc$minWarmup, 200L)
})


test_that("Run rejects unusable input, keeping the previous run's signals", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  dir <- withr::local_tempdir()
  done <- file.path(dir, "mkp_done.signal")
  blocker <- withr::local_tempfile()
  file.create(blocker)

  bad <- list(list(nChains = NA), list(nRuns = 0L), list(nRuns = NA),
              list(minEss = NA), list(warmup = NA), list(maxTimeMins = -1),
              list(neomorphic = "1, x"), list(neomorphic = "1-30"),
              list(neomorphic = "99999999999"),
              list(logDir = file.path(blocker, "sub")))
  for (entry in bad) {
    file.create(done)
    shiny::testServer(MkBayesianServer,
      args = list(dataset = shiny::reactive(.GuiData())),
      expr = {
        args <- c(list(session, dir), entry)
        if (!is.null(entry$logDir)) args <- list(session, entry$logDir)
        expect_no_error(do.call(.RunInputs, args))
        expect_equal(rv$status, "idle")
      }
    )
    expect_true(file.exists(done))
  }
  expect_equal(calls$n, 0L)
})


test_that("A relative log directory is not resolved inside the app", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  base <- withr::local_tempdir()
  appDir <- withr::local_tempdir()
  withr::local_dir(appDir)

  withr::local_options(MkPrime.guiBaseDir = NULL)
  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(.GuiData())),
    expr = {
      .RunInputs(session, "results")
      expect_equal(rv$status, "idle")
    }
  )
  expect_false(dir.exists(file.path(appDir, "results")))

  withr::local_options(MkPrime.guiBaseDir = base)
  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(.GuiData())),
    expr = {
      .RunInputs(session, "results")
      expect_equal(rv$job$logDir, file.path(base, "results"))
    }
  )
  expect_false(dir.exists(file.path(appDir, "results")))
})


test_that("EasyMkPrime() resolves relative paths against the caller's folder", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("processx")
  seen <- NULL
  local_mocked_bindings(
    runApp = function(...) seen <<- getOption("MkPrime.guiBaseDir"),
    .package = "shiny")
  withr::local_options(MkPrime.guiBaseDir = NULL)
  EasyMkPrime()
  expect_identical(seen, getwd())
  expect_null(getOption("MkPrime.guiBaseDir"))
})


test_that(".ParseIntList reads ranges", {
  expect_equal(.ParseIntList("1-3, 12"), c(1L, 2L, 3L, 12L))
  expect_equal(.ParseIntList("5 - 7;9"), c(5L, 6L, 7L, 9L))
})


test_that("Character summary survives an invariant character", {
  .SkipUnlessGui()
  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(.GuiData())),
    expr = {
      session$setInputs(neomorphic = "")
      expect_match(output$charInfo$html, "characters:")
    }
  )
})


test_that(".PidIsAlive spots a reused PID", {
  skip_if_not_installed("ps")
  born <- ps::ps_create_time(ps::ps_handle(Sys.getpid()))
  expect_true(.PidIsAlive(Sys.getpid(), born))
  expect_false(.PidIsAlive(Sys.getpid(), born - 3600))

  dir <- withr::local_tempdir()
  saveRDS(list(pid = Sys.getpid(), startTime = born - 3600),
          file.path(dir, "job.rds"))
  expect_false(.JobIsLive(dir))
})


test_that(".PidIsAlive without ps finds a live process", {
  expect_true(.PidIsAliveNoPs(Sys.getpid()))
  expect_false(.PidIsAliveNoPs(.Machine$integer.max))
})


test_that("A stopped run's results can be viewed", {
  .SkipUnlessGui()
  dir <- withr::local_tempdir()
  .StoppedJob(dir)

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = {
      session$setInputs(logDir = dir, reconnect = 1L)
      expect_equal(rv$status, "cancelled")
      ret <- session$getReturned()
      expect_s3_class(ret$trees(), "multiPhylo")
      expect_length(ret$trees(), 2L)
      expect_equal(nrow(ret$result()$samples), 2L)
    }
  )
})


test_that("A damaged result is reported, not shown as complete", {
  .SkipUnlessGui()
  dir <- withr::local_tempdir()
  .StoppedJob(dir)
  writeLines("max_iter", file.path(dir, "mkp_done.signal"))
  writeLines("not an RDS file", file.path(dir, "result.rds"))

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = {
      expect_no_error(session$setInputs(logDir = dir, reconnect = 1L))
      expect_equal(rv$status, "error")
      expect_match(rv$errorMsg, "result.rds", fixed = TRUE)
    }
  )
})


test_that("Reconnect reads a moved job from the directory picked", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  dir <- withr::local_tempdir()
  .StoppedJob(dir, recordedDir = file.path(dir, "gone"), checkpoint = TRUE)

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = {
      session$setInputs(logDir = dir, reconnect = 1L)
      expect_equal(rv$job$logDir, dir)
      expect_equal(nrow(rv$logSamples), 2L)
      # Resuming would write to the recorded paths
      expect_equal(rv$status, "cancelled")
      expect_length(session$getReturned()$trees(), 2L)
    }
  )
  expect_equal(calls$n, 0L)

  # A trailing slash is the same directory
  .StoppedJob(dir, checkpoint = TRUE)
  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = {
      session$setInputs(logDir = paste0(dir, "/"), reconnect = 1L)
      session$setInputs(reconnect = 2L)
    }
  )
  expect_equal(calls$n, 1L)
})


test_that("Reconnect shows a stopped run's results before resuming it", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  dir <- withr::local_tempdir()
  .StoppedJob(dir, checkpoint = TRUE)

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = {
      session$setInputs(logDir = dir, reconnect = 1L)
      expect_equal(rv$status, "cancelled")
      expect_length(session$getReturned()$trees(), 2L)
      expect_equal(calls$n, 0L)

      session$setInputs(reconnect = 2L)
      expect_equal(rv$status, "running")
      expect_null(session$getReturned()$result())
      expect_equal(calls$n, 1L)
    }
  )
})


test_that("A job reached by another name for its directory is not moved", {
  skip_on_os(c("mac", "linux", "solaris"))
  dir <- withr::local_tempdir()
  unc <- sub("^([A-Za-z]):", "//localhost/\\1$",
             normalizePath(dir, winslash = "/"))
  skip_if_not(dir.exists(unc), "Administrative share not available")
  job <- list(logDir = dir, pid = 1L)
  expect_identical(.RelocateJob(job, unc), job)
})


test_that("A finished job with no result is reported", {
  .SkipUnlessGui()
  dir <- withr::local_tempdir()
  .StoppedJob(dir)
  writeLines("max_iter", file.path(dir, "mkp_done.signal"))
  file.remove(file.path(dir, "result.rds"))

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = {
      session$setInputs(logDir = dir, reconnect = 1L)
      expect_equal(rv$status, "error")
      expect_match(rv$errorMsg, "result.rds", fixed = TRUE)
    }
  )
})


test_that("The app counts characters, not site patterns", {
  .SkipUnlessGui()
  shiny::testServer(.AppDir(), {
    rv$data <- .GuiData()
    session$flushReact()
    expect_match(output$dataInfo$html, "4 characters")
  })
})


test_that("The app does not swap a missing starting tree for a random one", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  dir <- withr::local_tempdir()
  shiny::testServer(.AppDir(), {
    rv$data <- .GuiData()
    session$setInputs(treeSource = "upload")
    .RunInputs(session, dir, prefix = "bayes-")
    expect_equal(module$status(), "idle")
  })
  expect_equal(calls$n, 0L)
})


test_that("The app shows a stopped run", {
  .SkipUnlessGui()
  dir <- withr::local_tempdir()
  .StoppedJob(dir)
  shiny::testServer(.AppDir(), {
    session$setInputs(treeSource = "random", `bayes-logDir` = dir,
                      `bayes-reconnect` = 1L)
    expect_equal(nrow(posterior()$samples), 2L)
  })
})


# Messages the module raises
.Notifications <- function(envir = parent.frame()) {
  seen <- new.env()
  seen$text <- character(0)
  testthat::local_mocked_bindings(
    showNotification = function(ui, ...) seen$text <- c(seen$text, ui),
    .package = "shiny", .env = envir)
  seen
}


test_that("A starting tree with other taxa keeps the previous run's signals", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  dir <- withr::local_tempdir()
  file.create(file.path(dir, "mkp_done.signal"))
  tree <- ape::read.tree(text = "((a,b),c,d);")

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(.GuiData()),
                startTree = shiny::reactive(tree)),
    expr = {
      .RunInputs(session, dir)
      expect_equal(rv$status, "idle")
    }
  )
  expect_true(file.exists(file.path(dir, "mkp_done.signal")))
  expect_equal(calls$n, 0L)
})


test_that("A host's req() in startTree stays silent", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  seen <- .Notifications()
  dir <- withr::local_tempdir()

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(.GuiData()),
                startTree = shiny::reactive(shiny::req(FALSE))),
    expr = .RunInputs(session, dir)
  )
  expect_length(grep("Could not start", seen$text), 0L)
  expect_equal(calls$n, 0L)
})


test_that("Reconnect says why a relative path is refused", {
  .SkipUnlessGui()
  seen <- .Notifications()
  withr::local_options(MkPrime.guiBaseDir = NULL)

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = session$setInputs(logDir = "results", reconnect = 1L)
  )
  expect_match(seen$text, "full path")
})


test_that("A job's rejection of character numbers is not resumed", {
  expect_true(.IsDeterministicError(
    "`neomorphic` indices must be between 1 and 20."))
})


test_that("An earlier run's result does not delay resuming a killed job", {
  .SkipUnlessGui()
  calls <- .FakeLauncher()
  dir <- withr::local_tempdir()
  .StoppedJob(dir, checkpoint = TRUE)
  file.remove(file.path(dir, "mkp_done.signal"))
  file.create(file.path(dir, "mkp_cancel.signal"))

  shiny::testServer(MkBayesianServer,
    args = list(dataset = shiny::reactive(NULL)),
    expr = session$setInputs(logDir = dir, reconnect = 1L)
  )
  expect_equal(calls$n, 1L)
})
