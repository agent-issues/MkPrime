# Writing to a log or tree file that another program has locked (#658).
skip_under_memcheck()

RetryJob <- function(dir, plotEvery = 500L, ...) {
  MkPrimeMCMC(nIter = 1500L, nRuns = 1L, thin = 5L, treeThin = 5L,
              minWarmup = 500L, maxWarmup = 500L, autoTune = FALSE,
              checkEvery = 500L, plotEvery = plotEvery,
              logFile = file.path(dir, "run.log"), maxTime = 60, ...)
}

RetryData <- function() {
  set.seed(1)
  tree <- ape::rtree(8)
  tree$tip.label <- paste0("t", 1:8)
  mat <- matrix(sample(0:1, 8 * 20, TRUE), 8, 20,
                dimnames = list(tree$tip.label, NULL))
  list(tree = tree, pd = MatrixToPhyDat(mat))
}

RetryRun <- function(d, mcmc) {
  allow_warning(RunMkPrime(d$pd, d$tree, mcmc = mcmc), "maxWarmup")
}

expect_all_samples <- function(dir, to) {
  expect_identical(rownames(ReadMkLog(file.path(dir, "run.log"))),
                   as.character(seq.int(505L, to, by = 5L)))
  trees <- readLines(file.path(dir, "run_trees.nwk"))
  expect_length(trees, (to - 500L) / 5L)
  expect_match(trees, "^\\(.*\\); *$")
}

# Stop this process from writing to `file`. Returns a function that lets it.
Block <- function(file) {
  if (.Platform$OS.type != "windows") {
    Sys.chmod(file, "444")
    skip_if(file.access(file, 2L) == 0L, "Root can write to any file")
    return(function() Sys.chmod(file, "644"))
  }
  # Opened as a spreadsheet would: others may read, but not write.
  shell <- Sys.which("powershell")
  skip_if(!nzchar(shell), "No PowerShell")
  held <- tempfile("held")
  release <- tempfile("release")
  script <- tempfile(fileext = ".ps1")
  writeLines(c(
    sprintf("$f = [IO.File]::Open('%s', 'Open', 'Read', 'Read')", file),
    sprintf("Set-Content '%s' held", held),
    # Should the test die, let go after a minute.
    "$end = (Get-Date).AddMinutes(1)",
    sprintf("while (-not (Test-Path '%s') -and (Get-Date) -lt $end) {",
            release),
    "Start-Sleep -Milliseconds 20 }",
    "$f.Close()"
  ), script)
  system2(shell, c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                   shQuote(script)), wait = FALSE)
  for (i in 1:300) {
    if (file.exists(held)) break
    Sys.sleep(0.1)
  }
  skip_if(!file.exists(held), "Could not lock the file")
  function() file.create(release)
}

test_that(".AppendText writes the rest of what an attempt began (#658)", {
  tf <- withr::local_tempfile()
  writeBin(charToRaw("start\n"), tf)
  text <- "one\u00e9\ntwo\nthree\n"
  want <- c(charToRaw("start\n"), charToRaw(enc2native(text)))
  attempts <- 0
  Torn <- function(bytes, file) {
    attempts <<- attempts + 1
    if (attempts == 1) stop("Locked")
    .AppendBytes(head(bytes, 3), file)
    stop("Locked")
  }
  .AppendText(text, tf, waits = rep(0, 20), Write = Torn)
  expect_identical(readBin(tf, "raw", 100), want)

  # Left as it was where nothing can be written.
  Never <- function(bytes, file) stop("Locked")
  expect_error(.AppendText(text, tf, waits = c(0, 0), Write = Never),
               "Could not write to")
  expect_identical(readBin(tf, "raw", 100), want)

  # Another program has replaced the file.
  Replace <- function(bytes, file) writeLines("x", file)
  expect_error(.AppendText(text, tf, waits = c(0, 0), Write = Replace),
               "Could not write to")
  expect_identical(readLines(tf), "x")
})

test_that(".AppendText waits while a file is out of reach (#658)", {
  dir <- withr::local_tempdir()
  tf <- file.path(dir, "run.log")
  away <- file.path(dir, "away")
  writeBin(charToRaw("start\n"), tf)
  text <- "one\ntwo\n"
  skip_if_not_installed("callr")
  ReturnSoon <- function() {
    callr::r_bg(function(from, to) {
      Sys.sleep(0.5)
      file.rename(from, to)
    }, list(away, tf))
  }
  waits <- rep(0.1, 200)
  # Out of reach when the first attempt is made.
  file.rename(tf, away)
  proc <- ReturnSoon()
  .AppendText(text, tf, waits = waits)
  expect_identical(readLines(tf), c("start", "one", "two"))

  # Out of reach as soon as it is written to.
  .AppendText("three\n", tf, waits = waits,
              Write = function(bytes, file) {
                .AppendBytes(bytes, file)
                file.rename(tf, away)
                proc <<- ReturnSoon()
              })
  expect_identical(readLines(tf), c("start", "one", "two", "three"))

  unlink(tf)
  expect_error(.AppendText(text, tf, waits = 0), "Could not write to")
  expect_false(file.exists(tf))
})

test_that("a run waits for a log or tree file that is locked (#658)", {
  d <- RetryData()
  Append <- .AppendBytes
  set.seed(6581)
  for (name in c("run.log", "run_trees.nwk")) {
    dir <- withr::local_tempdir()
    file <- file.path(dir, name)
    Release <- function() NULL
    failed <- 0L
    local_mocked_bindings(.AppendBytes = function(bytes, file) {
      tryCatch(Append(bytes, file), error = function(e) {
        failed <<- failed + 1L
        Release()
        stop(e)
      })
    })
    RetryRun(d, RetryJob(dir, progressFn = function(info) {
      if (info$iter == 1000L) Release <<- Block(file)
    }))
    expect_gte(failed, 1L)
    expect_all_samples(dir, 1500L)
  }
})

test_that("a job stopped by a locked file resumes cleanly (#658)", {
  d <- RetryData()
  Append <- .AppendBytes
  set.seed(6582)
  for (name in c("run.log", "run_trees.nwk")) {
    dir <- withr::local_tempdir()
    full <- FALSE
    local_mocked_bindings(
      .kWriteWaits = c(0, 0),
      .AppendBytes = function(bytes, file) {
        if (!full || basename(file) != name) return(Append(bytes, file))
        # The disk fills part way through a row.
        Append(head(bytes, 5L), file)
        stop("Disk full")
      }
    )
    mcmc <- RetryJob(dir, progressFn = function(info) {
      if (info$iter == 1000L) full <<- TRUE
    })
    expect_error(RetryRun(d, mcmc), name, fixed = TRUE)
    full <- FALSE
    allow_warning(
      ResumeMkPrime(file.path(dir, "run.ckp"), d$pd,
                    mcmc = list(nIter = 2000L, progressFn = NULL)),
      "maxWarmup|incomplete final row"
    )
    expect_all_samples(dir, 2000L)
  }
})

test_that("an interrupt does not checkpoint rows it could not log (#658)", {
  d <- RetryData()
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "run.ckp")
  locked <- FALSE
  Flush <- .FlushBuffer
  local_mocked_bindings(.FlushBuffer = function(...) {
    if (locked) stop("Locked")
    Flush(...)
  })
  Interrupt <- function(info) {
    if (info$iter == 1200L) {
      locked <<- TRUE
      stop(structure(class = c("interrupt", "condition"),
                     list(message = "Stop", call = NULL)))
    }
  }
  expect_logged <- function() {
    locked <<- FALSE
    expect_gte(nrow(ReadMkLog(file.path(dir, "run.log"))),
               readRDS(ckp)$runs[[1]]$saved_idx)
  }
  set.seed(6583)
  allow_warning(
    RetryRun(d, RetryJob(dir, 100L, bufferSize = 1000L,
                         progressFn = Interrupt)),
    "interrupted"
  )
  expect_logged()
  expect_error(allow_warning(
    ResumeMkPrime(ckp, d$pd, mcmc = list(progressFn = Interrupt)),
    "interrupted"
  ), "Locked")
  expect_logged()
  allow_warning(
    ResumeMkPrime(ckp, d$pd, mcmc = list(progressFn = function(info) NULL)),
    "maxWarmup"
  )
  expect_all_samples(dir, 1500L)
})
