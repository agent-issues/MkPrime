# Whose files a job may delete, overwrite or write to: `overwrite = TRUE`
# (#654), locks (#655) and jobs that keep no checkpoint (#591).
skip_under_memcheck()

OwnData <- function() {
  set.seed(1)
  tree <- ape::rtree(8)
  tree$tip.label <- paste0("t", 1:8)
  mat <- matrix(sample(0:1, 8 * 20, TRUE), 8, 20,
                dimnames = list(tree$tip.label, NULL))
  list(tree = tree, pd = MatrixToPhyDat(mat))
}

OwnMcmc <- function(logFile, nIter = 1000L, nCore = 1L, nRuns = 1L, ...) {
  MkPrimeMCMC(nRuns = nRuns, nIter = nIter, thin = 5L, treeThin = 5L,
              minWarmup = 500L, maxWarmup = 500L, autoTune = FALSE,
              checkEvery = 500L, nCore = nCore, logFile = logFile,
              maxTime = 60, ...)
}

OwnRun <- function(d, mcmc, ...) {
  allow_warning(RunMkPrime(d$pd, d$tree, mcmc = mcmc, ...), "maxWarmup")
}

FakeLog <- function(file, n = 5L) {
  writeLines(c("Sample\ta", paste(seq_len(n) * 10L, n, sep = "\t")), file)
}

FakeCkp <- function(file, logFile, logs = logFile, trees = NULL) {
  saveRDS(list(
    mcmc = list(nRuns = length(logs), checkpointFile = file,
                logFile = logFile),
    logFilePaths = logs, treeFilePaths = trees, version = 3L
  ), file)
}

Md5 <- function(files) tools::md5sum(sort(files))
AllFiles <- function(dir) {
  list.files(dir, full.names = TRUE, recursive = TRUE, include.dirs = TRUE)
}
Locks <- function(dir) list.files(dir, "\\.lock", all.files = TRUE)

# A lock as another process would have left it.
FakeLock <- function(file, pid, start, host = .HostName()) {
  lock <- paste0(file, ".lock")
  dir.create(lock)
  writeLines(c(paste("host:", host), "since: 2026-01-02 03:04:05 GMT",
               sprintf("process: %d %.3f", as.integer(pid), start)),
             file.path(lock, "owner"))
  lock
}

# A process that does nothing but stay alive.
Bystander <- function(env = parent.frame()) {
  skip_if_not_installed("callr")
  proc <- callr::r_bg(function() Sys.sleep(120))
  withr::defer(proc$kill(), envir = env)
  proc
}

# --- overwrite = TRUE -------------------------------------------------------

test_that("overwriting leaves logs that no checkpoint claims (#654)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  other <- file.path(dir, c("x_3.log", "x_4.log", "x_trees_3.nwk"))
  FakeLog(other[1])
  FakeLog(other[2])
  writeLines("(a,b,c);", other[3])
  before <- Md5(other)
  set.seed(6541)
  local_mkp_verbosity()
  expect_message(
    expect_no_warning(
      OwnRun(d, OwnMcmc(file.path(dir, "x.log"), nRuns = 2L),
             overwrite = TRUE)
    ),
    "x_3\\.log"
  )
  expect_identical(Md5(other), before)
})

test_that("overwriting clears the files of the job it replaces (#654)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  set.seed(6542)
  OwnRun(d, OwnMcmc(log))
  OwnRun(d, OwnMcmc(log, nRuns = 2L), overwrite = TRUE)
  expect_setequal(list.files(dir),
                  c("x.ckp", "x_1.log", "x_2.log", "x_trees_1.nwk",
                    "x_trees_2.nwk"))
  OwnRun(d, OwnMcmc(log), overwrite = TRUE)
  expect_setequal(list.files(dir), c("x.ckp", "x.log", "x_trees.nwk"))
})

test_that("overwriting spares files another checkpoint claims (#654)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  logs <- .LogFilePaths(log, 3L)
  for (f in logs) FakeLog(f)
  FakeCkp(file.path(dir, "x.ckp"), log, logs)
  # The third is now a job of its own, and its checkpoint is no run's.
  FakeCkp(file.path(dir, "x_3.ckp"), logs[3])
  # A checkpoint from one of the old job's own workers.
  FakeCkp(file.path(dir, "x_2.ckp"), log, logs[2])
  ck <- readRDS(file.path(dir, "x_2.ckp"))
  ck$mcmc$checkpointFile <- file.path(dir, "x.ckp")
  ck$mcmc$nRuns <- 3L
  saveRDS(ck, file.path(dir, "x_2.ckp"))
  other <- file.path(dir, c("x_3.log", "x_3.ckp"))
  before <- Md5(other)
  set.seed(6543)
  OwnRun(d, OwnMcmc(log), overwrite = TRUE)
  expect_identical(Md5(other), before)
  expect_setequal(list.files(dir),
                  c("x.ckp", "x.log", "x_trees.nwk", "x_3.log", "x_3.ckp"))
})

test_that("overwriting a copied job leaves the original alone (#654)", {
  d <- OwnData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  copy <- file.path(root, "copy")
  dir.create(orig)
  dir.create(copy)
  set.seed(6544)
  OwnRun(d, OwnMcmc(file.path(orig, "x.log"), nRuns = 2L))
  file.copy(AllFiles(orig), copy)
  before <- Md5(AllFiles(orig))
  OwnRun(d, OwnMcmc(file.path(copy, "x.log")), overwrite = TRUE)
  expect_identical(Md5(AllFiles(orig)), before)
})

test_that("overwriting refuses results that are evidently others' (#654)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  Refused <- function(match, ...) {
    before <- Md5(AllFiles(dir))
    expect_error(OwnRun(d, OwnMcmc(log, ...), overwrite = TRUE), match)
    expect_identical(Md5(AllFiles(dir)), before)
  }
  # The log of a job `x_1` that kept no checkpoint.
  one <- file.path(dir, "x_1.log")
  FakeLog(one)
  Refused("x_1\\.log.*x_2\\.log", nRuns = 2L)

  # A job on this log that has a checkpoint of another name.
  unlink(one)
  FakeLog(log)
  FakeCkp(file.path(dir, "x.ckp"), log)
  Refused("checkpoints to .*x\\.ckp",
          checkpointFile = file.path(dir, "y.ckp"))
  set.seed(6545)
  expect_no_error(OwnRun(d, OwnMcmc(log), overwrite = TRUE))
})

test_that("a call that fails leaves the job it would replace (#654)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  FakeLog(log)
  FakeCkp(file.path(dir, "x.ckp"), log, .LogFilePaths(log, 2L))
  for (i in 1:2) {
    FakeCkp(file.path(dir, paste0("x_", i, ".ckp")), log)
  }
  before <- Md5(AllFiles(dir))
  expect_error(OwnRun(d, OwnMcmc(log, nRuns = 2L), overwrite = TRUE,
                      initValues = list(nonsense = 1)))
  expect_identical(Md5(AllFiles(dir)), before)
})

test_that("RunMkPrime() checks a saved `mcmc` for shared files (#653)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  mcmc <- OwnMcmc(file.path(dir, "rep.log"), nRuns = 2L)
  one <- file.path(dir, "rep_1.log")
  FakeLog(one)
  FakeCkp(file.path(dir, "rep_1.ckp"), one)
  before <- Md5(AllFiles(dir))
  for (overwrite in c(FALSE, TRUE)) {
    expect_error(OwnRun(d, mcmc, overwrite = overwrite), "another job's")
  }
  # A run's checkpoint is as much at risk where the user names the job's.
  mcmc <- OwnMcmc(file.path(dir, "new.log"), nRuns = 2L,
                  checkpointFile = file.path(dir, "rep.ckp"))
  expect_error(OwnRun(d, mcmc, overwrite = TRUE), "rep_1\\.ckp")
  expect_identical(Md5(AllFiles(dir)), before)
})

test_that("parallel runs spare checkpoints that are not a run's (#654)", {
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "x.ckp")
  one <- file.path(dir, "x_1.ckp")
  Write <- function(nRuns = 2L, checkpointFile = ckp, runs = list(1)) {
    mcmc <- list(nRuns = nRuns, checkpointFile = checkpointFile)
    saveRDS(list(mcmc = mcmc, runs = runs), one)
  }
  Refuse <- function(nCore = 2L) {
    .RefuseTakenRunCkps(list(nRuns = 2L, nCore = nCore, checkpointFile = ckp))
  }
  expect_no_error(Refuse())
  Write()
  expect_no_error(Refuse())
  # Another job's; one job's under another name; copies of a job's own.
  Write(checkpointFile = one)
  expect_error(Refuse(), "x_1\\.ckp")
  expect_no_error(Refuse(1L))
  Write(nRuns = 1L)
  expect_error(Refuse(), "x_1\\.ckp")
  Write(runs = list(1, 2))
  expect_error(Refuse(), "x_1\\.ckp")

  d <- OwnData()
  before <- Md5(AllFiles(dir))
  expect_error(OwnRun(d, OwnMcmc(NULL, checkpointFile = ckp, nRuns = 2L,
                                 nCore = 2L), overwrite = TRUE), "x_1\\.ckp")
  expect_identical(Md5(AllFiles(dir)), before)
})

test_that("checkpoints whose names differ do not share a log", {
  logs <- .CkpLogFile(c("beta0.5", "beta0.7", "a.b.ckp", "job.rds"))
  expect_identical(logs, paste0(c("beta0.5", "beta0.7", "a.b", "job"),
                                "_mkp_run.log"))
})

# --- Locks ------------------------------------------------------------------

test_that("a lock admits one process at a time (#655)", {
  dir <- withr::local_tempdir()
  file <- file.path(dir, "x.log")
  first <- .NewLocks()
  .Lock(file, first)
  second <- .NewLocks()
  expect_error(.Lock(file, second), "This R session")
  # Nor does giving up release what was never held.
  .Unlock(second)
  expect_identical(Locks(dir), "x.log.lock")
  .Unlock(first)
  expect_identical(Locks(dir), character(0))
  .Lock(file, second)
  .Unlock(second)
})

test_that("a lock outlives neither its process nor its computer (#655)", {
  local_mkp_verbosity()
  dir <- withr::local_tempdir()
  file <- file.path(dir, "x.log")
  locks <- .NewLocks()
  withr::defer(.Unlock(locks))
  other <- Bystander()
  start <- .ProcessStart(other$get_pid())

  lock <- FakeLock(file, other$get_pid(), start)
  before <- Md5(file.path(lock, "owner"))
  err <- expect_error(.Lock(file, locks), "x\\.log\\.lock")
  expect_match(conditionMessage(err), as.character(other$get_pid()))
  .Unlock(locks)
  expect_identical(Md5(file.path(lock, "owner")), before)

  # Its process ID has since been given to another.
  unlink(lock, recursive = TRUE)
  FakeLock(file, other$get_pid(), start - 3600)
  expect_message(.Lock(file, locks), "Replaced the lock")
  expect_match(readLines(file.path(lock, "owner")),
               paste("process:", Sys.getpid()), all = FALSE)
  .Unlock(locks)

  FakeLock(file, other$get_pid(), start)
  other$kill()
  other$wait(5000)
  expect_message(.Lock(file, locks), "Replaced the lock")
  .Unlock(locks)
  expect_identical(list.files(dir), character(0))

  # That a process has ended cannot be seen from another computer.
  lock <- FakeLock(file, other$get_pid(), start, host = "node{17}")
  err <- expect_error(.Lock(file, locks), "node\\{17\\}")
  expect_match(conditionMessage(err), "x\\.log\\.lock")
  unlink(lock, recursive = TRUE)

  # Its owner was killed before it could say who it was.
  dir.create(lock)
  expect_error(.Lock(file, locks), "does not say")
})

test_that("two processes cannot both replace an abandoned lock (#655)", {
  dir <- withr::local_tempdir()
  file <- file.path(dir, "x.log")
  locks <- .NewLocks()
  withr::defer(.Unlock(locks))
  lock <- FakeLock(file, Sys.getpid(), 1)
  before <- Md5(file.path(lock, "owner"))

  # Between our finding the lock and moving it, another process replaced it.
  Read <- .ReadOwner
  with_mocked_bindings(
    expect_error(.Lock(file, locks), "Process 1 on elsewhere"),
    .ReadOwner = function(path, ...) {
      owner <- Read(path, ...)
      if (!endsWith(path, ".lock")) {
        owner$host <- "elsewhere"
        owner$pid <- 1L
      }
      owner
    }
  )
  expect_identical(Md5(file.path(lock, "owner")), before)

  # It cannot be moved.
  aside <- paste0(lock, ".", Sys.getpid())
  dir.create(aside)
  file.create(file.path(aside, "owner"))
  expect_error(.Lock(file, locks), "Another process may be writing")
  expect_identical(Md5(file.path(lock, "owner")), before)
  unlink(aside, recursive = TRUE)
  expect_no_error(.Lock(file, locks))
})

test_that("a lock that this session left behind is replaced (#655)", {
  dir <- withr::local_tempdir()
  file <- file.path(dir, "x.log")
  locks <- .NewLocks()
  withr::defer(.Unlock(locks))
  FakeLock(file, Sys.getpid(), .ProcessStart(Sys.getpid()))
  expect_no_error(.Lock(file, locks))

  # A job goes ahead where no lock can be made.
  expect_warning(.Lock(file.path(dir, "none", "x.log"), locks),
                 "Could not create the lock")
})

test_that(".ProcessStart() tells ended processes from unreadable ones", {
  start <- .ProcessStart(Sys.getpid())
  # Linux records when it booted to the second.
  expect_lt(abs(start - as.numeric(ps::ps_create_time())), 2)
  with_mocked_bindings(
    expect_identical(.ProcessStart(1L), NA_real_),
    ps_handle = function(...) stop("Access denied"), .package = "ps"
  )
  # Taken to be the owner, for want of evidence.
  expect_true(.OwnerAlive(list(pid = Sys.getpid(), start = NA)))
  expect_identical(.ProcessStart(NA), NA_real_)

  ended <- Bystander()
  ended$kill()
  ended$wait(5000)
  expect_null(.ProcessStart(ended$get_pid()))

  skip_on_os("windows")
  # Another user's process, where /proc hides those.
  with_mocked_bindings(
    expect_identical(.ProcessStart(Sys.getpid()), NA_real_),
    ps_handle = function(...) {
      stop(errorCondition("No such file or directory", class = "os_error"))
    },
    .package = "ps"
  )
})

test_that("a process that its parent has not cleared away has ended (#655)", {
  skip_on_os("windows")
  skip_if_not_installed("processx")
  # `sleep` takes the shell's place, and never asks after the shell's child.
  parent <- processx::process$new(
    "sh", c("-c", "sleep 0.2 & echo $!; exec sleep 60"), stdout = "|"
  )
  withr::defer(parent$kill())
  parent$poll_io(5000)
  zombie <- as.integer(parent$read_output_lines(n = 1))
  Status <- function() ps::ps_status(ps::ps_handle(zombie))
  for (i in 1:50) if (Status() == "zombie") break else Sys.sleep(0.1)
  expect_identical(Status(), "zombie")
  expect_null(.ProcessStart(zombie))
})

test_that("a computer's sleep does not change when a process started (#655)", {
  start <- .ProcessStart(Sys.getpid())
  Later <- function(t) {
    force(t)
    function(...) t + 3600
  }
  skip_if_not(file.exists("/proc/stat"))
  with_mocked_bindings(
    expect_equal(.ProcessStart(Sys.getpid()), start, tolerance = 1e-12),
    ps_create_time = Later(ps::ps_create_time()),
    ps_boot_time = Later(ps::ps_boot_time()),
    .package = "ps"
  )
})

test_that(".BootShift() needs the kernel's record of when it booted (#655)", {
  stat <- withr::local_tempfile()
  expect_identical(.BootShift(stat), 0)
  writeLines("cpu 1 2 3", stat)
  expect_identical(.BootShift(stat), 0)
  writeLines(c("cpu 1 2 3", "btime 1000", "processes 9"), stat)
  expect_equal(.BootShift(stat), 1000 - as.numeric(ps::ps_boot_time()))
})

test_that("a lock waits for the workers of a session that was killed (#655)", {
  dir <- withr::local_tempdir()
  file <- file.path(dir, "x.log")
  locks <- .NewLocks()
  withr::defer(.Unlock(locks))
  dead <- Bystander()
  worker <- Bystander()
  deadStart <- .ProcessStart(dead$get_pid())
  dead$kill()
  dead$wait(5000)
  lock <- FakeLock(file, dead$get_pid(), deadStart)
  cat(sprintf("process: %d %.3f\n", worker$get_pid(),
              .ProcessStart(worker$get_pid())),
      file = file.path(lock, "owner"), append = TRUE)
  expect_error(.Lock(file, locks), "worker")
  worker$kill()
  worker$wait(5000)
  expect_no_error(.Lock(file, locks))
})

test_that("a job that is running cannot be started again (#655)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  ckp <- file.path(dir, "x.ckp")
  seen <- new.env()
  Probe <- function(expr) tryCatch(expr, error = conditionMessage)
  # By iteration 1500, samples to 1000 have been logged.
  mcmc <- OwnMcmc(log, 1500L, plotEvery = 500L, progressFn = function(i) {
    if (i$iter != 1500L) return()
    seen$locks <- Locks(dir)
    before <- Md5(c(log, ckp))
    # Were it to go ahead, a resume should not call this function again.
    quiet <- function(i) NULL
    seen$again <- Probe(OwnRun(d, OwnMcmc(log, progressFn = quiet)))
    seen$resume <- Probe(ResumeMkPrime(ckp, d$pd,
                                       mcmc = list(progressFn = quiet)))
    seen$over <- Probe(OwnRun(d, OwnMcmc(log), overwrite = TRUE))
    # The same log, under a checkpoint of another name.
    seen$renamed <- Probe(OwnRun(d, OwnMcmc(
      log, checkpointFile = file.path(dir, "y.ckp"), treeFile = FALSE
    ), overwrite = TRUE))
    seen$same <- identical(Md5(c(log, ckp)), before)
    seen$recovered <- MkPrimeRecover(log)
  })
  set.seed(6551)
  res <- OwnRun(d, mcmc)
  expect_setequal(seen$locks,
                  c("x.log.lock", "x.ckp.lock", "x_trees.nwk.lock"))
  for (call in c("again", "resume", "over", "renamed")) {
    expect_match(seen[[call]], "Another process may be writing")
  }
  expect_true(seen$same)
  # Recovery only reads.
  expect_s3_class(seen$recovered, "MkPosterior")

  expect_equal(res$nSamples, 200L)
  expect_identical(rownames(ReadMkLog(log)), as.character(seq(505, 1500, 5)))
  expect_setequal(list.files(dir), c("x.log", "x.ckp", "x_trees.nwk"))
  # The locks are gone, so the job can go on.
  allow_warning(ResumeMkPrime(ckp, d$pd, mcmc = list(nIter = 2000L)),
                "maxWarmup")
  expect_identical(Locks(dir), character(0))
})

test_that("a live job's files are safe from jobs that share only some (#655)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  seen <- new.env()
  mcmc <- OwnMcmc(log, 1500L, nRuns = 2L, plotEvery = 500L,
                  progressFn = function(i) {
    if (i$iter != 1500L) return()
    before <- Md5(list.files(dir, full.names = TRUE, pattern = "[a-z0-9]$"))
    Refused <- function(...) {
      tryCatch(OwnRun(d, OwnMcmc(..., progressFn = function(i) NULL),
                      overwrite = TRUE),
               error = conditionMessage)
    }
    # One that is to keep no checkpoint, and another number of runs.
    seen$noCkp <- Refused(log, checkpointFile = FALSE)
    # One that names this job's trees as its own.
    seen$trees <- Refused(file.path(dir, "y.log"),
                          treeFile = file.path(dir, "x_trees_1.nwk"))
    after <- Md5(list.files(dir, full.names = TRUE, pattern = "[a-z0-9]$"))
    seen$same <- c(seen$same, identical(after, before))
  })
  set.seed(6555)
  OwnRun(d, mcmc)
  expect_match(seen$noCkp, "Another process may be writing")
  expect_match(seen$trees, "Another process may be writing")
  expect_identical(unique(seen$same), TRUE)
  expect_identical(Locks(dir), character(0))
})

test_that("extra files of the old job are locked before any goes (#655)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  logs <- .LogFilePaths(log, 3L)
  for (f in logs) FakeLog(f)
  FakeCkp(file.path(dir, "x.ckp"), log, logs)
  other <- Bystander()
  lock <- FakeLock(logs[3], other$get_pid(), .ProcessStart(other$get_pid()))
  before <- Md5(list.files(dir, "(log|ckp)$", full.names = TRUE))
  expect_error(OwnRun(d, OwnMcmc(log, checkpointFile = FALSE),
                      overwrite = TRUE), "x_3\\.log\\.lock")
  expect_identical(Locks(dir), "x_3.log.lock")
  expect_identical(Md5(list.files(dir, "(log|ckp)$", full.names = TRUE)),
                   before)
})

test_that("a lock knows its owner and file by any name (#655)", {
  local_mkp_verbosity()
  dir <- withr::local_tempdir()
  file <- file.path(normalizePath(dir, "/"), "x.log")
  locks <- .NewLocks()
  .Lock(file, locks)
  dir.create(file.path(dir, "sub"))
  expect_no_message(.Lock(file.path(dir, "sub", "..", "x.log"), locks))
  expect_length(locks$paths, 1L)
  # Nor is a lock lost to a session by its computer being renamed.
  owner <- file.path(paste0(file, ".lock"), "owner")
  writeLines(sub("^host: .*", "host: renamed", readLines(owner)), owner)
  .Unlock(locks)
  expect_identical(Locks(dir), character(0))
})

test_that("locks are released by errors and interrupts (#655)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  Stopper <- function(condition) {
    OwnMcmc(log, 1500L, plotEvery = 500L, progressFn = function(i) {
      if (i$iter == 1000L) stop(condition)
    })
  }
  set.seed(6552)
  expect_error(OwnRun(d, Stopper(simpleError("Boom"))), "Boom")
  expect_identical(Locks(dir), character(0))
  interrupt <- structure(class = c("interrupt", "condition"),
                         list(message = "Stop", call = NULL))
  allow_warning(OwnRun(d, Stopper(interrupt), overwrite = TRUE), "interrupted")
  expect_identical(Locks(dir), character(0))
  allow_warning(OwnRun(d, Stopper(interrupt)), "interrupted")
  expect_identical(Locks(dir), character(0))
})

test_that("a job that names no files leaves no lock (#655)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  seen <- new.env()
  Look <- function(i) {
    seen$files <- list.files(dir, all.files = TRUE, no.. = TRUE)
  }
  set.seed(6553)
  OwnRun(d, OwnMcmc(NULL, plotEvery = 500L, progressFn = Look))
  expect_identical(seen$files, character(0))

  # Only what is named is locked.
  OwnRun(d, OwnMcmc(NULL, treeFile = "my.nwk", plotEvery = 500L,
                    progressFn = Look))
  expect_setequal(seen$files, c("my.nwk", "my.nwk.lock"))
  OwnRun(d, OwnMcmc(NULL, checkpointFile = "c.ckp", plotEvery = 500L,
                    progressFn = Look))
  expect_setequal(setdiff(seen$files, "my.nwk"),
                  c("c.ckp", "c.ckp.lock", "c_mkp_run.log",
                    "c_mkp_run.log.lock"))
  expect_identical(Locks(dir), character(0))
})

test_that("a parallel job's locks name its workers (#655)", {
  skip_without_workers()
  local_time_limit(120)
  d <- OwnData()
  dir <- withr::local_tempdir()
  seen <- new.env()
  parent <- Sys.getpid()
  mcmc <- OwnMcmc(
    file.path(dir, "x.log"), 20000L, nCore = 2L, nRuns = 2L, pollInterval = 1L,
    progressFn = function(i) {
      # Workers are sent a copy of this function.
      if (Sys.getpid() != parent) return()
      seen$locks <- Locks(dir)
      seen$owner <- .ReadOwner(file.path(dir, "x_1.log.lock"))
    }
  )
  set.seed(6554)
  OwnRun(d, mcmc)
  files <- c("x.ckp", "x_1.ckp", "x_2.ckp", "x_1.log", "x_2.log",
             "x_trees_1.nwk", "x_trees_2.nwk")
  expect_setequal(seen$locks, paste0(files, ".lock"))
  expect_identical(seen$owner$pid[1], Sys.getpid())
  expect_length(unique(seen$owner$pid), 3L)
  expect_identical(Locks(dir), character(0))
})

# --- checkpointFile = FALSE -------------------------------------------------

test_that("checkpointFile = FALSE writes none, and spares old logs (#591)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  NoCkp <- function(nIter = 1000L) {
    OwnMcmc(log, nIter, checkpointFile = FALSE)
  }
  set.seed(5911)
  OwnRun(d, NoCkp())
  files <- file.path(dir, c("x.log", "x_trees.nwk"))
  expect_setequal(AllFiles(dir), files)

  before <- Md5(files)
  expect_error(OwnRun(d, NoCkp(750L)), "x\\.log.*overwrite = TRUE")
  # A log whose checkpoint is lost is treated alike.
  expect_error(OwnRun(d, OwnMcmc(log, 750L)), "x\\.log.*overwrite = TRUE")
  expect_identical(Md5(AllFiles(dir)), before)

  res <- OwnRun(d, NoCkp(750L), overwrite = TRUE)
  expect_equal(nrow(ReadMkLog(log)), 50L)
  expect_setequal(AllFiles(dir), files)
})

test_that("a job without a checkpoint does not inherit one (#591)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "x.log")
  set.seed(5912)
  OwnRun(d, OwnMcmc(log))
  before <- Md5(AllFiles(dir))
  noCkp <- OwnMcmc(log, 750L, checkpointFile = FALSE)
  expect_error(OwnRun(d, noCkp), "ResumeMkPrime")
  expect_identical(Md5(AllFiles(dir)), before)
  # Left in place, the old checkpoint would resume over the new log.
  OwnRun(d, noCkp, overwrite = TRUE)
  expect_setequal(list.files(dir), c("x.log", "x_trees.nwk"))

  # Unless it is another job's.
  other <- file.path(dir, "x.ckp")
  FakeCkp(other, file.path(dir, "x.5"))
  before <- Md5(other)
  OwnRun(d, noCkp, overwrite = TRUE)
  expect_identical(Md5(other), before)
})

test_that("a log named after the fact still brings a checkpoint (#591)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  mcmc <- OwnMcmc(NULL)
  mcmc$logFile <- file.path(dir, "x.log")
  set.seed(5915)
  OwnRun(d, mcmc)
  expect_setequal(list.files(dir), c("x.log", "x.ckp"))
  mcmc$nIter <- 1500L
  expect_equal(OwnRun(d, mcmc)$nSamples, 200L)
})

test_that("an interrupted job without a checkpoint is recovered (#591)", {
  d <- OwnData()
  dir <- withr::local_tempdir()
  mcmc <- OwnMcmc(
    file.path(dir, "x.log"), 2000L, checkpointFile = FALSE,
    plotEvery = 500L, progressFn = function(i) {
      if (i$iter == 1500L) {
        stop(structure(class = c("interrupt", "condition"),
                       list(message = "Stop", call = NULL)))
      }
    }
  )
  set.seed(5913)
  allow_warning(OwnRun(d, mcmc), "interrupted")
  expect_setequal(list.files(dir), c("x.log", "x_trees.nwk"))
  rec <- MkPrimeRecover()
  expect_gte(rec$nSamples, 100L)
  expect_length(rec$trees, rec$nSamples)
})

test_that("parallel jobs run without a checkpoint (#591)", {
  skip_without_workers()
  local_time_limit(120)
  d <- OwnData()
  dir <- withr::local_tempdir()
  set.seed(5914)
  res <- OwnRun(d, OwnMcmc(file.path(dir, "x.log"), nCore = 2L, nRuns = 2L,
                           pollInterval = 1L, checkpointFile = FALSE))
  expect_setequal(list.files(dir), c("x_1.log", "x_2.log", "x_trees_1.nwk",
                                     "x_trees_2.nwk"))
  expect_equal(res$nSamples, 200L)
  expect_length(res$trees, 200L)
})
