# Which files a resume reads and writes: copied or moved checkpoints (#586),
# lost files (#588) and rewinding to the checkpoint (#676, #590).
skip_under_memcheck()

ResumeData <- function() {
  set.seed(1)
  tree <- ape::rtree(8)
  tree$tip.label <- paste0("t", 1:8)
  mat <- matrix(sample(0:1, 8 * 20, TRUE), 8, 20,
                dimnames = list(tree$tip.label, NULL))
  list(tree = tree, pd = MatrixToPhyDat(mat))
}

# 100 rows and 100 trees per run by iteration 1000.
JobMcmc <- function(dir, nIter = 1000L, ...) {
  MkPrimeMCMC(nIter = nIter, thin = 5L, treeThin = 5L, minWarmup = 500L,
              maxWarmup = 500L, autoTune = FALSE, checkEvery = 500L,
              logFile = file.path(dir, "run.log"), maxTime = 60, ...)
}

StartJob <- function(d, dir, ...) {
  allow_warning(RunMkPrime(d$pd, d$tree, mcmc = JobMcmc(dir, ...)),
                "maxWarmup")
  file.path(dir, "run.ckp")
}

Resume <- function(ckp, d, nIter) {
  allow_warning(ResumeMkPrime(ckp, d$pd, mcmc = list(nIter = nIter)),
                "maxWarmup")
}

LogIters <- function(logFile) as.integer(rownames(ReadMkLog(logFile)))

NTrees <- function(treeFile) length(readLines(treeFile))

Snapshot <- function(dir) tools::md5sum(list.files(dir, full.names = TRUE))

CopyFiles <- function(from, to, pattern = NULL) {
  dir.create(to)
  file.copy(list.files(from, pattern, full.names = TRUE), to)
  file.path(to, "run.ckp")
}

test_that("resuming a copied checkpoint leaves the original run alone (#586)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  dir.create(orig)
  set.seed(2)
  ckp <- StartJob(d, orig, nRuns = 1L)
  backup <- file.path(root, "backup")
  copied <- CopyFiles(orig, backup)
  Resume(ckp, d, 1500L)
  before <- Snapshot(orig)

  res <- Resume(copied, d, 2000L)
  expect_identical(Snapshot(orig), before)
  log <- file.path(backup, "run.log")
  expect_identical(LogIters(log), seq.int(505L, 2000L, by = 5L))
  expect_identical(NTrees(file.path(backup, "run_trees.nwk")), 300L)
  expect_length(res$trees, 300L)
  expect_identical(basename(dirname(res$logFile)), "backup")

  # The copy is now a run in its own right.
  ck <- readRDS(copied)
  recorded <- c(ck$logFilePaths, ck$treeFilePaths, ck$mcmc$logFile,
                ck$mcmc$treeFile, ck$mcmc$checkpointFile)
  expect_setequal(basename(dirname(recorded)), "backup")
})

test_that("RunMkPrime() on a copied checkpoint resumes the copy (#586)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  dir.create(orig)
  set.seed(3)
  StartJob(d, orig, nRuns = 2L, nCore = 1L)
  backup <- file.path(root, "backup")
  CopyFiles(orig, backup)
  before <- Snapshot(orig)

  # The caller names the copy's own paths, so there is no conflict to report.
  expect_no_warning(
    allow_warning(
      RunMkPrime(d$pd, d$tree,
                 mcmc = JobMcmc(backup, 1500L, nRuns = 2L, nCore = 1L)),
      "maxWarmup"
    ),
    message = "keeps the checkpoint"
  )
  expect_identical(Snapshot(orig), before)
  for (i in 1:2) {
    expect_identical(
      LogIters(file.path(backup, paste0("run_", i, ".log"))),
      seq.int(505L, 1500L, by = 5L)
    )
    expect_identical(
      NTrees(file.path(backup, paste0("run_trees_", i, ".nwk"))), 200L
    )
  }
})

test_that("a copied job that named only a checkpoint keeps its samples", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  dir.create(orig)
  set.seed(11)
  mcmc <- MkPrimeMCMC(nRuns = 1L, nIter = 1000L, thin = 5L, minWarmup = 500L,
                      maxWarmup = 500L, autoTune = FALSE, maxTime = 60,
                      checkpointFile = file.path(orig, "run.ckp"))
  first <- allow_warning(RunMkPrime(d$pd, d$tree, mcmc = mcmc), "maxWarmup")
  res <- Resume(CopyFiles(orig, file.path(root, "backup")), d, 1500L)
  expect_equal(res$samples[1:100, ], first$samples, ignore_attr = TRUE)
  expect_equal(nrow(res$samples), 200L)
})

test_that("a checkpoint copied without its files is refused (#586)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  dir.create(orig)
  set.seed(4)
  StartJob(d, orig, nRuns = 2L, nCore = 1L)
  before <- Snapshot(orig)
  backup <- file.path(root, "backup")
  copied <- CopyFiles(orig, backup, "\\.ckp$")

  expect_error(Resume(copied, d, 1500L), "run_1\\.log")
  expect_error(Resume(copied, d, 1500L), "run_trees_2\\.nwk")
  expect_error(
    RunMkPrime(d$pd, d$tree, mcmc = JobMcmc(backup, nRuns = 2L, nCore = 1L)),
    "run_1\\.log"
  )
  file.copy(file.path(orig, c("run_1.log", "run_2.log")), backup)
  expect_error(Resume(copied, d, 1500L), "run_trees_1\\.nwk")
  expect_identical(Snapshot(orig), before)
})

test_that("a checkpoint copied within its directory is refused (#586)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  set.seed(5)
  ckp <- StartJob(d, dir, nRuns = 1L)
  copied <- file.path(dir, "run-backup.ckp")
  file.copy(ckp, copied)
  before <- Snapshot(dir)
  expect_error(Resume(copied, d, 1500L), "belong")
  expect_identical(Snapshot(dir), before)
})

test_that("a copy does not take over a log the user did not name (#586)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  dir.create(orig)
  ckp <- file.path(orig, "run.ckp")
  set.seed(14)
  allow_warning(
    RunMkPrime(d$pd, d$tree, mcmc = MkPrimeMCMC(
      nRuns = 1L, nIter = 1000L, thin = 5L, minWarmup = 500L, maxWarmup = 500L,
      autoTune = FALSE, checkEvery = 500L, checkpointFile = ckp, maxTime = 60
    )),
    "maxWarmup"
  )
  snapshot <- file.path(orig, "snapshot.ckp")
  file.copy(ckp, snapshot)
  before <- Snapshot(orig)
  expect_error(Resume(snapshot, d, 1500L), "run_mkp_run\\.log")

  res <- Resume(CopyFiles(orig, file.path(root, "backup")), d, 1500L)
  expect_identical(nrow(res$samples), 200L)
  expect_identical(Snapshot(orig), before)
})

test_that("a renamed checkpoint does not take over the files beside it (#586)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  live <- file.path(root, "live")
  dir.create(live)
  set.seed(12)
  ckp <- StartJob(d, live, nRuns = 1L)
  file.copy(ckp, file.path(live, "early.ckp"))
  Resume(ckp, d, 1500L)

  # The recorded paths no longer lead to the run that `early.ckp` came from.
  moved <- file.path(root, "moved")
  file.rename(live, moved)
  early <- file.path(moved, "early.ckp")
  before <- Snapshot(moved)
  expect_error(Resume(early, d, 1100L), "run\\.ckp")
  expect_identical(Snapshot(moved), before)

  # Nor do relative paths, unless resolved where the run started.
  ck <- readRDS(early)
  ck$logFilePaths <- ck$mcmc$logFile <- "run.log"
  ck$treeFilePaths <- ck$mcmc$treeFile <- "run_trees.nwk"
  ck$mcmc$checkpointFile <- "run.ckp"
  saveRDS(ck, early)
  before <- Snapshot(moved)
  withr::with_dir(root, expect_error(Resume(early, d, 1100L), "run\\.ckp"))
  expect_identical(Snapshot(moved), before)
})

test_that("a relative checkpoint path does not hide a copy (#586)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  dir.create(orig)
  set.seed(13)
  ckp <- StartJob(d, orig, nRuns = 1L)
  # As older jobs recorded a relative `checkpointFile`, absolute `logFile`.
  ck <- readRDS(ckp)
  ck$mcmc$checkpointFile <- "run.ckp"
  saveRDS(ck, ckp)
  copied <- CopyFiles(orig, file.path(root, "backup"))
  alone <- CopyFiles(orig, file.path(root, "alone"), "\\.ckp$")
  before <- Snapshot(orig)

  expect_error(Resume(alone, d, 1500L), "may be a copy.*run\\.log")
  Resume(copied, d, 1500L)
  expect_identical(NTrees(file.path(root, "backup", "run_trees.nwk")), 200L)
  expect_identical(Snapshot(orig), before)

  # In place, the paths agree.
  Resume(ckp, d, 1500L)
  expect_identical(NTrees(file.path(orig, "run_trees.nwk")), 200L)

  # Files that are nowhere to be found are lost, not another run's.
  unlink(file.path(root, "orig"), recursive = TRUE)
  expect_warning(Resume(alone, d, 1500L), "previous samples unavailable")
})

test_that("a moved run resumes where it now is (#586)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  old <- file.path(root, "old")
  new <- file.path(root, "new")
  dir.create(old)
  set.seed(6)
  StartJob(d, old, nRuns = 1L)
  file.rename(old, new)

  Resume(file.path(new, "run.ckp"), d, 1500L)
  expect_false(dir.exists(old))
  expect_identical(LogIters(file.path(new, "run.log")),
                   seq.int(505L, 1500L, by = 5L))

  # The directory it left has been recreated.
  file.rename(new, old)
  dir.create(new)
  res <- Resume(file.path(old, "run.ckp"), d, 2000L)
  expect_length(list.files(new), 0L)
  expect_equal(res$nSamples, 300L)
  expect_length(res$trees, 300L)
})

test_that("another spelling of a checkpoint's path is not a move (#586)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "sub"))
  set.seed(7)
  ckp <- StartJob(d, dir, nRuns = 1L)
  spellings <- c(file.path(dir, "sub", "..", "run.ckp"),
                 file.path(dir, ".", "run.ckp"))
  if (.Platform$OS.type == "windows") {
    spellings <- c(spellings, toupper(ckp), chartr("/", "\\", ckp))
  }
  nIter <- 1000L
  for (path in spellings) {
    nIter <- nIter + 100L
    Resume(path, d, nIter)
    expect_identical(LogIters(file.path(dir, "run.log")),
                     seq.int(505L, nIter, by = 5L))
  }
  withr::with_dir(dir, Resume("run.ckp", d, nIter + 100L))
  expect_identical(max(LogIters(file.path(dir, "run.log"))), nIter + 100L)

  expect_no_warning(.ResumeMcmc(
    list(logFile = file.path(dir, "run.log")),
    list(logFile = file.path(dir, "sub", "..", "run.log"))
  ))
})

test_that(".RebaseCheckpoint() keeps a run's layout below its checkpoint", {
  dir <- normalizePath(withr::local_tempdir(), "/")
  new <- file.path(dir, "new")
  dir.create(file.path(new, "logs"), recursive = TRUE)
  files <- file.path(new, c("run.ckp", "logs/run.log", "run.nwk"))
  file.create(files)
  # Recorded on another system, with a tree file outside the run's directory.
  ck <- list(
    mcmc = list(nRuns = 1L, checkpointFile = "Q:\\old\\run.ckp",
                logFile = "Q:\\old\\logs\\run.log", treeFile = "/x/run.nwk"),
    logFilePaths = "Q:\\old\\logs\\run.log", treeFilePaths = "/x/run.nwk",
    runs = list(list(log_path = "Q:\\old\\logs\\run.log",
                     tree_path = "/x/run.nwk"))
  )
  moved <- .RebaseCheckpoint(ck, files[1], dir)
  expect_identical(
    unlist(moved$mcmc[c("checkpointFile", "logFile", "treeFile")],
           use.names = FALSE),
    files
  )
  expect_identical(moved$logFilePaths, files[2])
  expect_identical(moved$treeFilePaths, files[3])
  expect_identical(moved$runs[[1]]$log_path, files[2])
  expect_identical(moved$runs[[1]]$tree_path, files[3])

  # A checkpoint that records no path of its own cannot be told to have moved.
  ck$mcmc$checkpointFile <- NULL
  expect_identical(.RebaseCheckpoint(ck, files[1], dir), ck)
})

test_that("a resume without its log leaves the tree file alone (#588)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  set.seed(8)
  ckp <- StartJob(d, dir, nRuns = 2L, nCore = 1L)
  unlink(file.path(dir, "run_1.log"))
  trees <- file.path(dir, "run_trees_1.nwk")
  before <- readLines(trees)

  expect_warning(res <- Resume(ckp, d, 1500L), "tree files are kept")
  expect_identical(readLines(trees), before)
  expect_identical(NTrees(file.path(dir, "run_trees_2.nwk")), 200L)
  expect_length(res$trees, 300L)
  expect_false(any(vapply(res$trees, is.null, logical(1))))

  # The checkpoint follows the replacement files, as long as they last.
  res <- expect_no_warning(Resume(ckp, d, 2000L))
  expect_length(res$trees, 500L)
  ck <- readRDS(ckp)
  unlink(c(ck$logFilePaths[1], ck$treeFilePaths[1]))
  expect_warning(res <- Resume(ckp, d, 2500L), "tree files are kept")
  expect_length(res$trees, 500L)
  expect_identical(readLines(trees), before)
})

test_that("a resume without its tree file is refused (#588)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  set.seed(9)
  ckp <- StartJob(d, dir, nRuns = 2L, nCore = 1L)
  unlink(file.path(dir, "run_trees_2.nwk"))
  before <- Snapshot(dir)
  expect_error(Resume(ckp, d, 1500L), "run_trees_2\\.nwk")
  expect_identical(Snapshot(dir), before)
})

test_that("a resume rewinds the log and trees to its checkpoint (#676)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  set.seed(10)
  ckp <- StartJob(d, dir, nRuns = 1L)
  # A kill between a flush and the next checkpoint leaves rows and trees
  # that the checkpoint does not know of.
  early <- withr::local_tempfile()
  file.copy(ckp, early)
  Resume(ckp, d, 1500L)
  file.copy(early, ckp, overwrite = TRUE)

  res <- Resume(ckp, d, 2000L)
  expect_identical(LogIters(file.path(dir, "run.log")),
                   seq.int(505L, 2000L, by = 5L))
  expect_identical(NTrees(file.path(dir, "run_trees.nwk")), 300L)
  expect_length(res$trees, 300L)
})

test_that("a resume whose log has lost samples is refused (#590)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  set.seed(14)
  ckp <- StartJob(d, dir, nRuns = 1L)
  log <- file.path(dir, "run.log")
  writeLines(head(readLines(log), -60L), log)
  before <- Snapshot(dir)
  expect_error(Resume(ckp, d, 1500L), "run\\.log")
  expect_identical(Snapshot(dir), before)

  # The way out that the message offers.
  file.rename(log, file.path(dir, "kept.log"))
  expect_warning(res <- Resume(ckp, d, 1500L), "tree files are kept")
  expect_equal(res$nSamples, 100L)
})

test_that(".TruncateLogToN refuses a log shorter than its checkpoint (#590)", {
  tf <- withr::local_tempfile(fileext = ".log")
  writeLines(c("Sample\tA\tB", "1\t0.1\t0.2"), tf)
  cat("2\t0.3", file = tf, append = TRUE)
  before <- tools::md5sum(tf)
  expect_error(.TruncateLogToN(tf, 5L), "1 row.*recorded 5")
  # Even the torn row, which could be all there is to recover, stays.
  expect_identical(tools::md5sum(tf), before)
})

test_that("a rewind that cannot finish leaves the file whole (#590)", {
  dir <- withr::local_tempdir()
  log <- file.path(dir, "run.log")
  nwk <- file.path(dir, "run.nwk")
  writeLines(c("Sample\tA", "1\t0.1", "2\t0.3"), log)
  writeLines(rep("(a,b,c);", 3L), nwk)
  before <- tools::md5sum(c(log, nwk))
  # Nothing can be written beside the files.
  dir.create(paste0(log, ".tmp"))
  dir.create(paste0(nwk, ".tmp"))
  expect_error(.TruncateLogToN(log, 1L), "Could not replace")
  expect_error(.TruncateTreeToN(nwk, 2L), "Could not replace")
  expect_error(.TruncateTreeToN(nwk, 0L), "Could not replace")
  cat("junk", file = nwk, append = TRUE)
  before[2] <- tools::md5sum(nwk)
  expect_error(.TruncateTreeToN(nwk, 3L), "Could not replace")
  cat("3\t0", file = log, append = TRUE)
  before[1] <- tools::md5sum(log)
  expect_error(.DropTornRow(log), "Could not replace")
  expect_identical(tools::md5sum(c(log, nwk)), before)

  unlink(paste0(c(log, nwk), ".tmp"), recursive = TRUE)
  expect_warning(.TruncateLogToN(log, 1L), "incomplete final row")
  .TruncateTreeToN(nwk, 2L)
  expect_identical(readLines(log), c("Sample\tA", "1\t0.1"))
  expect_identical(readLines(nwk), rep("(a,b,c);", 2L))
  expect_setequal(list.files(dir), c("run.log", "run.nwk"))
})

test_that("a rewind keeps a symbolic link to the log (#590)", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  target <- file.path(dir, "target.log")
  link <- file.path(dir, "run.log")
  writeLines(c("Sample\tA", "1\t0.1", "2\t0.3"), target)
  file.symlink(target, link)
  .TruncateLogToN(link, 1L)
  expect_identical(Sys.readlink(link), target)
  expect_length(readLines(target), 2L)
})

test_that("no file is rewound when any of a job's is refused (#590)", {
  d <- ResumeData()
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  dir.create(orig)
  set.seed(15)
  ckp <- StartJob(d, orig, nRuns = 2L, nCore = 1L)
  early <- withr::local_tempfile()
  file.copy(ckp, early)
  Resume(ckp, d, 1500L)
  file.copy(early, ckp, overwrite = TRUE)

  for (short in c("run_2.log", "run_trees_2.nwk")) {
    dir <- file.path(root, short)
    copied <- CopyFiles(orig, dir)
    file <- file.path(dir, short)
    writeLines(head(readLines(file), 50L), file)
    before <- Snapshot(dir)
    expect_error(Resume(copied, d, 2000L), short, fixed = TRUE)
    expect_identical(Snapshot(dir), before)
  }
})

# Run a job, then put back the checkpoint that it wrote during warmup.
WarmupJob <- function(d, dir) {
  ckp <- file.path(dir, "run.ckp")
  early <- withr::local_tempfile()
  mcmc <- MkPrimeMCMC(
    nIter = 1500L, nRuns = 1L, thin = 5L, treeThin = 5L, minWarmup = 1000L,
    maxWarmup = 1000L, autoTune = FALSE, checkEvery = 250L, plotEvery = 250L,
    logFile = file.path(dir, "run.log"), maxTime = 60,
    progressFn = function(info) {
      if (info$iter <= 750L) file.copy(ckp, early, overwrite = TRUE)
    }
  )
  allow_warning(RunMkPrime(d$pd, d$tree, mcmc = mcmc), "maxWarmup")
  expect_false(identical(readRDS(early)$runs[[1]]$phase, "Sample"))
  file.copy(early, ckp, overwrite = TRUE)
  ckp
}

test_that("a rewound log holds its move weights once (#590)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "run.log")
  Notes <- function() sum(startsWith(readLines(log), "# Topology:"))
  set.seed(16)
  ckp <- WarmupJob(d, dir)
  expect_identical(Notes(), 1L)
  Resume(ckp, d, 1500L)
  expect_identical(Notes(), 1L)
  expect_identical(LogIters(log), seq.int(1005L, 1500L, by = 5L))
  # Once sampling, a run does not log them again.
  Resume(ckp, d, 2000L)
  expect_identical(Notes(), 1L)
})

test_that(".TruncateLogToN drops notes that will be logged again (#590)", {
  tf <- withr::local_tempfile(fileext = ".log")
  log <- c("Sample\tA", "# Topology: nni:1.0%", "# Rates: rate_loss:1.0%", "1\t0.1")
  Truncate <- function(...) {
    writeLines(log, tf)
    .TruncateLogToN(tf, ...)
    readLines(tf)
  }
  expect_identical(Truncate(0L, sampling = FALSE), log[1])
  expect_identical(Truncate(0L), log[1:3])
  expect_identical(Truncate(1L, sampling = FALSE), log)
  expect_identical(Truncate(0L, rewind = FALSE), log)
})

test_that("a log that has lost its header is given one (#657)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "run.log")
  set.seed(17)
  ckp <- WarmupJob(d, dir)
  header <- readLines(log, 1L)
  file.create(log)
  # Nor was there a tree to lose.
  unlink(file.path(dir, "run_trees.nwk"))
  Resume(ckp, d, 1500L)
  expect_identical(NTrees(file.path(dir, "run_trees.nwk")), 100L)
  expect_identical(readLines(log, 1L), header)
  expect_identical(sum(startsWith(readLines(log), "Sample\t")), 1L)
  expect_identical(LogIters(log), seq.int(1005L, 1500L, by = 5L))
  expect_s3_class(MkPrimeRecover(log), "MkPosterior")
})

test_that("unreadable checkpoints are reported (#657)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  set.seed(18)
  ckp <- StartJob(d, dir, nRuns = 2L, nCore = 1L)
  runCkps <- file.path(dir, c("run_1.ckp", "run_2.ckp"))
  master <- readRDS(ckp)
  writeLines("junk", ckp)
  writeLines("junk", runCkps[1])
  before <- Snapshot(dir)
  expect_error(Resume(ckp, d, 1500L), "Cannot resume.*run_1\\.ckp")
  expect_identical(Snapshot(dir), before)

  # A run's checkpoint from an early version does not say how many there were.
  ck <- master
  ck$runs <- ck$runs[1]
  ck$mcmc$nRuns <- ck$mcmc$checkpointFile <- NULL
  saveRDS(ck, runCkps[1])
  expect_error(Resume(ckp, d, 1500L), "cannot be read, or rebuilt")

  # Either run's serves to find the job, but it takes both to resume.
  WriteRun <- function(i) {
    master$runs <- master$runs[i]
    saveRDS(master, runCkps[i])
  }
  WriteRun(2)
  WriteRun(1)
  res <- Resume(ckp, d, 1500L)
  expect_equal(res$nSamples, 400L)
})

test_that("a log that another job has replaced is not rewound (#654)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "a.ckp")
  set.seed(20)
  StartJob(d, dir, nRuns = 1L, checkpointFile = ckp)
  allow_warning(
    RunMkPrime(d$pd, d$tree, overwrite = TRUE, mcmc = JobMcmc(
      dir, 1500L, nRuns = 1L, checkpointFile = file.path(dir, "b.ckp")
    )),
    "maxWarmup"
  )
  before <- Snapshot(dir)
  expect_error(Resume(ckp, d, 2000L), "not this job's")
  expect_identical(Snapshot(dir), before)
  # The job that replaced it goes on, as often as it is resumed.
  b <- file.path(dir, "b.ckp")
  Resume(b, d, 2000L)
  expect_equal(Resume(b, d, 2500L)$nSamples, 400L)
})

test_that("another job's checkpoint is not merged as a run's (#657)", {
  d <- ResumeData()
  dir <- withr::local_tempdir()
  set.seed(19)
  ckp <- StartJob(d, dir, nRuns = 2L, nCore = 1L)
  other <- file.path(dir, "run_1.ckp")
  ck <- readRDS(ckp)
  ck$runs <- ck$runs[1]
  ck$mcmc$nRuns <- 1L
  ck$mcmc$checkpointFile <- other
  ck$timestamp <- ck$timestamp + 100
  saveRDS(ck, other)
  before <- tools::md5sum(c(ckp, other))

  expect_identical(.SynthesiseMasterFromPerRun(ckp, 2L), 0L)
  # Nor will this job's workers write over it.
  expect_error(ResumeMkPrime(ckp, d$pd, mcmc = list(nIter = 1500L, nCore = 2L)),
               "run_1\\.ckp")
  expect_identical(tools::md5sum(c(ckp, other)), before)
  Resume(ckp, d, 1500L)
  expect_identical(tools::md5sum(other), before[2])
})
