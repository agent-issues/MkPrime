# Which files belong to a log: names derived from it (#653), and the logs,
# checkpoint and trees that MkPrimeRecover() reads (#656, #657).

NamesData <- function() {
  set.seed(1)
  tree <- ape::rtree(8)
  tree$tip.label <- paste0("t", 1:8)
  mat <- matrix(sample(0:1, 8 * 20, TRUE), 8, 20,
                dimnames = list(tree$tip.label, NULL))
  list(tree = tree, pd = MatrixToPhyDat(mat))
}

NamesMcmc <- function(logFile, nIter = 1000L, ...) {
  MkPrimeMCMC(nIter = nIter, thin = 5L, treeThin = 5L, minWarmup = 500L,
              maxWarmup = 500L, autoTune = FALSE, checkEvery = 500L,
              nCore = 1L, logFile = logFile, maxTime = 60, ...)
}

RunJob <- function(d, mcmc, ...) {
  allow_warning(RunMkPrime(d$pd, d$tree, mcmc = mcmc, ...), "maxWarmup")
}

# An `mcmc` whose files are named as versions before #653 named them.
OldNames <- function(mcmc, logFile) {
  mcmc$logFile <- logFile
  mcmc$checkpointFile <- sub("\\.[^.]+$", ".ckp", logFile)
  mcmc$treeFile <- sub("\\.[^.]+$", "_trees.nwk", logFile)
  mcmc
}

Snapshot <- function(files) tools::md5sum(sort(files))

LastIter <- function(logFile) max(as.integer(rownames(ReadMkLog(logFile))))

FakeLog <- function(file, value, n = 5L) {
  writeLines(c("Sample\ta\tb",
               paste(seq_len(n) * 10L, value, value, sep = "\t")), file)
}

FakeTrees <- function(file, nTip, n = 5L) {
  newick <- paste0("(", paste0("t", seq_len(nTip), ":1", collapse = ","), ");")
  writeLines(rep(newick, n), file)
}

FakeCkp <- function(file, logs, trees = NULL, runs = NULL, ...) {
  saveRDS(list(
    model = list(marker = basename(file)),
    mcmc = list(nRuns = length(logs), checkpointFile = file, thin = 10L,
                treeThin = 10L, ...),
    runs = runs, logFilePaths = logs, treeFilePaths = trees, version = 3L
  ), file)
}

test_that("no two log names share a file (#653)", {
  logs <- c("run", "run.txt", "run.txt.log", "run.LOG", "beta0.5", "beta0.7",
            "beta0", "rep.log", "rep_1.log", "a.b/run", "a.b/run.log.log")
  files <- lapply(logs, function(f) {
    unlist(MkPrimeMCMC(logFile = f)[c("logFile", "checkpointFile",
                                      "treeFile")])
  })
  # The first two name the third one's log.
  distinct <- files[-2]
  expect_false(anyDuplicated(unlist(distinct)) > 0L)
  expect_identical(files[[2]], files[[3]])

  expect_identical(
    unname(files[[5]]), c("beta0.5.log", "beta0.5.ckp", "beta0.5_trees.nwk")
  )
  expect_identical(
    unlist(MkPrimeMCMC(logFile = "run.log")[
      c("logFile", "checkpointFile", "treeFile")], use.names = FALSE),
    c("run.log", "run.ckp", "run_trees.nwk")
  )
  expect_identical(MkLogPaths("beta0.5", 2L),
                   c("beta0.5_1.log", "beta0.5_2.log"))
  expect_identical(MkLogPaths("beta0.5_a", 1L), "beta0.5_a.log")
})

test_that("a job does not take over an old job's files (#653)", {
  dir <- withr::local_tempdir()
  raw <- file.path(dir, "beta0.5")
  FakeLog(raw, 1)
  trees <- file.path(dir, "beta0_trees.nwk")
  FakeCkp(file.path(dir, "beta0.ckp"), raw, trees, logFile = raw)
  new <- file.path(dir, c("beta0", "beta0.log"))
  for (log in new) {
    expect_error(MkPrimeMCMC(logFile = log), "beta0\\.5")
    # RunMkPrime() names a checkpoint of its own.
    expect_error(MkPrimeMCMC(logFile = log, checkpointFile = FALSE,
                             treeFile = FALSE), "beta0\\.ckp")
    expect_error(MkPrimeMCMC(logFile = log, checkpointFile = "my.ckp",
                             nRuns = 1L), "beta0_trees\\.nwk")
    expect_no_error(MkPrimeMCMC(logFile = log, checkpointFile = "my.ckp",
                                treeFile = FALSE))
  }
  # The old job's own names are still its own.
  expect_identical(MkPrimeMCMC(logFile = raw)$checkpointFile,
                   file.path(dir, "beta0.ckp"))
})

test_that("numbered runs do not take over a job of that name (#653)", {
  dir <- withr::local_tempdir()
  one <- file.path(dir, "rep_1.log")
  FakeLog(one, 1)
  FakeCkp(file.path(dir, "rep_1.ckp"), one, logFile = one)
  rep <- file.path(dir, "rep.log")
  expect_error(MkPrimeMCMC(logFile = rep, nRuns = 2L), "rep_1\\.log")
  expect_no_error(MkPrimeMCMC(logFile = rep, nRuns = 1L))
  expect_no_error(MkPrimeMCMC(logFile = one, nRuns = 1L))

  # Nor a job of that name, the runs. A worker's checkpoint is its job's own.
  logs <- .LogFilePaths(rep, 2L)
  FakeCkp(file.path(dir, "rep.ckp"), logs, logFile = rep)
  FakeCkp(file.path(dir, "rep_1.ckp"), logs[1], logFile = rep)
  expect_error(MkPrimeMCMC(logFile = one, nRuns = 1L), "rep_1\\.log")
  expect_no_error(MkPrimeMCMC(logFile = rep, nRuns = 2L))
})

test_that("jobs with dotted log names keep to their own files (#653)", {
  d <- NamesData()
  dir <- withr::local_tempdir()
  set.seed(6531)
  RunJob(d, NamesMcmc(file.path(dir, "beta0.5")))
  first <- list.files(dir, full.names = TRUE)
  before <- Snapshot(first)

  second <- RunJob(d, NamesMcmc(file.path(dir, "beta0.7")),
                   model = MkPrimeModel(treeLengthShape = 3))
  expect_identical(Snapshot(first), before)
  expect_identical(second$model$treeLengthShape, 3)
  expect_match(basename(second$logFile), "beta0.7", fixed = TRUE)
  expect_length(intersect(first, setdiff(list.files(dir, full.names = TRUE),
                                         first)), 0L)

  # Discarding the second leaves the first alone.
  RunJob(d, NamesMcmc(file.path(dir, "beta0.7")), overwrite = TRUE)
  expect_identical(Snapshot(first), before)
})

test_that("a job under the names of an earlier version is resumed (#653)", {
  d <- NamesData()
  for (nRuns in 1:2) {
    root <- withr::local_tempdir()
    dir <- file.path(root, "job")
    dir.create(dir)
    raw <- file.path(dir, "beta0.5")
    set.seed(6532)
    RunJob(d, OldNames(NamesMcmc(raw, nRuns = nRuns), raw))
    oldFiles <- list.files(dir)
    ckp <- file.path(dir, "beta0.ckp")
    expect_true(file.exists(ckp))

    # Another job that the earlier version would have confused with it.
    neighbour <- expect_no_warning(NamesMcmc(file.path(dir, "beta0.7")))
    expect_identical(basename(neighbour$checkpointFile), "beta0.7.ckp")

    # Wherever the folder has been moved.
    moved <- file.path(root, "moved")
    file.rename(dir, moved)
    raw <- file.path(moved, "beta0.5")
    withr::with_options(
      list(MkPrime.verbosity = 1),
      expect_message(mcmc <- NamesMcmc(raw, 1500L, nRuns = nRuns),
                     "beta0\\.ckp")
    )
    RunJob(d, mcmc)
    expect_setequal(list.files(moved), oldFiles)
    expect_equal(LastIter(.LogFilePaths(raw, nRuns)[nRuns]), 1500)

    # Naming the checkpoint does not hide the job.
    mcmc <- NamesMcmc(raw, checkpointFile = file.path(moved, "beta0.ckp"))
    expect_identical(mcmc$logFile, raw)

    # Without a checkpoint it can only start afresh, so not over the old log.
    mcmc <- NamesMcmc(raw, checkpointFile = FALSE)
    expect_identical(basename(mcmc$logFile), "beta0.5.log")
  }
})

test_that("an old log whose job cannot be found is reported (#653)", {
  dir <- withr::local_tempdir()
  raw <- file.path(dir, "beta0.5")
  FakeLog(raw, 1)
  writeLines("not a checkpoint", file.path(dir, "beta0.ckp"))
  expect_warning(mcmc <- MkPrimeMCMC(logFile = raw), "beta0\\.5")
  expect_identical(basename(mcmc$logFile), "beta0.5.log")

  # A resume can rebuild that checkpoint from a run's.
  FakeCkp(file.path(dir, "beta0_2.ckp"), .LogFilePaths(raw, 2L)[2],
          logFile = raw)
  expect_identical(MkPrimeMCMC(logFile = raw)$logFile, raw)
  unlink(file.path(dir, "beta0_2.ckp"))

  # The checkpoint has since become another job's.
  FakeCkp(file.path(dir, "beta0.ckp"), file.path(dir, "beta0.7"),
          logFile = file.path(dir, "beta0.7"))
  expect_warning(mcmc <- MkPrimeMCMC(logFile = raw), "beta0\\.5")
  expect_identical(basename(mcmc$checkpointFile), "beta0.5.ckp")

  # A job under the new names has started: there is nothing left to say.
  file.create(file.path(dir, "beta0.5.ckp"))
  expect_no_warning(MkPrimeMCMC(logFile = raw))
})

test_that("MkPrimeRecover() follows the names a job was given (#653)", {
  dir <- withr::local_tempdir()
  FakeLog(file.path(dir, "beta0.5.log"), 5)
  FakeCkp(file.path(dir, "beta0.5.ckp"), file.path(dir, "beta0.5.log"))
  rec <- MkPrimeRecover(file.path(dir, "beta0.5"))
  expect_equal(unique(rec$samples[, "a"]), 5)
  expect_identical(rec$model$marker, "beta0.5.ckp")

  # As named by earlier versions, where another job may hold the checkpoint.
  raw <- file.path(dir, "gamma0.5")
  FakeLog(raw, 6)
  FakeTrees(file.path(dir, "gamma0_trees.nwk"), 4)
  FakeCkp(file.path(dir, "gamma0.ckp"), raw,
          file.path(dir, "gamma0_trees.nwk"))
  rec <- MkPrimeRecover(raw)
  expect_identical(rec$model$marker, "gamma0.ckp")
  expect_length(rec$trees, 5L)

  FakeCkp(file.path(dir, "gamma0.ckp"), file.path(dir, "gamma0.7"),
          file.path(dir, "gamma0_trees.nwk"))
  expect_warning(rec <- MkPrimeRecover(raw), "gamma0_trees\\.nwk")
  expect_null(rec$model)
  expect_length(rec$trees, 0L)
  expect_equal(unique(rec$samples[, "a"]), 6)
})

test_that("MkPrimeRecover() prefers the exact checkpoint (#656)", {
  dir <- withr::local_tempdir()
  log <- file.path(dir, "rep_1.log")
  FakeLog(log, 1)
  FakeCkp(file.path(dir, "rep.ckp"), file.path(dir, "rep.log"))
  # Another job's checkpoint is no substitute for the log's own.
  expect_null(MkPrimeRecover(log)$model)

  FakeCkp(file.path(dir, "rep_1.ckp"), log)
  expect_identical(MkPrimeRecover(log)$model$marker, "rep_1.ckp")

  # A run of a job named `rep.log` has only the job's checkpoint.
  unlink(file.path(dir, "rep_1.ckp"))
  FakeCkp(file.path(dir, "rep.ckp"), file.path(dir, c("rep_1.log",
                                                      "rep_2.log")))
  expect_identical(MkPrimeRecover(log)$model$marker, "rep.ckp")
})

test_that("MkPrimeRecover() prefers the exact log (#656)", {
  local_mkp_verbosity()
  dir <- withr::local_tempdir()
  log <- file.path(dir, "rep.log")
  numbered <- file.path(dir, c("rep_1.log", "rep_2.log"))
  FakeLog(log, 0)
  FakeLog(numbered[1], 1)
  FakeLog(numbered[2], 2)
  expect_message(rec <- MkPrimeRecover(log), "rep_1\\.log")
  expect_identical(rec$logFile, log)
  expect_equal(unique(rec$samples[, "a"]), 0)

  # The checkpoint says which the job wrote: `rep.log` predates it.
  FakeCkp(file.path(dir, "rep.ckp"), numbered)
  expect_message(rec <- MkPrimeRecover(log), "rep\\.log")
  expect_identical(rec$logFile, numbered)
  expect_equal(rec$nRuns, 2L)

  # A run without its log does not hide the others.
  unlink(c(log, numbered[1]))
  expect_warning(rec <- MkPrimeRecover(log), "rep_1\\.log")
  expect_identical(rec$logFile, numbered[2])
})

test_that("a fresh run leaves another job's numbered log alone (#656)", {
  d <- NamesData()
  dir <- withr::local_tempdir()
  other <- file.path(dir, c("rep_1.log", "rep_2.log"))
  for (f in other) FakeLog(f, 1)
  before <- Snapshot(other)
  set.seed(6561)
  allow_warning(
    RunJob(d, NamesMcmc(file.path(dir, "rep.log"), nRuns = 1L),
           overwrite = TRUE),
    "cannot open"
  )
  expect_identical(Snapshot(other), before)
})

test_that("MkPrimeRecover() pairs a copy with its own trees (#656)", {
  root <- withr::local_tempdir()
  orig <- file.path(root, "orig")
  copy <- file.path(root, "copy")
  dir.create(orig)
  dir.create(copy)
  FakeLog(file.path(orig, "run.log"), 1)
  FakeTrees(file.path(orig, "run_trees.nwk"), 4)
  FakeCkp(file.path(orig, "run.ckp"), file.path(orig, "run.log"),
          file.path(orig, "run_trees.nwk"))
  file.copy(list.files(orig, full.names = TRUE), copy)
  # The original has gone further.
  FakeTrees(file.path(orig, "run_trees.nwk"), 4, n = 9L)

  expect_length(MkPrimeRecover(file.path(copy, "run.log"))$trees, 5L)
  expect_length(MkPrimeRecover(file.path(orig, "run.log"))$trees, 9L)

  # The original's trees are no substitute for the copy's.
  unlink(file.path(copy, "run_trees.nwk"))
  expect_warning(rec <- MkPrimeRecover(file.path(copy, "run.log")),
                 "run_trees\\.nwk")
  expect_length(rec$trees, 0L)
  expect_equal(nrow(rec$samples), 5L)

  # Nor, for a copied log, is the checkpoint's place a guide.
  expect_warning(
    rec <- MkPrimeRecover(file.path(copy, "run.log"),
                          checkpointFile = file.path(orig, "run.ckp")),
    "run_trees\\.nwk"
  )
  expect_length(rec$trees, 0L)
  expect_identical(rec$model$marker, "run.ckp")
})

test_that("MkPrimeRecover() finds a moved job's trees beside its checkpoint", {
  root <- withr::local_tempdir()
  for (sub in c("new/logs", "new/trees")) {
    dir.create(file.path(root, sub), recursive = TRUE)
  }
  log <- file.path(root, "new/logs/run.log")
  FakeLog(log, 1)
  FakeTrees(file.path(root, "new/trees/run.nwk"), 4)
  ckp <- file.path(root, "new/run.ckp")
  FakeCkp(ckp, "/old/logs/run.log", "/old/trees/run.nwk")
  ck <- readRDS(ckp)
  ck$mcmc$checkpointFile <- "/old/run.ckp"
  saveRDS(ck, ckp)
  expect_length(MkPrimeRecover(log, checkpointFile = ckp)$trees, 5L)

  # But not those of a log that did not move with it.
  other <- file.path(root, "run.log")
  FakeLog(other, 1)
  expect_warning(rec <- MkPrimeRecover(other, checkpointFile = ckp),
                 "without trees")
  expect_length(rec$trees, 0L)
})

test_that("MkPrimeRecover() keeps jobs with one log name apart", {
  root <- withr::local_tempdir()
  logs <- file.path(root, 1:2, "run.log")
  for (i in 1:2) {
    dir.create(dirname(logs[i]))
    FakeLog(logs[i], i)
    nwk <- file.path(root, i, "run_trees.nwk")
    FakeTrees(nwk, 3L + i)
    FakeCkp(file.path(root, i, "run.ckp"), logs[i], nwk,
            runs = list(list(thin = 10L * i)))
  }
  # Job 1 has moved since.
  file.rename(file.path(root, 1), file.path(root, 3))
  logs[1] <- file.path(root, 3, "run.log")
  rec <- MkPrimeRecover(logs)
  for (i in 1:2) {
    expect_length(rec$per_run[[i]]$trees[[1]]$tip.label, i + 3L)
    # The first job's thin is not the second's.
    expect_null(rec$per_run[[i]]$thin)
  }
})

test_that("MkPrimeRecover() of one run takes that run's trees and thin", {
  dir <- withr::local_tempdir()
  logs <- file.path(dir, c("run_1.log", "run_2.log"))
  trees <- file.path(dir, c("run_trees_1.nwk", "run_trees_2.nwk"))
  for (i in 1:2) {
    FakeLog(logs[i], i)
    FakeTrees(trees[i], 3L + i)
  }
  FakeCkp(file.path(dir, "run.ckp"), logs, trees,
          runs = list(list(thin = 10L, treeThin = 10L),
                      list(thin = 20L, treeThin = 40L)))
  rec <- MkPrimeRecover(logs[2])
  expect_identical(unique(lengths(lapply(rec$trees, `[[`, "tip.label"))), 5L)
  expect_identical(rec$treeThin, 40L)

  # Without a checkpoint, the names alone pair each log with its trees.
  unlink(file.path(dir, "run.ckp"))
  rec <- MkPrimeRecover(rev(logs))
  expect_identical(
    vapply(rec$per_run, function(r) length(r$trees[[1]]$tip.label), 1L),
    c(5L, 4L)
  )
  rec <- MkPrimeRecover(logs[2])
  expect_identical(unique(lengths(lapply(rec$trees, `[[`, "tip.label"))), 5L)
})

test_that("an unreadable log does not lose the other runs (#657)", {
  dir <- withr::local_tempdir()
  logs <- file.path(dir, sprintf("run_%d.log", 1:3))
  trees <- file.path(dir, sprintf("run_trees_%d.nwk", 1:3))
  for (i in 1:3) {
    FakeLog(logs[i], i)
    FakeTrees(trees[i], 3L + i)
  }
  file.create(logs[1])
  FakeCkp(file.path(dir, "run.ckp"), logs, trees,
          runs = lapply(1:3, function(i) list(thin = 10L * i)))
  CheckRuns <- function(rec) {
    expect_equal(rec$nRuns, 2L)
    expect_equal(nrow(rec$samples), 10L)
    expect_length(rec$trees, 10L)
    expect_equal(rec$thin, 20L)
    for (i in 1:2) {
      run <- rec$per_run[[i]]
      expect_equal(unique(run$samples[, "a"]), i + 1)
      expect_length(run$trees[[1]]$tip.label, i + 4L)
      expect_equal(run$thin, 10L * (i + 1L))
    }
  }
  expect_warning(rec <- MkPrimeRecover(file.path(dir, "run.log")),
                 "run_1\\.log")
  CheckRuns(rec)
  expect_identical(rec$logFile, logs[2:3])

  # The same for an interrupted run in this session; a log that holds data we
  # cannot read is not deleted with the rest.
  writeLines("no header", logs[1])
  mkpEnv <- environment(RunMkPrime)$.mkp_env
  withr::defer(mkpEnv$recovery <- NULL)
  mkpEnv$recovery <- list(
    logFiles = logs, model = NULL, data = NULL, isTempLog = TRUE,
    mcmc = readRDS(file.path(dir, "run.ckp"))$mcmc
  )
  expect_warning(rec <- MkPrimeRecover(), "run_1\\.log")
  CheckRuns(rec)
  expect_identical(file.exists(logs), c(TRUE, FALSE, FALSE))
})

test_that("logs that cannot be combined are reported", {
  local_mkp_verbosity()
  dir <- withr::local_tempdir()
  FakeLog(file.path(dir, "run_1.log"), 1)
  writeLines(c("Sample\ta", "10\t1"), file.path(dir, "run_2.log"))
  expect_message(rec <- MkPrimeRecover(file.path(dir, "run.log")),
                 "Failed to read")
  expect_null(rec)
})
