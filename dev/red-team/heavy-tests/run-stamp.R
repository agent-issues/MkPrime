# Telling one submission's outputs from another's.
#
# Output directories are reused, so a task that dies leaves an earlier run's
# shard or verdict where its own would be. Nothing here deletes a file: an
# earlier output may be the only record of its run.

# Commit of the code under test: MKP_BUILD_SHA, else a clean checkout.
# MKP_BUILD_SHA comes first because an archive unpacked over a clone leaves
# HEAD behind; a dirty tree's HEAD names no particular code. A build record is
# not consulted: a change to R code or a driver does not renew it.
RunCommit <- function(root = ".") {
  sha <- Sys.getenv("MKP_BUILD_SHA")
  if (!nzchar(sha) && file.exists(file.path(root, ".git"))) {
    sha <- tryCatch(suppressWarnings(system2(
      "git", c("-C", shQuote(root), "-c", "core.fsmonitor=false", "describe",
               "--always", "--dirty", "--abbrev=40", shQuote("--exclude=*")),
      stdout = TRUE, stderr = FALSE
    )), error = function(e) "")
  }
  # Return:
  if (length(sha) == 1L && nzchar(sha) && !endsWith(sha, "-dirty")) {
    sha
  } else {
    NA_character_
  }
}

# The stamp a shard task writes into its shard.
ShardStamp <- function(mode, seedBase) {
  runId <- Sys.getenv("MARGINAL_K_SBC_RUN_ID")
  if (!nzchar(runId)) runId <- Sys.getenv("SLURM_ARRAY_JOB_ID")
  if (!nzchar(runId)) {
    stop("Set MARGINAL_K_SBC_RUN_ID to an id unique to this run.")
  }
  commit <- RunCommit()
  if (is.na(commit)) {
    stop("Cannot tell which commit this tree is: set MKP_BUILD_SHA.")
  }
  # Return:
  list(runId = runId, commit = commit, mode = mode, seedBase = seedBase)
}

# Rename any of `paths` that exists, so that it no longer reads as current.
SetAside <- function(paths) {
  for (path in paths[file.exists(paths)]) {
    stem <- paste0(path, ".superseded-",
                   format(file.mtime(path), "%Y%m%d%H%M%S"))
    aside <- stem
    i <- 1L
    while (file.exists(aside)) aside <- paste0(stem, "-", i <- i + 1L)
    if (!file.rename(path, aside)) stop("Could not set aside ", path)
  }
}

# Sims of run `runId` from the shard `files`. A shard of another run, or with no
# stamp, counts as missing; this run's shards must agree on what they ran.
MergeShards <- function(files, nSim, runId, mode, seedBase) {
  if (!nzchar(runId)) {
    stop("Set MARGINAL_K_SBC_RUN_ID to the run being aggregated ",
         "(the array job id).")
  }
  sims <- rep(list(list(skipped = TRUE, reason = "missing_shard")), nSim)
  commit <- character(0L)
  filled <- 0L
  for (f in files) {
    if (!file.exists(f)) {
      cat(sprintf("[aggregate] %s MISSING\n", basename(f)))
      next
    }
    shard <- tryCatch(suppressWarnings(readRDS(f)), error = function(e) NULL)
    if (is.null(shard)) {
      cat(sprintf("[aggregate] %s NOT MERGED: unreadable\n", basename(f)))
      next
    }
    stamp <- shard$stamp
    if (!identical(stamp$runId, runId) || is.null(stamp$commit)) {
      cat(sprintf("[aggregate] %s NOT MERGED: %s, not of run %s\n", basename(f),
                  if (is.null(stamp)) "unstamped" else
                    paste("run", stamp$runId), runId))
      next
    }
    if (!identical(stamp$mode, mode) || !identical(stamp$seedBase, seedBase)) {
      stop(basename(f), " was run in mode ", stamp$mode, " with seedBase ",
           stamp$seedBase, "; this aggregate is mode ", mode, ", seedBase ",
           seedBase, ".")
    }
    commit <- unique(c(commit, stamp$commit))
    if (length(commit) > 1L) {
      stop("Run ", runId, " mixes commits: ", paste(commit, collapse = ", "))
    }
    if (length(shard$idx)) {
      sims[shard$idx] <- shard$results
      filled <- filled + length(shard$idx)
    }
  }
  cat(sprintf("[aggregate] run %s: %d / %d sim slots filled\n", runId, filled,
              nSim))
  # Return:
  list(sims = sims, commit = if (length(commit)) commit else NA_character_)
}
