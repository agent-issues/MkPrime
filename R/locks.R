# Locks that keep two processes from writing one job's files.
#
# The lock on `run.log` is a folder, `run.log.lock`, because creating a folder
# succeeds for only one process on every file system, network ones included.
# Its file `owner` names the computer and processes that hold it.


# The locks a call holds. Hand the result to .Unlock() on exit before taking
# any, so that an interrupt cannot leave one behind.
.NewLocks <- function() {
  locks <- new.env(parent = emptyenv())
  locks$paths <- character(0)
  # Return:
  locks
}


# Lock each of `files`, or stop, naming the locks that another process holds.
.Lock <- function(files, locks) {
  if (!length(files)) return(invisible())
  paths <- unique(paste0(.AbsolutePath(as.character(files)), ".lock"))
  held <- list()
  for (path in paths) {
    # The same file may be named in another way.
    if (any(.SamePath(path, locks$paths))) next
    held[[path]] <- .TakeLock(path, locks)
  }
  if (length(held)) {
    .AbortLocked(held)
  }
  invisible()
}


.Unlock <- function(locks) {
  for (path in locks$paths) {
    owner <- .ReadOwner(path)
    # Someone may have deleted our lock, and another process taken its place.
    if (is.null(owner) || .IsOwnProcess(owner)) {
      for (wait in c(0, 0.1, 0.5)) {
        Sys.sleep(wait)
        unlink(path, recursive = TRUE)
        if (!file.exists(path)) break
      }
    }
    .mkp_env$locks <- setdiff(.mkp_env$locks, path)
  }
  locks$paths <- character(0)
  invisible()
}


# Take one lock. Returns `NULL`, or a description of who holds it.
.TakeLock <- function(path, locks) {
  for (attempt in 1:5) {
    made <- FALSE
    suspendInterrupts({
      made <- dir.create(path, showWarnings = FALSE)
      if (made) {
        locks$paths <- c(locks$paths, path)
        .mkp_env$locks <- c(.mkp_env$locks, path)
      }
    })
    if (made) {
      .WriteOwner(path, Sys.getpid())
      return(NULL)
    }
    # Its owner is recorded a moment after a lock is made.
    owner <- .ReadOwner(path, wait = 2)
    # Released while we looked, or not something we can create.
    if (!file.exists(path)) next
    if (is.null(owner) || !.IsAbandoned(owner, path)) {
      return(.DescribeOwner(owner))
    }

    # Two processes may find the same abandoned lock. Moving it aside lets one
    # of them see whether the lock it moved was already the other's new one.
    aside <- paste0(path, ".", Sys.getpid())
    if (!suppressWarnings(file.rename(path, aside))) {
      Sys.sleep(0.1)
      next
    }
    moved <- .ReadOwner(aside)
    if (!identical(moved, owner)) {
      suppressWarnings(file.rename(aside, path))
      return(.DescribeOwner(moved))
    }
    unlink(aside, recursive = TRUE)
    .AlertInfo("Replaced the lock {.file {path}}: the process that held it \\
                has ended.")
  }
  if (file.exists(path)) return(.DescribeOwner(.ReadOwner(path)))
  cli::cli_warn(c(
    "Could not create the lock {.file {path}}.",
    "i" = "Nothing will stop another process from writing the same files."
  ))
  NULL
}


.AbortLocked <- function(held) {
  paths <- names(held)
  holders <- unique(unlist(held))
  cli::cli_abort(c(
    "Another process may be writing this job's files.",
    stats::setNames(holders, rep("x", length(holders))),
    "i" = "If you are sure that it has ended, as when a cluster job was \\
           stopped and requeued on another node, delete \\
           {cli::qty(length(paths))}the folder{?s} {.file {paths}}, then \\
           try again."
  ))
}


# Record a lock's owner: the process that took it, then any workers. Written
# aside and renamed, so that no reader sees part of it.
.WriteOwner <- function(path, pids) {
  start <- vapply(pids, function(pid) {
    .ProcessStart(pid) %||% NA_real_
  }, numeric(1))
  tmp <- file.path(path, "owner.tmp")
  writeLines(c(
    paste("host:", .HostName()),
    paste("since:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("process: %d %.3f", as.integer(pids), start)
  ), tmp)
  file.rename(tmp, file.path(path, "owner"))
}


# The system whose process IDs this session sees. Windows and its Linux
# subsystem share a name, as may a computer and its containers, but each
# numbers its own processes.
.HostName <- function() {
  namespace <- Sys.readlink("/proc/self/ns/pid")
  initial <- c("", NA, "pid:[4026531836]")
  paste0(Sys.info()[["nodename"]], " (", Sys.info()[["sysname"]],
         if (!namespace %in% initial) paste0(" ", namespace), ")")
}


# Workers can outlive a session that is killed, and still be writing.
.AddLockWorkers <- function(pids) {
  for (path in .mkp_env$locks) {
    tryCatch(suppressWarnings(.WriteOwner(path, c(Sys.getpid(), pids))),
             error = function(e) NULL)
  }
}


# A lock's owner; `NULL` if after `wait` seconds none is recorded.
.ReadOwner <- function(path, wait = 0) {
  until <- Sys.time() + wait
  repeat {
    lines <- tryCatch(
      suppressWarnings(readLines(file.path(path, "owner"))),
      error = function(e) character(0)
    )
    process <- sub("process: ", "", lines[startsWith(lines, "process: ")])
    if (length(process)) break
    if (Sys.time() >= until || !dir.exists(path)) return(NULL)
    Sys.sleep(0.1)
  }
  Field <- function(name) sub("^[a-z]+: ", "", lines[startsWith(lines, name)])
  # Return:
  list(host = Field("host: "), since = Field("since: "),
       pid = as.integer(sub(" .*", "", process)),
       start = suppressWarnings(as.numeric(sub(".* ", "", process))))
}


# When a process started; `NULL` if there is none with this ID, `NA` if there
# is but it will not say.
.ProcessStart <- function(pid) {
  pid <- as.integer(pid)
  tryCatch({
    handle <- ps::ps_handle(pid)
    # Killed, but not yet cleared away by its parent.
    if (.Platform$OS.type == "unix" &&
        identical(ps::ps_status(handle), "zombie")) {
      NULL
    } else {
      as.numeric(ps::ps_create_time(handle)) + .BootShift()
    }
  },
  no_such_process = function(e) NULL,
  error = function(e) if (.NoProcess(pid)) NULL else NA_real_)
}


# Whether a process that `ps` cannot read has ended. On Linux, its error is the
# same for one that has ended as for another user's that /proc hides
# (`hidepid`), but only the latter has a priority.
.NoProcess <- function(pid) {
  .Platform$OS.type == "unix" && !is.na(pid) && is.na(tools::psnice(pid))
}


# What to add to a start time from `ps`. On Linux it counts from a boot time
# that moves on whenever the computer sleeps, which would make a live job's
# process look like a newer one; the kernel's own record stays put.
.BootShift <- function(stat = "/proc/stat") {
  if (!file.exists(stat)) return(0)
  boot <- grep("^btime ", readLines(stat), value = TRUE)
  # Return:
  if (length(boot)) {
    as.numeric(sub("btime ", "", boot)) - as.numeric(ps::ps_boot_time())
  } else {
    0
  }
}


# Whether each process in `owner` is still running. An ID may since have been
# given to another process, which will have started at another time. The margin
# is for systems that reckon that time from a clock that may be corrected.
.OwnerAlive <- function(owner) {
  mapply(function(pid, start) {
    now <- .ProcessStart(pid)
    !is.null(now) && !isTRUE(abs(now - start) > 60)
  }, owner$pid, owner$start)
}


.IsOwnProcess <- function(owner) {
  # A computer's name may change when it changes network.
  owner$pid[1] == Sys.getpid() && .OwnerAlive(owner)[1]
}


# Whether a lock's processes have all ended. Those on another computer cannot
# be checked, so are taken to be running.
.IsAbandoned <- function(owner, path) {
  if (owner$host != .HostName()) return(FALSE)
  # A lock that this session took and could not remove.
  if (.IsOwnProcess(owner)) return(!any(.SamePath(path, .mkp_env$locks)))
  # The workers of a session that was killed are stopped within seconds.
  for (wait in c(0, 1, 2, 3, 4)) {
    Sys.sleep(wait)
    alive <- .OwnerAlive(owner)
    if (!any(alive)) return(TRUE)
    if (alive[1]) return(FALSE)
  }
  FALSE
}


.DescribeOwner <- function(owner) {
  if (is.null(owner)) return("Its lock does not say which process holds it.")
  pid <- owner$pid[1]
  process <- if (owner$host != .HostName()) {
    paste0("Process ", pid, " on ", owner$host,
           ", which cannot be checked from here,")
  } else if (.OwnerAlive(owner)[1]) {
    paste0(if (pid == Sys.getpid()) "This R session, process " else "Process ",
           pid, " on this computer")
  } else {
    paste0("A worker of process ", pid, " on this computer")
  }
  # Return, with any braces safe from cli:
  gsub("([{}])", "\\1\\1",
       paste0(process, " has held them since ", owner$since, "."))
}


# Every file that a job may write to, or that names a job which would.
.FilesToLock <- function(mcmc, logFilePaths, treeFilePaths) {
  ckpFile <- .JobCkp(mcmc)
  isParallel <- mcmc$nRuns > 1L && isTRUE(mcmc$nCore > 1L)
  c(ckpFile, if (isParallel) .CkpFilePaths(ckpFile, mcmc$nRuns),
    logFilePaths, treeFilePaths)
}
