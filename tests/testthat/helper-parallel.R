# callr workers load the installed package, so they cannot see a load_all()ed one.
skip_without_workers <- function() {
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if(requireNamespace("pkgload", quietly = TRUE) &&
            isTRUE(pkgload::is_dev_package("MkPrime")),
          "callr workers need the installed package")
}

# A `progressFn` with which the workers of the given runs kill themselves on
# reaching `afterIter`.
.KillRuns <- function(runs, afterIter = 0L) {
  # Built from values alone, so that it carries no environment to the worker.
  eval(bquote(function(info) {
    if (Sys.getpid() == .(Sys.getpid()) || info$iter < .(afterIter)) return()
    if (!parent.frame()$runIdx %in% .(runs)) return()
    tools::pskill(Sys.getpid(), 9L)
    Sys.sleep(30)
  }), baseenv())
}

local_time_limit <- function(seconds, envir = parent.frame()) {
  setTimeLimit(elapsed = seconds, transient = TRUE)
  withr::defer(setTimeLimit(elapsed = Inf, transient = TRUE), envir = envir)
}
