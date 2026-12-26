#!/usr/bin/env Rscript
## Exit status of mkp_check.slurm and install_mkp.sh (#625), run locally against
## a stand-in package called MkPrime. No cluster is needed, and nothing is
## installed outside temporary libraries.
##
## Run from the repository root, with testthat and install_mkp.sh's dependencies
## installed:
##   Rscript data-raw/hamilton/test_hamilton_check.R

ok <- function(label, cond) {
  cat(sprintf("%-60s %s\n", label, if (isTRUE(cond)) "PASS" else "*** FAIL"))
  if (!isTRUE(cond)) stop(label)
}

## Beside `sh`: a bare "bash" can be Windows' WSL launcher.
bash <- file.path(dirname(Sys.which("sh")), "bash")
work <- normalizePath(tempfile("check"), winslash = "/", mustWork = FALSE)
dir.create(work)
## The scripts hand mktemp's and $STUDY's paths to R and tar.
Sys.setenv(TMPDIR = work)
if (.Platform$OS.type == "windows") Sys.setenv(TAR_OPTIONS = "--force-local")

Study <- function(name) {
  study <- file.path(work, name)
  dir.create(file.path(study, "lib"), recursive = TRUE)
  study
}

## A stand-in tarball: `test` is the body of its only test file.
Tarball <- function(study, sha, test = "test_that('a', expect_true(TRUE))",
                    code = "Sha <- function() NULL") {
  src <- tempfile("src", work)
  pkg <- file.path(src, "MkPrime")
  dir.create(file.path(pkg, "R"), recursive = TRUE)
  dir.create(file.path(pkg, "tests", "testthat"), recursive = TRUE)
  writeLines(c("Package: MkPrime", "Version: 0.0.0.9000", "Title: Stand-in",
               "Description: Stand-in.", "License: GPL-3",
               "Author: A", "Maintainer: A <a@example.com>",
               if (!is.null(sha)) paste("RemoteSha:", sha)),
             file.path(pkg, "DESCRIPTION"))
  writeLines("exportPattern('^[A-Z]')", file.path(pkg, "NAMESPACE"))
  writeLines(code, file.path(pkg, "R", "a.R"))
  writeLines(test, file.path(pkg, "tests", "testthat", "test-a.R"))
  old <- setwd(src)
  on.exit(setwd(old))
  utils::tar(file.path(study, "MkPrime_0.0.0.9000.tar.gz"), "MkPrime",
             compression = "gzip", tar = "internal")
}

## Runs a copy of the script with the study directory moved into `study`.
Run <- function(script, study) {
  lines <- readLines(file.path("data-raw/hamilton", script))
  if (.Platform$OS.type == "windows") {
    ## Git bash hands out /c/... paths, which R cannot read.
    lines <- append(lines, 'mktemp() { cygpath -m "$(command mktemp "$@")"; }', 1L)
  }
  local <- file.path(study, script)
  writeBin(charToRaw(paste0(paste(
    gsub("/nobackup/pjjg18/mkp-study", study, lines, fixed = TRUE),
    collapse = "\n"), "\n")), local)
  out <- suppressWarnings(system2(bash, shQuote(local),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else status, out = out)
}

InstalledSha <- function(study) {
  read.dcf(file.path(study, "lib", "MkPrime", "DESCRIPTION"), "RemoteSha")[[1L]]
}

broken <- "Sha <- function( {"

## ---- install_mkp.sh ---------------------------------------------------------
study <- Study("install")
Tarball(study, "old")
rc <- Run("install_mkp.sh", study)
ok("a good tarball installs and exits 0",
   rc$status == 0L && InstalledSha(study) == "old")
Tarball(study, "new", code = broken)
rc <- Run("install_mkp.sh", study)
ok("a failed install over an older build exits non-zero", rc$status != 0L)
ok("and does not report the old build as loaded",
   !any(grepl("loaded OK", rc$out, fixed = TRUE)))

study <- Study("unstamped")
Tarball(study, NULL)
rc <- Run("install_mkp.sh", study)
ok("a tarball without RemoteSha installs, with a warning",
   rc$status == 0L && any(grepl("no RemoteSha", rc$out, fixed = TRUE)))

## ---- mkp_check.slurm --------------------------------------------------------
Check <- function(name, ...) {
  study <- Study(name)
  Tarball(study, "old")
  stopifnot(Run("install_mkp.sh", study)$status == 0L)
  Tarball(study, "new", ...)
  c(Run("mkp_check.slurm", study), study = study)
}

rc <- Check("pass")
ok("passing tests exit 0", rc$status == 0L)
ok("the check leaves the shared library alone", InstalledSha(rc$study) == "old")
rc <- Check("fail", test = "test_that('a', expect_true(FALSE))")
ok("a failed expectation exits non-zero", rc$status != 0L)
rc <- Check("error", test = "test_that('a', stop('boom'))")
ok("a test that errors exits non-zero", rc$status != 0L)
rc <- Check("toplevel", test = "stop('boom')")
ok("a test file that errors outside test_that() exits non-zero",
   rc$status != 0L)
rc <- Check("empty", test = "")
ok("running no tests exits non-zero", rc$status != 0L)
rc <- Check("broken", code = broken)
ok("a failed install exits non-zero", rc$status != 0L)
ok("and tests nothing", !any(grepl("Total:", rc$out, fixed = TRUE)))

unlink(work, recursive = TRUE)
cat("\nALL CHECKS PASSED\n")
