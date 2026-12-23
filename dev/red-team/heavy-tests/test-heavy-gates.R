#!/usr/bin/env Rscript
# Checks that the gibbs-spr-db, funnel-stress and subtree-swap-db harnesses and
# the Hamilton install script cannot read green when they should not (#390).
#
# Run from the repository root:
#   Rscript dev/red-team/heavy-tests/test-heavy-gates.R
#
# Nothing here loads MkPrime or runs a harness: the verdict logic is lifted out
# of gibbs-spr-db.R by name, and the other checks read the scripts' source.

ok <- function(label, cond) {
  cat(sprintf("%-66s %s\n", label, if (isTRUE(cond)) "PASS" else "*** FAIL"))
  if (!isTRUE(cond)) stop(label)
}

hdir <- "dev/red-team/heavy-tests"

## ---- gibbs-spr-db verdict and exit status -----------------------------------
src <- parse(file.path(hdir, "gibbs-spr-db.R"))
env <- new.env(parent = globalenv())
for (e in src) {
  if (is.call(e) && identical(as.character(e[[1L]]), "<-") &&
      is.name(e[[2L]]) &&
      as.character(e[[2L]]) %in%
      c(".Verdict", ".VerdictStatus", "requiredFloorC", "requiredAccept",
        ".PowerFloor", ".CheckArgs", ".OutDir", ".CommitStamp")) {
    eval(e, envir = env)
  }
}
ok("verdict logic found in the script",
   is.function(env$.Verdict) && is.function(env$.VerdictStatus))

V <- function(genOk = TRUE, ctrlOk = TRUE, fixedOk = TRUE, q1Fail = FALSE,
              q2Fail = FALSE, powerFloorC = 0.95, accept = 0.58)
  env$.Verdict(genOk, ctrlOk, fixedOk, q1Fail, q2Fail, powerFloorC, accept)

ok("clean run with a power floor is PASS", V() == "PASS")
ok("a failing control is WARN", V(ctrlOk = FALSE) == "WARN")
ok("a failing generator self-check is WARN", V(genOk = FALSE) == "WARN")
ok("no power floor is INCONCLUSIVE", V(powerFloorC = NA_real_) == "INCONCLUSIVE")
ok("a floor of c = 0.75 is INCONCLUSIVE", V(powerFloorC = 0.75) == "INCONCLUSIVE")
ok("a floor of c = 0.9 is PASS", V(powerFloorC = 0.9) == "PASS")
ok("a gibbs_spr that never moves is INCONCLUSIVE",
   V(accept = 0) == "INCONCLUSIVE")

rungs <- c(0.95, 0.90, 0.75, 0.50, 0)
Floor <- function(...) env$.PowerFloor(rungs, c(...))
ok("the floor is the closest to exact of an unbroken run of detections",
   Floor(FALSE, TRUE, TRUE, TRUE, TRUE) == 0.9 &&
     Floor(TRUE, TRUE, TRUE, TRUE, TRUE) == 0.95)
ok("a lone detection above a missed rung does not count",
   Floor(TRUE, FALSE, TRUE, TRUE, TRUE) == 0.75)
ok("no detection gives no floor",
   is.na(Floor(FALSE, FALSE, FALSE, FALSE, FALSE)))

Bad <- function(...) {
  inherits(try(env$.CheckArgs(c(...)), silent = TRUE), "try-error")
}
ok("known arguments are accepted",
   !Bad(character(0)) && !Bad("--quick", "--reps", "600", "--n", "5"))
ok("a mistyped or incomplete argument stops the run",
   Bad("--reps=600") && Bad("--quik") && Bad("--sweeps"))

ok("an underpowered FAIL is still FAIL",
   V(q1Fail = TRUE, powerFloorC = 0.5) == "FAIL")
ok("gibbs_spr failing is FAIL", V(q1Fail = TRUE) == "FAIL")
ok("a composite br_* arm failing is FAIL, not PASS", V(q2Fail = TRUE) == "FAIL")
ok("PASS exits 0", env$.VerdictStatus("PASS") == 0L)
ok("FAIL exits non-zero", env$.VerdictStatus("FAIL") != 0L)
ok("WARN exits non-zero", env$.VerdictStatus("WARN") != 0L)
ok("INCONCLUSIVE exits non-zero", env$.VerdictStatus("INCONCLUSIVE") != 0L)

tracked <- "root/dev/red-team/heavy-tests/gibbs-spr-db-results"
Dir <- function(quick = FALSE, nTip = 6L, nReps = 20000L, nSweeps = 150L,
                refMult = 10L)
  env$.OutDir("root", quick, nTip, nReps, nSweeps, refMult)
ok("the full default writes the tracked verdict", Dir() == tracked)
ok("--reps 5000 does not write the tracked verdict",
   Dir(nReps = 5000L) != tracked)
ok("--quick does not write the tracked verdict",
   Dir(quick = TRUE, nReps = 600L, nSweeps = 40L, refMult = 8L) != tracked)
ok("nor does another --reps, --sweeps, --n or --ref-mult",
   all(c(Dir(nReps = 600L), Dir(nSweeps = 40L), Dir(nTip = 5L),
         Dir(refMult = 2L)) != tracked))

toy <- tempfile("stamp")
dir.create(toy)
Git <- function(...) {
  system2("git", c("-C", shQuote(toy), "-c", "core.fsmonitor=false",
                   "-c", "user.name=t", "-c",
                   "user.email=t@t", "-c", "core.autocrlf=false", ...),
          stdout = TRUE, stderr = FALSE)
}
invisible(Git("init", "-q"))
writeLines("a", file.path(toy, "f"))
invisible(Git("add", "f"))
invisible(Git("commit", "-q", "--no-verify", "-m", "a"))
head1 <- Git("rev-parse", "HEAD")
ok("a clean tree is stamped with its commit", env$.CommitStamp(toy) == head1)
invisible(Git("config", "core.autocrlf", "input"))
writeBin(charToRaw("a\r\n"), file.path(toy, "f"))
ok("rewritten line endings are not dirt", env$.CommitStamp(toy) == head1)
writeLines("b", file.path(toy, "f"))
ok("a modified tree is marked dirty",
   env$.CommitStamp(toy) == paste0(head1, "-dirty"))
invisible(Git("checkout", "-q", "--", "f"))
dir.create(file.path(toy, "src"))
writeLines("x", file.path(toy, "src", "new.cpp"))
ok("an untracked source file is dirt",
   env$.CommitStamp(toy) == paste0(head1, "-dirty"))
ok("outside a repository the commit is unknown",
   env$.CommitStamp(file.path(toy, "absent")) == "unknown")
unlink(toy, recursive = TRUE, force = TRUE)

gsrc <- readLines(file.path(hdir, "gibbs-spr-db.R"))
ok("gibbs-spr-db loads through load-mkprime.R",
   any(grepl("LoadMkPrime(", gsrc, fixed = TRUE)) &&
     !any(grepl("^\\s*(pkgload|devtools)::load_all", gsrc)))

## ---- funnel-stress pins what its contrast does not vary ---------------------
fsrc <- parse(file.path(hdir, "funnel-stress-hyperprior-sigma.R"))
Calls <- function(x, name) {
  if (is.call(x)) {
    c(if (identical(x[[1L]], as.name(name))) list(x),
      unlist(lapply(as.list(x), Calls, name), recursive = FALSE))
  }
}
modelCalls <- unlist(lapply(fsrc, Calls, "MkPrimeModel"), recursive = FALSE)
ok("funnel-stress builds exactly one model", length(modelCalls) == 1L)
pinned <- names(as.list(modelCalls[[1L]]))
ok("it pins nCat and expSteps", all(c("nCat", "expSteps") %in% pinned))
ok("it no longer prints a headline claimed for NEWS.md",
   !any(grepl("NEWS", readLines(file.path(hdir,
                                          "funnel-stress-hyperprior-sigma.R")))))

## ---- subtree-swap-db is marked retired --------------------------------------
swapR  <- readLines(file.path(hdir, "subtree-swap-db.R"), n = 12L)
swapSh <- readLines(file.path(hdir, "submit-swap-db-n6.sh"))
ok("subtree-swap-db.R header says RETIRED", any(grepl("RETIRED", swapR)))
ok("submit-swap-db-n6.sh says RETIRED", any(grepl("RETIRED", swapSh)))
sh <- file.path(hdir, "submit-swap-db-n6.sh")
# On Windows, PATH may resolve "bash" to WSL's, which cannot read these paths.
winBash <- "C:/Program Files/Git/bin/bash.exe"
bash <- if (file.exists(winBash)) winBash else "bash"
oldGuard <- Sys.getenv("MKP_RUN_RETIRED", unset = NA)
Sys.setenv(MKP_RUN_RETIRED = "")
out <- suppressWarnings(system2(bash, shQuote(sh), stdout = TRUE,
                                stderr = TRUE))
if (is.na(oldGuard)) Sys.unsetenv("MKP_RUN_RETIRED") else
  Sys.setenv(MKP_RUN_RETIRED = oldGuard)
ok("the submit script refuses to run unless MKP_RUN_RETIRED=1",
   !is.null(attr(out, "status")) && attr(out, "status") != 0L &&
     any(grepl("retired", out)))

## ---- data.table floor in install_dt.R ---------------------------------------
dt <- paste(readLines("data-raw/hamilton/install_dt.R"), collapse = "\n")
ok("install_dt.R reinstalls a data.table older than 1.16.0",
   grepl("1.16.0", dt, fixed = TRUE) && grepl("packageVersion", dt, fixed = TRUE))

cat("\nALL CHECKS PASSED\n")
