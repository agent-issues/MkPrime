#!/usr/bin/env Rscript
# Checks for the race-safe loader in load-mkprime.R (#15).
#
# Run from the repository root:
#   Rscript dev/red-team/heavy-tests/test-load-mkprime.R
#
# MkPrime itself is never compiled or loaded: the guard is exercised against
# fabricated src/ trees, and the build against a one-function toy package.

source("dev/red-team/heavy-tests/load-mkprime.R")

ok <- function(label, cond) {
  cat(sprintf("%-58s %s\n", label, if (isTRUE(cond)) "PASS" else "*** FAIL"))
  if (!isTRUE(cond)) stop(label)
}

Write <- function(root, file, text, mtime) {
  path <- file.path(root, file)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(text, path)
  Sys.setFileTime(path, as.POSIXct(mtime, tz = "UTC"))
}

# A fake package root, built (if `shlib`) in February from January's sources.
MakeTree <- function(shlib = TRUE, stamp = shlib) {
  root <- tempfile("pkg")
  Write(root, "DESCRIPTION", "Package: MkPrime", "2026-01-01")
  Write(root, "NAMESPACE", "useDynLib(MkPrime)", "2026-01-01")
  Write(root, "R/a.R", "a <- 1", "2026-01-01")
  Write(root, "src/mcmc.cpp", "int main() { return 0; }", "2026-01-01")
  Write(root, "src/Makevars", "PKG_CXXFLAGS = -O2", "2026-01-01")
  Write(root, "inst/include/MkPrime/k.h", "#define K 1", "2026-01-01")
  if (shlib) Write(root, .MkpShlib(), "binary", "2026-02-01")
  if (stamp) .WriteMkpStamp(root, sha = "abc123")
  # Return:
  root
}

# A built tree in which `file` then becomes `text`, dated `mtime`.
Changed <- function(file, text, mtime) {
  root <- MakeTree()
  Write(root, file, text, mtime)
  # Return:
  root
}

built   <- MakeTree()
stale   <- Changed("src/mcmc.cpp", "int main() { return 1; }", "2026-03-01")
unbuilt <- MakeTree(shlib = FALSE)

ok("a compiled, current tree is current",  .MkpCompiledAndCurrent(built))
ok("a tree with a newer source is stale", !.MkpCompiledAndCurrent(stale))
ok("a tree with no shared object is not built",
   !.MkpCompiledAndCurrent(unbuilt))
ok("a nonexistent src/ is not built",
   !.MkpCompiledAndCurrent(tempfile("nothing")))
ok("a newer inst/include header is stale (#549)",
   !.MkpCompiledAndCurrent(
     Changed("inst/include/MkPrime/k.h", "#define K 2", "2026-03-01")
   ))
ok("sources replaced by older-dated ones are stale (#549)",
   !.MkpCompiledAndCurrent(
     Changed("src/mcmc.cpp", "int main() { return 2; }", "2025-12-01")
   ))
ok("a header replaced by an older-dated one is stale (#549)",
   !.MkpCompiledAndCurrent(
     Changed("inst/include/MkPrime/k.h", "#define K 0", "2025-12-01")
   ))
ok("a leftover source file is stale",
   !.MkpCompiledAndCurrent(
     Changed("src/deleted.cpp", "int f() { return 0; }", "2025-12-01")
   ))
ok("a swapped shared object is stale",
   !.MkpCompiledAndCurrent(Changed(.MkpShlib(), "other", "2026-04-01")))
ok("a shared object with no build record is stale",
   !.MkpCompiledAndCurrent(MakeTree(stamp = FALSE)))
ok("a truncated build record is stale",
   !.MkpCompiledAndCurrent(Changed("src/mkp-build.dcf", "Sha: x", "2026-02-01")))
ok("identical sources with new timestamps are current",
   .MkpCompiledAndCurrent(
     Changed("src/mcmc.cpp", "int main() { return 0; }", "2026-03-01")
   ))

ok("the build record names its commit", grepl("abc123", MkpBuildLabel(built)))
ok("the label flags R code changed since the build",
   grepl("R code has changed",
         MkpBuildLabel(Changed("R/a.R", "a <- 2", "2025-12-01"))))
ok("a tree with no .git is labelled with the commit it is given",
   .MkpSourceSha(built, "def456") == "def456" &&
     .MkpSourceSha(built) == "unknown")
ok("AssertMkpCurrent passes a current tree",
   is.null(suppressMessages(AssertMkpCurrent(built))))
ok("AssertMkpCurrent stops on a stale tree",
   inherits(try(AssertMkpCurrent(stale), silent = TRUE), "try-error"))

# The guard's decision, without ever reaching pkgload.
WouldRefuse <- function(root, arrayTask = "3", allowCompile = "") {
  old <- Sys.getenv(c("SLURM_ARRAY_TASK_ID", "MKP_ALLOW_COMPILE"),
                    names = TRUE, unset = NA)
  on.exit({
    for (nm in names(old)) {
      if (is.na(old[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv,
                                                          setNames(list(old[[nm]]), nm))
    }
  }, add = TRUE)
  Sys.setenv(SLURM_ARRAY_TASK_ID = arrayTask, MKP_ALLOW_COMPILE = allowCompile)
  res <- tryCatch(LoadMkPrime(root), error = function(e) conditionMessage(e))
  is.character(res) && grepl("Refusing to compile", res)
}

ok("refuses an unbuilt tree inside an array task", WouldRefuse(unbuilt))
ok("refuses a stale tree inside an array task",    WouldRefuse(stale))
ok("names the pre-build command in the message",
   grepl("BuildMkPrime()",
         tryCatch({
           Sys.setenv(SLURM_ARRAY_TASK_ID = "3", MKP_ALLOW_COMPILE = "")
           LoadMkPrime(unbuilt)
         }, error = conditionMessage), fixed = TRUE))
ok("points at the dependency submission too",
   grepl("--dependency=afterok",
         tryCatch({
           Sys.setenv(SLURM_ARRAY_TASK_ID = "3", MKP_ALLOW_COMPILE = "")
           LoadMkPrime(unbuilt)
         }, error = conditionMessage)))

# Outside an array — a login node, or a single task — nothing is refused,
# because there is no sibling to race with.
WouldCompile <- function(root, arrayTask, allowCompile) {
  env <- environment(LoadMkPrime)
  build <- env$BuildMkPrime
  on.exit(assign("BuildMkPrime", build, envir = env))
  assign(
    "BuildMkPrime", function(...) stop("reached the compiler"), envir = env
  )
  Sys.setenv(SLURM_ARRAY_TASK_ID = arrayTask, MKP_ALLOW_COMPILE = allowCompile)
  # Return:
  tryCatch(LoadMkPrime(root), error = conditionMessage) ==
    "reached the compiler"
}
ok("MKP_ALLOW_COMPILE=1 overrides the refusal",
   WouldCompile(unbuilt, arrayTask = "3", allowCompile = "1"))
ok("outside an array an unbuilt tree is compiled",
   WouldCompile(unbuilt, arrayTask = "", allowCompile = ""))
ok("outside an array a stale tree is recompiled",
   WouldCompile(stale, arrayTask = "", allowCompile = ""))
Sys.unsetenv("SLURM_ARRAY_TASK_ID")
Sys.unsetenv("MKP_ALLOW_COMPILE")

# A linked package's headers are compiled in too.
lib <- tempfile("lib")
Write(lib, "hdr/DESCRIPTION", c("Package: hdr", "Version: 1.0"), "2026-01-01")
Write(lib, "hdr/include/h.h", "#define H 1", "2026-01-01")
oldPaths <- .libPaths()
.libPaths(c(lib, oldPaths))
linked <- MakeTree(shlib = TRUE, stamp = FALSE)
Write(linked, "DESCRIPTION", c("Package: MkPrime", "LinkingTo: hdr (>= 1.0)"),
      "2026-01-01")
.WriteMkpStamp(linked, sha = "abc123")
ok("unchanged LinkingTo headers are current", .MkpCompiledAndCurrent(linked))
Write(lib, "hdr/include/h.h", "#define H 2", "2025-12-01")
ok("a changed LinkingTo header is stale", !.MkpCompiledAndCurrent(linked))
.libPaths(oldPaths)

# A real package whose compiled `val()` returns `K` from its header.
RealTree <- function(makevars = "") {
  root <- tempfile("real")
  Write(root, "DESCRIPTION", c(
    "Package: MkPrime", "Version: 0.0.1", "Title: Toy", "Description: Toy.",
    "Author: Nobody", "Maintainer: Nobody <no@example.com>", "License: GPL-3"
  ), "2026-01-01")
  Write(root, "NAMESPACE", "useDynLib(MkPrime, val)", "2026-01-01")
  Write(root, "R/val.R", "Val <- function() .Call(val)", "2026-01-01")
  Write(root, "src/val.c", c(
    "#include <Rinternals.h>", "#include \"../inst/include/MkPrime/k.h\"",
    "SEXP val(void) { return ScalarInteger(K); }"
  ), "2026-01-01")
  Write(root, "src/Makevars", makevars, "2026-01-01")
  Write(root, "inst/include/MkPrime/k.h", "#define K 1", "2026-01-01")
  # Return:
  root
}
Build <- function(root) {
  tryCatch(suppressMessages(BuildMkPrime(root, quiet = TRUE)),
           error = conditionMessage)
}

real <- RealTree()
# An object newer than its source, as a killed or concurrent build leaves.
Write(real, "src/val.o", "not an object file", "2027-01-01")
ok("a build ignores objects already in src/",
   is.null(Build(real)) && .MkpCompiledAndCurrent(real))
Sys.setFileTime(file.path(real, "src", "val.c"), as.POSIXct("2027-01-01"))
shlib <- file.path(real, .MkpShlib())
before <- file.info(shlib)[c("mtime", "size")]
Sys.setenv(SLURM_ARRAY_TASK_ID = "3")
LoadMkPrime(real)
Sys.unsetenv("SLURM_ARRAY_TASK_ID")
ok("an array task loads a current tree without compiling",
   asNamespace("MkPrime")$Val() == 1L &&
     identical(before, file.info(shlib)[c("mtime", "size")]))

edited <- RealTree()
header <- normalizePath(file.path(edited, "inst/include/MkPrime/k.h"), "/")
Write(edited, "src/Makevars", c(
  "all: $(SHLIB) edit", "edit:",
  sprintf("\techo '#define K 2' > '%s'", header)
), "2026-01-01")
msg <- Build(edited)
ok("a source edited during the compile leaves the tree stale",
   readLines(header) == "#define K 2" && grepl("not built from", msg) &&
     !.MkpCompiledAndCurrent(edited))

broken <- RealTree()
Build(broken)
Write(broken, "inst/include/MkPrime/k.h", "#define K 3", "2025-12-01")
stale <- !.MkpCompiledAndCurrent(broken)
ok("a rebuild replaces a stale shared object",
   stale && is.null(Build(broken)) && .MkpCompiledAndCurrent(broken))
Write(broken, "src/val.c", "syntax error", "2026-01-01")
Build(broken)
ok("a failed build leaves the tree stale", !.MkpCompiledAndCurrent(broken))

# A missing pkgbuild also makes pkgload unloadable.
requireNamespace <- function(...) FALSE
ok("without pkgload or pkgbuild, loading stops",
   grepl("requires pkgload and pkgbuild",
         tryCatch(LoadMkPrime(built), error = conditionMessage)))
ok("without pkgbuild, building stops and keeps the old record", {
  msg <- tryCatch(BuildMkPrime(built), error = conditionMessage)
  grepl("requires the pkgbuild", msg) && .MkpCompiledAndCurrent(built)
})
rm(requireNamespace)

cat("\nALL CHECKS PASSED\n")
