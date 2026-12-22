# Load MkPrime for a heavy test without racing on the shared src/ tree.
#
# `pkgload::load_all()` compiles into `src/` **in place**. Under a SLURM array
# every task does that against the same tree, so they race on the same `.o` and
# `.dll`: SBC v9 lost 3 of 6 tasks to `MkPrime.so: file too short` (#15).
#
# The mitigation has been a convention — pre-build once on the login node before
# `sbatch` — and the failure mode when someone forgets is a partial array with
# no obvious cause, easily misread as a code failure. This makes it structural:
# under an array task, a tree that is not already compiled and current is a hard
# stop, so nothing ever starts a compile that a sibling task could corrupt.
#
# "Current" is decided by content, not by timestamp. `git archive` stamps every
# file with the commit time, so a tree refreshed to a commit older than its last
# build has sources that all predate a binary compiled from something else, and
# an mtime comparison (`pkgbuild::needs_compile()` included) calls that current
# (#549). `BuildMkPrime()` therefore records digests of what it compiled in
# `src/mkp-build.dcf`, and a tree without a matching record is not current.
#
# `load_all` is kept in preference to an installed package on purpose. A heavy
# test exists to exercise the branch's sources, and silently running an
# installed copy instead is SBC-HARNESS-006 all over again — the failure where
# six weeks of runs used a stale out-of-tree script without anyone noticing.
#
# Escape hatch: `MKP_ALLOW_COMPILE=1` permits compiling even inside an array
# task, for the case where you know only one task is running.

.mkpBuildProduct <- "\\.(o|sl|so|dylib|a|dll)(\\.[0-9]+)?$|^symbols\\.rds$"

.MkpStampFile <- function(pkgRoot) file.path(pkgRoot, "src", "mkp-build.dcf")

.MkpShlib <- function(pkgRoot) {
  file.path(pkgRoot, "src", paste0("MkPrime", .Platform$dynlib.ext))
}

# Files, relative to pkgRoot, that determine the shared object, and the R
# wrappers that must match it.
.MkpInputs <- function(pkgRoot) {
  Files <- function(folder) {
    file.path(folder, list.files(file.path(pkgRoot, folder), recursive = TRUE))
  }
  src <- Files("src")
  src <- src[!grepl(.mkpBuildProduct, basename(src)) &
               src != "src/mkp-build.dcf"]
  wrappers <- "R/RcppExports.R"
  c("DESCRIPTION", "NAMESPACE", src, Files("inst/include"),
    wrappers[file.exists(file.path(pkgRoot, wrappers))])
}

# When each LinkingTo package, whose headers are compiled in, was installed.
.MkpLinked <- function(pkgRoot) {
  linking <- read.dcf(file.path(pkgRoot, "DESCRIPTION"), "LinkingTo")[[1]]
  pkgs <- trimws(sub("\\(.*", "", strsplit(linking, ",", fixed = TRUE)[[1]]))
  # Return:
  vapply(pkgs[!is.na(pkgs)], function(pkg) {
    built <- suppressWarnings(utils::packageDescription(pkg, fields = "Built"))
    # Return:
    paste(pkg, built)
  }, character(1))
}

# One digest of the inputs, the linked packages and the shared object.
.MkpDigest <- function(pkgRoot, linked = .MkpLinked(pkgRoot),
                       shlib = .MkpShlib(pkgRoot)) {
  files <- sort(.MkpInputs(pkgRoot), method = "radix")
  listing <- tempfile("mkp-digest")
  on.exit(unlink(listing))
  writeLines(c(paste(tools::md5sum(file.path(pkgRoot, files)), files), linked,
               tools::md5sum(shlib)), listing)
  # Return:
  unname(tools::md5sum(listing))
}

# An archive has no .git, so its commit must be supplied by whoever unpacked it.
.MkpSourceSha <- function(pkgRoot, archiveSha = "") {
  if (!file.exists(file.path(pkgRoot, ".git"))) {
    return(if (nzchar(archiveSha)) archiveSha else "unknown")
  }
  sha <- tryCatch(suppressWarnings(system2(
    "git", c("-C", shQuote(pkgRoot), "describe", "--always", "--dirty",
             "--abbrev=40", shQuote("--exclude=*")),
    stdout = TRUE, stderr = FALSE
  )), error = function(e) character(0))
  # Return:
  if (length(sha) == 1) sha else "unknown"
}

# Only valid straight after a forced compile: stamping a tree that was merely
# found built would certify whatever binary happened to be there.
.WriteMkpStamp <- function(pkgRoot, sha, digest = .MkpDigest(pkgRoot)) {
  built <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  write.dcf(list(Sha = sha, Built = built, Digest = digest),
            .MkpStampFile(pkgRoot))
}

.ReadMkpStamp <- function(pkgRoot) {
  None <- function(e) c(Sha = NA, Built = NA, Digest = NA)
  # Return:
  tryCatch(read.dcf(.MkpStampFile(pkgRoot), c("Sha", "Built", "Digest"))[1, ],
           error = None, warning = None)
}

.MkpCompiledAndCurrent <- function(pkgRoot = ".") {
  digest <- .ReadMkpStamp(pkgRoot)[["Digest"]]
  # Return:
  !is.na(digest) && file.exists(.MkpShlib(pkgRoot)) &&
    digest == .MkpDigest(pkgRoot)
}

# One line naming the commit the shared object was built from.
MkpBuildLabel <- function(pkgRoot = ".") {
  stamp <- .ReadMkpStamp(pkgRoot)
  # Return:
  paste("shared object built from", stamp[["Sha"]], "at", stamp[["Built"]])
}

# Stop unless the shared object was built from the sources beside it.
AssertMkpCurrent <- function(pkgRoot = ".") {
  if (!.MkpCompiledAndCurrent(pkgRoot)) {
    stop(
      "Refusing to compile or run: MkPrime under ",
      normalizePath(pkgRoot, mustWork = FALSE), " is not built, or its\n",
      "  shared object was not built from the sources now in the tree.\n\n",
      "  Pre-build once on the login node, then resubmit:\n",
      "    cd <src> && MKP_BUILD_SHA=<commit> Rscript -e ",
      "'source(\"dev/red-team/heavy-tests/load-mkprime.R\"); BuildMkPrime()'\n",
      "  or submit dev/red-team/heavy-tests/submit-build.sh and give the array\n",
      "  --dependency=afterok:<its job id>. MKP_BUILD_SHA is needed only where\n",
      "  the tree has no .git; a bare load_all() leaves no build record.\n",
      "  MKP_ALLOW_COMPILE=1 lets an array of one task compile for itself.",
      call. = FALSE
    )
  }
  message("MkPrime ", MkpBuildLabel(pkgRoot))
}

# Compile from scratch, whatever the timestamps say, and record what was built.
#
# The compile runs in a private copy, and the record describes that copy: a
# second build, or an edit to the tree, cannot slip an object or a source into
# it, and anything that no longer matches the tree reads as stale.
BuildMkPrime <- function(pkgRoot = ".", quiet = FALSE,
                         archiveSha = Sys.getenv("MKP_BUILD_SHA")) {
  sha <- .MkpSourceSha(pkgRoot, archiveSha)
  copy <- tempfile("mkp-build")
  on.exit(unlink(copy, recursive = TRUE))
  files <- .MkpInputs(pkgRoot)
  for (folder in unique(dirname(file.path(copy, files)))) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  }
  if (!all(file.copy(file.path(pkgRoot, files), file.path(copy, files)))) {
    stop("Could not copy the sources to ", copy, call. = FALSE)
  }

  linked <- .MkpLinked(copy)
  # The tree's own RcppExports are compiled, so that a build never edits them.
  pkgbuild::compile_dll(copy, force = TRUE, compile_attributes = FALSE,
                        quiet = quiet)
  digest <- .MkpDigest(copy, linked)
  if (digest != .MkpDigest(pkgRoot, shlib = .MkpShlib(copy))) {
    stop("The sources, or a LinkingTo package, changed during the build.",
         call. = FALSE)
  }

  unlink(.MkpStampFile(pkgRoot))
  # Rename into place: overwriting would corrupt a job that has it mapped.
  shlib <- .MkpShlib(pkgRoot)
  incoming <- paste0(shlib, ".", Sys.getpid())
  on.exit(unlink(incoming), add = TRUE)
  if (!file.copy(.MkpShlib(copy), incoming) || !file.rename(incoming, shlib)) {
    stop("Could not replace ", shlib, call. = FALSE)
  }
  .WriteMkpStamp(pkgRoot, sha, digest)
  AssertMkpCurrent(pkgRoot)
}

LoadMkPrime <- function(pkgRoot = ".") {
  if (!.MkpCompiledAndCurrent(pkgRoot)) {
    # Tasks compiling together would corrupt each other's objects (#15).
    if (nzchar(Sys.getenv("SLURM_ARRAY_TASK_ID")) &&
          Sys.getenv("MKP_ALLOW_COMPILE") != "1") {
      AssertMkpCurrent(pkgRoot)
    }
    # MKP_BUILD_SHA may be left over from another build, so is not trusted here.
    BuildMkPrime(pkgRoot, quiet = TRUE, archiveSha = "")
  }

  # compile = FALSE: a re-stamped but unchanged source must not start a compile.
  pkgload::load_all(pkgRoot, compile = FALSE, quiet = TRUE)
  # With compile = FALSE, load_all() only warns if the shared object won't load.
  if (!"MkPrime" %in% names(getLoadedDLLs())) {
    stop("The MkPrime shared object could not be loaded.", call. = FALSE)
  }
  cat("MkPrime", MkpBuildLabel(pkgRoot), "\n")
  invisible("load_all")
}
