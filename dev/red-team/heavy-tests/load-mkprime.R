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

.mkpBuildProduct <- "\\.(o|sl|so|dylib|a|dll)$|^symbols\\.rds$"

.MkpStampFile <- function(pkgRoot) file.path(pkgRoot, "src", "mkp-build.dcf")

# Files, relative to pkgRoot, that determine the shared object.
.MkpInputs <- function(pkgRoot) {
  src <- list.files(file.path(pkgRoot, "src"), recursive = TRUE)
  src <- src[!grepl(.mkpBuildProduct, basename(src)) & src != "mkp-build.dcf"]
  include <- list.files(file.path(pkgRoot, "inst", "include"), recursive = TRUE)
  c(
    if (file.exists(file.path(pkgRoot, "DESCRIPTION"))) "DESCRIPTION",
    if (length(src)) file.path("src", src),
    if (length(include)) file.path("inst", "include", include)
  )
}

.MkpShlib <- function(pkgRoot) {
  shlib <- list.files(file.path(pkgRoot, "src"), "\\.(dll|so|dylib)$")
  if (length(shlib)) file.path("src", shlib)
}

.MkpRCode <- function(pkgRoot) {
  code <- list.files(file.path(pkgRoot, "R"), recursive = TRUE)
  c(if (length(code)) file.path("R", code), "NAMESPACE")
}

.MkpMd5 <- function(pkgRoot, files) {
  files <- sort(files, method = "radix")
  md5 <- unname(tools::md5sum(file.path(pkgRoot, files)))
  # Return:
  setNames(md5, files)
}

.MkpDigest <- function(pkgRoot, files) {
  md5 <- .MkpMd5(pkgRoot, files)
  listing <- tempfile("mkp-digest")
  on.exit(unlink(listing))
  writeLines(paste(md5, names(md5)), listing)
  # Return:
  unname(tools::md5sum(listing))
}

# An archive has no .git, so its commit must be supplied by whoever unpacked it.
.MkpSourceSha <- function(pkgRoot) {
  if (!file.exists(file.path(pkgRoot, ".git"))) {
    sha <- Sys.getenv("MKP_BUILD_SHA")
    return(if (nzchar(sha)) sha else "unknown")
  }
  Git <- function(...) {
    suppressWarnings(system2(
      "git", c("-C", shQuote(pkgRoot), ...), stdout = TRUE, stderr = FALSE
    ))
  }
  sha <- tryCatch(Git("rev-parse", "HEAD"), error = function(e) character(0))
  if (length(sha) != 1) return("unknown")
  dirty <- Git(
    "status", "--porcelain", "--", "src", "inst/include", "R", "DESCRIPTION",
    "NAMESPACE"
  )
  # Return:
  paste0(sha, if (length(dirty)) "-dirty")
}

# Only valid straight after a forced compile: stamping a tree that was merely
# found built would certify whatever binary happened to be there.
.WriteMkpStamp <- function(pkgRoot, sha = .MkpSourceSha(pkgRoot)) {
  write.dcf(
    list(
      Sha = sha,
      Built = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      Inputs = .MkpDigest(pkgRoot, .MkpInputs(pkgRoot)),
      Binary = .MkpDigest(pkgRoot, .MkpShlib(pkgRoot)),
      RCode = .MkpDigest(pkgRoot, .MkpRCode(pkgRoot))
    ),
    .MkpStampFile(pkgRoot)
  )
}

.ReadMkpStamp <- function(pkgRoot) {
  stampFile <- .MkpStampFile(pkgRoot)
  if (!file.exists(stampFile)) return(NULL)
  stamp <- tryCatch(read.dcf(stampFile), error = function(e) NULL)
  fields <- c("Sha", "Built", "Inputs", "Binary", "RCode")
  if (is.null(stamp) || nrow(stamp) != 1 || !all(fields %in% colnames(stamp))) {
    return(NULL)
  }
  # Return:
  stamp[1, fields]
}

.MkpCompiledAndCurrent <- function(pkgRoot = ".") {
  stamp <- .ReadMkpStamp(pkgRoot)
  shlib <- .MkpShlib(pkgRoot)
  # Return:
  !is.null(stamp) && length(shlib) > 0 &&
    identical(stamp[["Binary"]], .MkpDigest(pkgRoot, shlib)) &&
    identical(stamp[["Inputs"]], .MkpDigest(pkgRoot, .MkpInputs(pkgRoot)))
}

# One line naming the commit the shared object was built from.
MkpBuildLabel <- function(pkgRoot = ".") {
  stamp <- .ReadMkpStamp(pkgRoot)
  if (is.null(stamp)) return("no build record")
  sameR <- identical(stamp[["RCode"]], .MkpDigest(pkgRoot, .MkpRCode(pkgRoot)))
  # Return:
  paste0(
    "built from ", stamp[["Sha"]], " at ", stamp[["Built"]],
    if (!sameR) " (R code has changed since)"
  )
}

.mkpBuildHelp <- paste0(
  "  Pre-build once on the login node, then resubmit:\n",
  "    cd <src> && MKP_BUILD_SHA=<commit> Rscript -e ",
  "'source(\"dev/red-team/heavy-tests/load-mkprime.R\"); BuildMkPrime()'\n",
  "\n",
  "  Or submit the build as a dependency, which SLURM enforces:\n",
  "    BUILD=$(MKP_BUILD_SHA=<commit> sbatch --parsable ",
  "dev/red-team/heavy-tests/submit-build.sh)\n",
  "    sbatch --dependency=afterok:$BUILD <array script>\n",
  "\n",
  "  MKP_BUILD_SHA is needed only where the tree has no .git.\n",
  "  A bare pkgload::load_all() leaves no build record, so does not count.\n"
)

# Stop unless the shared object was built from the sources beside it.
AssertMkpCurrent <- function(pkgRoot = ".") {
  if (!.MkpCompiledAndCurrent(pkgRoot)) {
    stop(
      "MkPrime under ", normalizePath(pkgRoot, mustWork = FALSE),
      " is not built, or its\n",
      "  shared object was not built from the sources now in the tree.\n\n",
      .mkpBuildHelp,
      call. = FALSE
    )
  }
  message("MkPrime ", MkpBuildLabel(pkgRoot))
}

# Compile from scratch, whatever the timestamps say, and record what was built.
BuildMkPrime <- function(pkgRoot = ".", quiet = FALSE) {
  if (!requireNamespace("pkgbuild", quietly = TRUE)) {
    stop("Building MkPrime requires the pkgbuild package.", call. = FALSE)
  }
  unlink(.MkpStampFile(pkgRoot))
  pkgbuild::clean_dll(pkgRoot)
  # make would reuse an object file that postdates its source.
  left <- list.files(
    file.path(pkgRoot, "src"), .mkpBuildProduct, recursive = TRUE
  )
  if (length(left)) {
    stop("Could not remove old build products: ", toString(left), call. = FALSE)
  }

  before <- .MkpMd5(pkgRoot, .MkpInputs(pkgRoot))
  pkgbuild::compile_dll(pkgRoot, force = TRUE, quiet = quiet)
  after <- .MkpMd5(pkgRoot, .MkpInputs(pkgRoot))
  # compile_dll() regenerates RcppExports.cpp before it compiles.
  generated <- "src/RcppExports.cpp"
  if (!identical(
    before[setdiff(names(before), generated)],
    after[setdiff(names(after), generated)]
  )) {
    stop("Sources changed while MkPrime was compiling; rebuild.", call. = FALSE)
  }
  .WriteMkpStamp(pkgRoot)
  AssertMkpCurrent(pkgRoot)
}

LoadMkPrime <- function(pkgRoot = ".") {
  # pkgload imports pkgbuild, so a missing pkgbuild lands here too.
  if (!requireNamespace("pkgload", quietly = TRUE)) {
    stop(
      "Heavy tests load MkPrime from source, which requires pkgload and ",
      "pkgbuild.\n  Install both; an installed MkPrime is not used instead, ",
      "as it may not match this tree.",
      call. = FALSE
    )
  }

  if (!.MkpCompiledAndCurrent(pkgRoot)) {
    inArray <- nzchar(Sys.getenv("SLURM_ARRAY_TASK_ID"))
    if (inArray && !nzchar(Sys.getenv("MKP_ALLOW_COMPILE"))) {
      stop(
        "Refusing to compile inside SLURM array task ",
        Sys.getenv("SLURM_ARRAY_TASK_ID"), ".\n",
        "  src/ under ", normalizePath(pkgRoot, mustWork = FALSE),
        " is not built, or its\n",
        "  shared object was not built from the sources now in the tree.\n",
        "  Every task in this array would compile into the same directory and\n",
        "  corrupt each other's objects (#15; SBC v9 lost 3 of 6 tasks this ",
        "way).\n\n",
        .mkpBuildHelp,
        "\n",
        "  Set MKP_ALLOW_COMPILE=1 to override (only when one task is running).",
        call. = FALSE
      )
    }
    BuildMkPrime(pkgRoot, quiet = TRUE)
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
