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

.MkpShlib <- function() {
  file.path("src", paste0("MkPrime", .Platform$dynlib.ext))
}

.MkpRCode <- function(pkgRoot) {
  code <- list.files(file.path(pkgRoot, "R"), recursive = TRUE)
  c(if (length(code)) file.path("R", code), "NAMESPACE")
}

.MkpMd5 <- function(root, files) {
  files <- sort(files, method = "radix")
  md5 <- unname(tools::md5sum(file.path(root, files)))
  # Return:
  setNames(md5, files)
}

.MkpDigest <- function(md5) {
  listing <- tempfile("mkp-digest")
  on.exit(unlink(listing))
  writeLines(paste(md5, names(md5)), listing)
  # Return:
  unname(tools::md5sum(listing))
}

# Digest of the headers that LinkingTo packages contribute to the build.
.MkpLinkedDigest <- function(pkgRoot) {
  linking <- read.dcf(file.path(pkgRoot, "DESCRIPTION"), "LinkingTo")[[1]]
  pkgs <- if (!is.na(linking)) {
    trimws(sub("\\(.*", "", strsplit(linking, ",", fixed = TRUE)[[1]]))
  }
  md5 <- lapply(pkgs, function(pkg) {
    include <- system.file("include", package = pkg)
    if (!nzchar(include)) return(setNames("missing", pkg))
    headers <- .MkpMd5(include, list.files(include, recursive = TRUE))
    # Return:
    setNames(headers, file.path(pkg, names(headers)))
  })
  # Return:
  .MkpDigest(unlist(md5))
}

.MkpDigests <- function(root) {
  c(
    Inputs = .MkpDigest(.MkpMd5(root, .MkpInputs(root))),
    Binary = .MkpDigest(.MkpMd5(root, .MkpShlib())),
    Linked = .MkpLinkedDigest(root),
    RCode = .MkpDigest(.MkpMd5(root, .MkpRCode(root)))
  )
}

# An archive has no .git, so its commit must be supplied by whoever unpacked it.
.MkpSourceSha <- function(pkgRoot, archiveSha = "") {
  if (!file.exists(file.path(pkgRoot, ".git"))) {
    return(if (nzchar(archiveSha)) archiveSha else "unknown")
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
.WriteMkpStamp <- function(pkgRoot, sha, digests = .MkpDigests(pkgRoot)) {
  built <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  write.dcf(
    c(list(Sha = sha, Built = built), as.list(digests)),
    .MkpStampFile(pkgRoot)
  )
}

.ReadMkpStamp <- function(pkgRoot) {
  stampFile <- .MkpStampFile(pkgRoot)
  if (!file.exists(stampFile)) return(NULL)
  stamp <- tryCatch(read.dcf(stampFile), error = function(e) NULL)
  fields <- c("Sha", "Built", "Inputs", "Binary", "Linked", "RCode")
  if (is.null(stamp) || nrow(stamp) != 1 || !all(fields %in% colnames(stamp))) {
    return(NULL)
  }
  # Return:
  stamp[1, fields]
}

.MkpCompiledAndCurrent <- function(pkgRoot = ".") {
  stamp <- .ReadMkpStamp(pkgRoot)
  if (is.null(stamp) || !file.exists(file.path(pkgRoot, .MkpShlib()))) {
    return(FALSE)
  }
  compiled <- c("Inputs", "Binary", "Linked")
  # Return:
  identical(stamp[compiled], .MkpDigests(pkgRoot)[compiled])
}

# One line naming the commit the shared object was built from.
MkpBuildLabel <- function(pkgRoot = ".") {
  stamp <- .ReadMkpStamp(pkgRoot)
  if (is.null(stamp)) return("no build record")
  sameR <- identical(stamp["RCode"], .MkpDigests(pkgRoot)["RCode"])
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
#
# The compile runs in a private copy, and the record describes that copy: a
# second build, or an edit to the tree, cannot slip an object or a source into
# it, and anything that no longer matches the tree reads as stale.
BuildMkPrime <- function(pkgRoot = ".", quiet = FALSE,
                         archiveSha = Sys.getenv("MKP_BUILD_SHA")) {
  if (!requireNamespace("pkgbuild", quietly = TRUE)) {
    stop("Building MkPrime requires the pkgbuild package.", call. = FALSE)
  }
  sha <- .MkpSourceSha(pkgRoot, archiveSha)
  copy <- tempfile("mkp-build")
  on.exit(unlink(copy, recursive = TRUE))
  files <- c(.MkpInputs(pkgRoot), .MkpRCode(pkgRoot))
  for (folder in unique(dirname(file.path(copy, files)))) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  }
  if (!all(file.copy(file.path(pkgRoot, files), file.path(copy, files)))) {
    stop("Could not copy the sources to ", copy, call. = FALSE)
  }

  pkgbuild::compile_dll(copy, force = TRUE, quiet = quiet)

  # compile_dll() regenerates these; keep the tree's own if only line endings
  # differ, so that a build does not dirty a git checkout.
  for (file in c("src/RcppExports.cpp", "R/RcppExports.R")) {
    made <- file.path(copy, file)
    own <- file.path(pkgRoot, file)
    if (!file.exists(made)) next
    if (file.exists(own) && identical(readLines(own), readLines(made))) {
      file.copy(own, made, overwrite = TRUE)
    } else {
      file.copy(made, own, overwrite = TRUE)
    }
  }

  digests <- .MkpDigests(copy)
  unlink(.MkpStampFile(pkgRoot))
  # Rename into place: overwriting would corrupt a job that has it mapped.
  shlib <- file.path(pkgRoot, .MkpShlib())
  incoming <- paste0(shlib, ".", Sys.getpid())
  on.exit(unlink(incoming), add = TRUE)
  if (!file.copy(file.path(copy, .MkpShlib()), incoming) ||
        !file.rename(incoming, shlib)) {
    stop("Could not replace ", shlib, call. = FALSE)
  }
  .WriteMkpStamp(pkgRoot, sha, digests)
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
    if (inArray && Sys.getenv("MKP_ALLOW_COMPILE") != "1") {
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
