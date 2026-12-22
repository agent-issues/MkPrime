# Character-order and grid helpers. No package dependency, so test-align.R can source this alone.

CharIdxFromFiles <- function(files) {
  as.integer(sub("^chr([0-9]+)\\.nex$", "\\1", basename(files)))
}

# Rows of ground_truth.csv in the sampler's character order, joined on char_idx.
AlignGroundTruth <- function(gt, charIdx) {
  stopifnot(!anyDuplicated(gt$char_idx), !anyDuplicated(charIdx),
            all(charIdx %in% gt$char_idx))
  gt[match(charIdx, gt$char_idx), , drop = FALSE]
}

# Seeds per (tree, arm) when the on/off grid is complete; stops, naming the
# missing cells, otherwise. A cell killed by its time limit writes no .rds.
CheckCompleteGrid <- function(d, treeIdx, arms = c("on", "off")) {
  counts <- table(factor(d$tree, levels = treeIdx), factor(d$arm, levels = arms))
  nSeeds <- max(counts)
  short <- which(counts != nSeeds, arr.ind = TRUE)
  if (nSeeds == 0L || nrow(short)) {
    stop("Incomplete grid (expected ", nSeeds, " seeds per tree and arm): ",
         paste(sprintf("tree %s %s has %d", rownames(counts)[short[, 1]],
                       colnames(counts)[short[, 2]], counts[short]),
               collapse = "; "),
         ". Rerun 02b to fill the gaps.", call. = FALSE)
  }
  nSeeds
}

BuildId <- function(build) {
  sha <- build$remoteSha
  if (is.null(sha) || is.na(sha)) "unrecorded" else sha
}

.WarnDirty <- function(id) {
  if (any(endsWith(id, "-dirty"))) {
    warning("A dirty build's commit does not identify its code.",
            call. = FALSE)
  }
}

# An existing cell is reused only if the running build made it.
CheckCellBuild <- function(cellBuild, build, file) {
  if (BuildId(cellBuild) != BuildId(build)) {
    stop(file, " was made by build ", BuildId(cellBuild), ", not ",
         BuildId(build), "; move it aside to rerun.", call. = FALSE)
  }
  .WarnDirty(BuildId(build))
  if (BuildId(build) == "unrecorded") {
    warning(file, " is reused, but no build commit is recorded to match it.",
            call. = FALSE)
  }
}

# Cells from different builds cannot be pooled; maxTime-truncated cells and an
# unrecorded build are reported.
CheckCells <- function(files, builds, stopReasons) {
  ids <- vapply(builds, BuildId, character(1))
  if (length(unique(ids)) > 1L) {
    n <- table(ids)
    stop("Cells come from different builds: ",
         paste(sprintf("%s (%d)", names(n), n), collapse = ", "), call. = FALSE)
  }
  .WarnDirty(ids)
  if (any(ids == "unrecorded")) {
    warning("No cell records its build commit.", call. = FALSE)
  }
  cut <- stopReasons %in% "max_time"
  if (any(cut)) {
    warning(sum(cut), " cell(s) stopped on maxTime: ",
            paste(basename(files[cut]), collapse = ", "), call. = FALSE)
  }
}
