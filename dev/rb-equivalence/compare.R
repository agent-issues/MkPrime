#!/usr/bin/env Rscript
# Cross-sampler equivalence test for one (pid, model) cell.
#
# Usage:
#   Rscript dev/rb-equivalence/compare.R <pid> <model> \
#     [--target-rhat=1.025] [--target-ess=256] [--tolerance=0.25] [--alpha=0.05]
#     [--scale-tolerance=1.25] [--split-tolerance=0.125] [--max-trees=256] [--out-dir=dev/rb-equivalence/out]
#
# --max-trees caps the trees per source used to pick the pooled median tree
# and to report tree ESS; both are quadratic in the pool. CID to that median
# is still gated on every post-burn-in tree, so the median is only a shared
# reference point. The default equals --target-ess: N subsampled trees
# rarely give a tree ESS above N, so a lower cap would hide whether a
# source reached the target.
#
# Loads mkprime_<pid>_<model>.rds and rb_<pid>_<model>.rds. GateCell()
# (R/gate.R) checks, for each scalar parameter and for CID to the pooled median
# tree, each sampler's own convergence, cross-sampler rank-normalised R-hat, a
# standardised mean difference and the ratio of the two posteriors' spreads;
# and, by tip name, the frequency of every split. `alpha` is the family-wise
# false-FAIL rate of those mean, spread and split tests together.
#
# A test that could miss a difference of its tolerance makes the cell
# UNDERPOWERED, not PASS: `tolerance` posterior SDs between means, a
# `scale-tolerance`-fold ratio of spreads (log scale for the scalars), or
# `split-tolerance` between a split's two frequencies. The default 0.125 is
# 0.25 SD of a split present in half of all trees. So does a split whose own ESS
# is below --target-ess.
#
# CID to the median is gated like a scalar (own ESS > --target-ess and R-hat <
# --target-rhat, so tree convergence does gate); the Frechet tree ESS per
# source is reported only.
# Writes one row per (param) to out/summary.csv, one row per (source) to
# out/summary_tree.csv and one row per split to out/splits_<pid>_<model>.csv.
# Exit status: 0 PASS, 1 FAIL, 2 UNDERPOWERED,
# 3 ERROR (the script itself failed: no verdict; the message is appended to
# out/summary_errors.csv).

# An uncaught error would exit 1, indistinguishable from a FAIL verdict
# (agent-issues/MkPrime#519, RB-247): exit 3 and leave a record instead.
options(error = function() {
  msg <- gsub("\\s+", " ", geterrmessage())
  cat(sprintf("\n[compare] ERROR (no verdict): %s\n", msg))
  try({
    outDir <- if (exists("opt")) opt$out_dir else "."
    dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
    AppendCsv(data.frame(pid = get0("pid", ifnotfound = NA_character_),
                         model = get0("model", ifnotfound = NA_character_),
                         error = msg,
                         timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                         stringsAsFactors = FALSE),
              file.path(outDir, "summary_errors.csv"))
  }, silent = TRUE)
  quit(status = 3L)
})

suppressPackageStartupMessages({
  library(ape)
  library(MkPrime)
  library(TreeDist)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: compare.R <pid> <model> [opts]")
pid <- args[[1]]
model <- args[[2]]

script_dir <- (function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- a[grep("^--file=", a)]
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})()
source(file.path(script_dir, "R", "utils.R"))
source(file.path(script_dir, "R", "gate.R"))

opt <- list(target_rhat = 1.025, target_ess = 256, tolerance = 0.25,
            scale_tolerance = 1.25, split_tolerance = 0.125,
            alpha = 0.05, max_trees = 256,
            out_dir = file.path(script_dir, "out"))
# target_rhat = 1.025 is the canonical equivalence threshold. Cross-sampler
# rhat above this currently flags two known source-level asymmetries (see
# dev/rb-equivalence/notes/cross-sampler-rhat-investigation.md) which are
# treated as bugs to fix, not noise to absorb.
for (a in args[-(1:2)]) {
  kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L) stop("Bad option: ", a)
  opt[[gsub("-", "_", kv[[1]])]] <- kv[[2]]
}
opt$target_rhat <- as.numeric(opt$target_rhat)
opt$target_ess <- as.numeric(opt$target_ess)
opt$tolerance <- as.numeric(opt$tolerance)
opt$scale_tolerance <- as.numeric(opt$scale_tolerance)
opt$split_tolerance <- as.numeric(opt$split_tolerance)
opt$alpha <- as.numeric(opt$alpha)
opt$max_trees <- as.integer(opt$max_trees)


# --- Load both rds ---------------------------------------------------------

mk_path <- file.path(opt$out_dir, sprintf("mkprime_%s_%s.rds", pid, model))
rb_path <- file.path(opt$out_dir, sprintf("rb_%s_%s.rds", pid, model))
stopifnot(file.exists(mk_path), file.exists(rb_path))
mk <- readRDS(mk_path)
rb <- readRDS(rb_path)

# --- Sanity asserts --------------------------------------------------------

# model_spec is read from the MkPrimeModel object and from the Rev script RB
# ran, not hard-coded (RB-109).
AssertSameSetup(mk, rb)
AssertMkRunTargets(mk$posterior, opt$target_rhat, opt$target_ess)
if (!identical(mk$host, rb$host)) {
  warning(sprintf("HOST MISMATCH (wall-clock not comparable): mk=%s rb=%s",
                  mk$host, rb$host))
}

# agent-issues/MkPrime#214: refuse to compare cells that weren't provably fed
# the same k/nChar/taxa (both sides get this from the shared cellinfo_*.rds
# cache written by render_rev.R / run_mkprime.R, so a match here means the
# equality check already passed at run time -- this just refuses to compare
# if either rds predates that fix and has no cell_info at all).
if (is.null(mk$cell_info) || is.null(rb$cell_info)) {
  stop(
    "cell_info missing from mkprime and/or rb rds -- rerun run_mkprime.R / ",
    "render_rev.R + post_rb.R (agent-issues/MkPrime#214); refusing to ",
    "compare a cell with no data-provenance guarantee."
  )
}
if (!identical(mk$cell_info, rb$cell_info)) {
  stop("cell_info mismatch between mkprime and rb rds -- the two samplers ",
       "were not fed the same data/k/taxa for this cell (agent-issues/MkPrime#214).")
}

# agent-issues/MkPrime#519 (RB-243): the mkprime rds must come from the
# MkPrime build installed now. (The rendered Rev's hash is checked at
# render -> post_rb time, RB-244.)
CheckProvenance(mk$provenance)
if (is.na(rb$provenance$revHash %||% NA_character_)) {
  warning("rb rds has no revHash -- the Rev script RB ran is unverified.")
}

# agent-issues/MkPrime#215: a resumed MkPrime run's wall_ratio is not
# comparable (wall_total only times the resumed segment).
if (isTRUE(mk$resumed)) {
  warning("mk$resumed is TRUE: wall_ratio for this cell is not meaningful ",
          "(wall_total only covers the resumed segment).")
}

# --- Extract per-source scalar samples (MkP) -------------------------------

mk_scalar_per_run <- mk$per_run_scalars
if (is.null(mk_scalar_per_run) || !length(mk_scalar_per_run)) {
  stop("mk$per_run_scalars missing; rerun run_mkprime.R with the streamed-log fix")
}
AssertScalarsPresent(mk_scalar_per_run, "mkprime")
AssertScalarsPresent(rb$per_run_scalars, "rb")

# --- Subsample trees to common N per source (bounds the median's O(N^2)) ---

mk_trees <- mk$per_run_trees
if (is.null(mk_trees) || !length(mk_trees)) {
  stop("mk$per_run_trees missing; rerun run_mkprime.R")
}
source_lengths <- lengths(c(mk_trees, rb$per_run_trees))
n_common <- min(source_lengths, opt$max_trees) # nolint: object_name_linter. # file-wide snake_case
cat(sprintf("[compare] %d tree sources; common N = %d\n",
            length(source_lengths), n_common))
source_labels <- c(paste0("mkp_", seq_along(mk_trees)),
                   paste0("rb_", seq_along(rb$per_run_trees)))

mk_trees_sub <- lapply(mk_trees, Subsample, n = n_common)
rb_trees_sub <- lapply(rb$per_run_trees, Subsample, n = n_common)
all_trees_list <- c(mk_trees_sub, rb_trees_sub)
names(all_trees_list) <- source_labels

# Flatten into one multiPhylo
pooled <- do.call(c, lapply(all_trees_list, function(x) {
  if (inherits(x, "multiPhylo")) x else structure(x, class = "multiPhylo")
}))

# Median = pool tree minimising sum CID to all others
dmat <- as.matrix(TreeDist::ClusteringInfoDistance(pooled, normalize = TRUE))
median_idx <- which.min(rowSums(dmat))
median_tree <- pooled[[median_idx]]
cat(sprintf("[compare] Pooled median tree: index %d / %d (sum-CID = %.3f)\n",
            median_idx, length(pooled), sum(dmat[median_idx, ])))

# Per-source CID-to-median, on every post-burn-in tree
CidToMedian <- function(trs) {
  as.numeric(TreeDist::ClusteringInfoDistance(trs, median_tree, normalize = TRUE))
}
mkCid <- lapply(mk_trees, CidToMedian)
rbCid <- lapply(rb$per_run_trees, CidToMedian)

# --- Gate -----------------------------------------------------------------

cell <- GateCell(mk_scalar_per_run, rb$per_run_scalars, mkCid, rbCid,
                 mk_trees, rb$per_run_trees, opt$target_rhat, opt$target_ess,
                 alpha = opt$alpha, tolerance = opt$tolerance,
                 scaleTolerance = opt$scale_tolerance,
                 splitTolerance = opt$split_tolerance)

# --- Tree ESS per source (reporting only) ---------------------------------

tree_ess_per_source <- vapply(all_trees_list, function(trs) {
  e <- try(
    MkPrime::TreeESS(trs, frechet = TRUE)[["frechetCorrelationESS"]],
    silent = TRUE
  )
  if (inherits(e, "try-error") || !is.finite(e)) NA_real_ else as.numeric(e)
}, numeric(1))

# --- Assemble long summary ------------------------------------------------

# agent-issues/MkPrime#215 (RB-107, last bullet): summary.csv previously
# de-duplicated purely on (pid, model, param), so a stale row could not be
# told apart from a current one. cellinfo_hash + mkp_git_sha let a reader
# (or a future automated check) see whether two rows for the same cell came
# from the same data/code, without changing the de-dup key itself -- the
# newest run for a cell is still what should win.
cellinfo_hash <- rlang::hash(mk$cell_info)

# RevBayes always runs to srMaxTime, so its time to target is pro-rated from
# its ESS (RB-112) to the ESS the MkPrime run targeted, so both walls are to
# the same target; MkPrime's is NA unless it stopped on convergence.
mkRunEss <- mk$posterior$mcmc$minEss %||% opt$target_ess
wallRbEst <- rb$wall_total * mkRunEss / rb$diag_scalar$minEss
rows <- data.frame(
  pid = pid, model = model,
  cell$gate,
  wall_mkp = mk$wall_to_target %||% NA_real_,
  wall_mkp_tree_target_est = mk$wall_to_tree_target_estimated %||% NA_real_,
  wall_rb_est = wallRbEst,
  wall_ratio = (mk$wall_to_target %||% NA_real_) / wallRbEst,
  cellinfo_hash = cellinfo_hash,
  mkp_git_sha = mk$provenance$gitSha %||% NA_character_,
  mkprime_sha = mk$provenance$mkprimeSha %||% NA_character_,
  mkp_resumed = isTRUE(mk$resumed),
  stringsAsFactors = FALSE
)

tree_rows <- data.frame(
  pid = pid, model = model,
  source = names(tree_ess_per_source),
  tree_ess = as.numeric(tree_ess_per_source),
  cellinfo_hash = cellinfo_hash,
  stringsAsFactors = FALSE
)

cat(sprintf(paste0(
  "\n=== summary: tolerance %.2f SD, %.2fx spread, %.3f split frequency; ",
  "family-wise alpha %.3f; target R-hat < %.3f, ESS > %g ===\n"),
  opt$tolerance, opt$scale_tolerance, opt$split_tolerance, opt$alpha,
  opt$target_rhat, opt$target_ess))
print(rows, row.names = FALSE, digits = 4)
cat("\n=== tree ESS per source ===\n")
print(tree_rows, row.names = FALSE, digits = 4)

# --- Append to global summary CSVs ----------------------------------------

AppendCsv(rows, file.path(opt$out_dir, "summary.csv"))
AppendCsv(tree_rows, file.path(opt$out_dir, "summary_tree.csv"))
write.csv(cell$splits, row.names = FALSE,
          file.path(opt$out_dir, sprintf("splits_%s_%s.csv", pid, model)))

cat(sprintf("\n[compare] Updated %s and summary_tree.csv\n",
            file.path(opt$out_dir, "summary.csv")))

# --- Exit status: 0 PASS, 1 FAIL, 2 UNDERPOWERED; no exemptions -----------

ReportRows <- function(rows) {
  for (i in seq_len(nrow(rows))) {
    cat(paste0("  ", DescribeRow(rows[i, ]), "\n"), sep = "")
  }
}
failed <- rows[rows$verdict == "FAIL", ]
if (nrow(failed)) {
  cat("\n[compare] FAIL\n")
  ReportRows(failed)
  quit(status = 1L)
}
weak <- rows[rows$verdict == "UNDERPOWERED", ]
if (nrow(weak)) {
  cat("\n[compare] UNDERPOWERED: run both samplers longer\n")
  ReportRows(weak)
  quit(status = 2L)
}
cat(sprintf(paste0(
  "\n[compare] PASS: no difference found; tests had 80%% power to see %.2f SD ",
  "between means, a %.2fx ratio of spreads and %.3f in a split's frequency\n"),
  opt$tolerance, opt$scale_tolerance, opt$split_tolerance))
