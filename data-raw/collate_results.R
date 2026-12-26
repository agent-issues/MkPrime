#!/usr/bin/env Rscript
# collate_results.R
# Aggregates the per-task summaries written by hamilton/summarize_streamed.R,
# `<arm>_t??_r??.rds`, into two analysis-ready CSVs.
#
# Outputs written to <out_dir>:
#   summary.csv      – one row per arm and dataset (tree × rep):
#                        CID statistics and sample counts
#   u_estimates.csv  – one row per arm, dataset and variable character:
#                        kObs and posterior mean u
#   missing.txt      – summaries absent from the 26 × 10 grid, for each arm found
#
# Usage (run from mkp/ root):
#   Rscript data-raw/collate_results.R [summary_dir] [out_dir] [data_root]
#
#   summary_dir  directory containing the summaries
#                (default: data-raw/hamilton-results)
#   out_dir      where to write CSVs
#                (default: same as summary_dir)
#   data_root    [optional] local copy of tree-inference data root;
#                when supplied, n_tips and total_tree_length are read
#                from tree_NN/tree.nwk and added to summary.csv

suppressPackageStartupMessages(library(ape))

# ---- Arguments ---------------------------------------------------------------
args        <- commandArgs(trailingOnly = TRUE)
summary_dir <- if (length(args) >= 1L) args[[1L]] else "data-raw/hamilton-results"
out_dir     <- if (length(args) >= 2L) args[[2L]] else summary_dir
data_root   <- if (length(args) >= 3L) args[[3L]] else NULL

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== MkPrime validation: collate results ===\n")
cat(sprintf("  summary_dir : %s\n", summary_dir))
cat(sprintf("  out_dir     : %s\n", out_dir))
if (!is.null(data_root))
  cat(sprintf("  data_root   : %s (tree properties enabled)\n", data_root))

# ---- Load --------------------------------------------------------------------
files <- list.files(summary_dir, "^.+_t[0-9]+_r[0-9]+\\.rds$",
                    full.names = TRUE)
if (!length(files)) stop("No <arm>_tNN_rMM.rds files in ", summary_dir)

results <- lapply(files, function(f) {
  r <- tryCatch(readRDS(f), error = function(e) {
    message(sprintf("  FAILED %s: %s", basename(f), conditionMessage(e)))
    NULL
  })
  # run_one.R's own results carry the same names, but no CID.
  if (!is.null(r) && is.null(r$cid)) {
    stop(basename(f), " is not a summary written by summarize_streamed.R")
  }
  r
})
cat(sprintf("\nLoaded %d of %d summaries\n",
            sum(lengths(results) > 0L), length(files)))
results <- results[lengths(results) > 0L]

arm  <- vapply(results, `[[`, "", "arm")
tree <- vapply(results, function(r) as.integer(r$tree_idx), 0L)
rep_ <- vapply(results, function(r) as.integer(r$rep_idx), 0L)

grid <- expand.grid(arm = sort(unique(arm)), rep = 1:10, tree = 1:26,
                    stringsAsFactors = FALSE)
missing_tags <- setdiff(
  sprintf("%s_t%02d_r%02d.rds", grid$arm, grid$tree, grid$rep),
  sprintf("%s_t%02d_r%02d.rds", arm, tree, rep_)
)
writeLines(missing_tags, file.path(out_dir, "missing.txt"))
cat(sprintf("  Missing from the grid: %d (see missing.txt)\n",
            length(missing_tags)))

# ---- One row per arm and dataset ---------------------------------------------
tree_props <- function(tree_idx) {
  f <- if (!is.null(data_root)) {
    file.path(data_root, sprintf("tree_%02d/tree.nwk", tree_idx))
  }
  if (is.null(f) || !file.exists(f)) {
    return(data.frame(n_tips = NA_integer_, total_tree_length = NA_real_))
  }
  tr <- ape::read.tree(f)
  data.frame(n_tips = ape::Ntip(tr), total_tree_length = sum(tr$edge.length))
}

summary_df <- do.call(rbind, lapply(seq_along(results), function(i) {
  r <- results[[i]]
  cbind(
    data.frame(arm = arm[i], tree_idx = tree[i], rep_idx = rep_[i]),
    tree_props(tree[i]),
    data.frame(
      n_char        = if (length(r$kObs)) length(r$kObs) else NA,
      n_samples     = r$n_samples,
      n_trees_kept  = r$n_trees_kept,
      incomplete    = if (is.null(r$incomplete)) NA else r$incomplete,
      mean_cid      = mean(r$cid, na.rm = TRUE),
      median_cid    = median(r$cid, na.rm = TRUE),
      mean_kObs     = if (length(r$kObs)) mean(r$kObs) else NA_real_,
      mean_u_post   = if (length(r$kp_means) && length(r$kObs)) {
        mean(r$kp_means) - mean(r$kObs)
      } else NA_real_
    )
  )
}))

dataset <- paste(summary_df$tree_idx, summary_df$rep_idx)
mk <- summary_df$arm == "mk"
summary_df$delta_cid_vs_mk <- summary_df$mean_cid -
  summary_df$mean_cid[mk][match(dataset, dataset[mk])]
summary_df <- summary_df[order(summary_df$arm, summary_df$tree_idx,
                               summary_df$rep_idx), ]

# ---- One row per arm, dataset and character -----------------------------------
# Characters are paired on char_idx. A summary without it predates the
# recorded character order (#54), so its k' cannot be paired with kObs.
hasKp <- lengths(lapply(results, `[[`, "kp_means")) > 0L
paired <- hasKp & vapply(results, function(r) {
  length(r$char_idx) == length(r$kObs) && length(r$kp_means) == length(r$kObs)
}, FALSE)
if (any(hasKp & !paired)) {
  cat(sprintf("  k' left out of u_estimates.csv, unpaired: %d summaries\n",
              sum(hasKp & !paired)))
}
u_df <- do.call(rbind, c(list(data.frame(
  arm = character(0), tree_idx = integer(0), rep_idx = integer(0),
  char_idx = integer(0), kObs = integer(0), u_post_mean = numeric(0)
)), lapply(which(paired), function(i) {
  r <- results[[i]]
  data.frame(arm = arm[i], tree_idx = tree[i], rep_idx = rep_[i],
             char_idx = r$char_idx, kObs = r$kObs,
             u_post_mean = unname(r$kp_means) - r$kObs)
})))

write.csv(summary_df, file.path(out_dir, "summary.csv"), row.names = FALSE)
cat(sprintf("\nWrote summary.csv      (%d rows)\n", nrow(summary_df)))
write.csv(u_df, file.path(out_dir, "u_estimates.csv"), row.names = FALSE)
cat(sprintf("Wrote u_estimates.csv  (%d rows)\n", nrow(u_df)))

# ---- Quick summary stats -----------------------------------------------------
cat("\n--- CID by arm; delta positive = further from the true tree than Mk ---\n")
for (a in unique(summary_df$arm)) {
  d <- summary_df[summary_df$arm == a, ]
  delta <- d$delta_cid_vs_mk[!is.na(d$delta_cid_vs_mk)]
  cat(sprintf("  %-12s n=%3d  mean CID %.4f  median %.4f", a, nrow(d),
              mean(d$mean_cid), median(d$mean_cid)))
  if (a != "mk" && length(delta)) {
    cat(sprintf("  delta %+.4f  closer than Mk in %d / %d",
                mean(delta), sum(delta < 0), length(delta)))
  }
  cat("\n")
}

cat("\nDone.\n")
