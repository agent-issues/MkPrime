#!/usr/bin/env Rscript
## Research-script defects of #628, on synthetic input. Nothing connects to
## Hamilton, and nothing is written outside a temporary directory.
##
## Run from the repository root:
##   Rscript data-raw/test_research_scripts.R

suppressPackageStartupMessages(library(ape))

ok <- function(label, cond) {
  cat(sprintf("%-60s %s\n", label, if (isTRUE(cond)) "PASS" else "*** FAIL"))
  if (!isTRUE(cond)) stop(label)
}

bash <- file.path(dirname(Sys.which("sh")), "bash")
repo <- normalizePath(".", winslash = "/")
work <- normalizePath(tempfile("research"), winslash = "/", mustWork = FALSE)
dir.create(work)
set.seed(1)

Rscript <- function(args, wd = repo) {
  old <- setwd(wd)
  on.exit(setwd(old))
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                  shQuote(args), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else status, out = out)
}

## ---- collate_results.R ------------------------------------------------------
summaries <- file.path(work, "summary")
dir.create(summaries)
Summary <- function(arm, rep, cid, kp = numeric(0)) {
  saveRDS(list(tree_idx = 1L, rep_idx = rep, arm = arm,
               tag = sprintf("t01_r%02d", rep), n_samples = 40L,
               n_trees_kept = length(cid), cid = cid, kObs = c(2L, 3L),
               char_idx = c(1L, 3L), kp_means = kp, incomplete = FALSE),
          file.path(summaries, sprintf("%s_t01_r%02d.rds", arm, rep)))
}
Summary("mk", 1L, c(0.2, 0.2))
Summary("mk", 2L, c(0.4, 0.4))
Summary("mkp_eg", 1L, c(0.5, 0.5), c(kPrime_1 = 2.5, kPrime_2 = 4))
rc <- Rscript(c("data-raw/collate_results.R", summaries, file.path(work, "out")))
ok("collate reads the summaries the summariser writes", rc$status == 0L)
tab <- read.csv(file.path(work, "out", "summary.csv"))
ok("one row per arm and dataset", nrow(tab) == 3L)
ok("delta is the arm's CID less Mk's",
   isTRUE(all.equal(tab$delta_cid_vs_mk[tab$arm == "mkp_eg"], 0.3)))
ok("a positive delta is reported as further from the true tree",
   any(grepl("positive = further from the true tree than Mk", rc$out,
             fixed = TRUE)) &&
     any(grepl("mkp_eg.*\\+0\\.3000", rc$out)))
u <- read.csv(file.path(work, "out", "u_estimates.csv"))
ok("u is k' - kObs per character",
   identical(u$char_idx, c(1L, 3L)) && isTRUE(all.equal(u$u_post_mean, c(.5, 1))))

## Some recorded summaries hold neither kObs nor char_idx.
old <- file.path(work, "old")
dir.create(old)
saveRDS(list(tree_idx = 1L, rep_idx = 1L, arm = "mk", n_samples = 40L,
             n_trees_kept = 2L, cid = c(0.2, 0.2), kp_means = numeric(0)),
        file.path(old, "mk_t01_r01.rds"))
writeLines("stale", file.path(old, "u_estimates.csv"))
rc <- Rscript(c("data-raw/collate_results.R", old))
tab <- read.csv(file.path(old, "summary.csv"))
ok("a summary without kObs has no character count, not zero",
   rc$status == 0L && is.na(tab$n_char) && is.na(tab$mean_kObs))
ok("an earlier u_estimates.csv is not left beside the new summary",
   !identical(readLines(file.path(old, "u_estimates.csv")), "stale"))

## ---- m131-analyse-warmup.R --------------------------------------------------
warmup <- file.path(work, "m131")
dir.create(warmup)
Result <- function(dataset, trace) {
  saveRDS(list(dataset = dataset, seed = 1L, nTip = 20L, nEdge = 37L,
               warmup_trace = trace),
          file.path(warmup, sprintf("m131_%s_seed1.rds", dataset)))
}
## A plateau 100 units below equilibrium, too short to move the whole-trace mean
## by the two units that count as too early.
Result("transient", c(rnorm(35, -1100), rnorm(1965, -1000)))
Result("stationary", rnorm(2000, -1000, 7))
## Four units low for most of the run: within the scatter of a short window.
Result("shallow", c(rnorm(1400, -1004, 7), rnorm(600, -1000, 7)))
rc <- Rscript(c("inst/hamilton/m131-analyse-warmup.R", warmup))
ok("warmup analysis runs", rc$status == 0L)
ana <- readRDS(file.path(warmup, "m131_analysis.rds"))
for (tab in ana[c("grid", "adaptive")]) {
  early <- tab$dataset == "transient" & tab$iter_detected <= 25 * 500
  ok("detection during a short transient is too early",
     any(early) && all(tab$classification[early] == "too_early"))
  shallow <- tab$dataset == "shallow" & tab$iter_detected <= 700 * 500
  ok("detection before a long shallow deficit is too early",
     any(shallow) && all(tab$classification[shallow] == "too_early"))
  ok("a stationary noisy trace is on time",
     all(tab$classification[tab$dataset == "stationary"] == "on_time"))
}

## ---- mkp-study-retrieve.R ---------------------------------------------------
## Builds the remote command from the script's own statements, without the
## connection, and runs it against local files.
remote <- file.path(work, "remote")
env <- new.env()
for (e in parse("inst/hamilton/mkp-study-retrieve.R")) {
  text <- paste(deparse(e), collapse = "\n")
  if (grepl("^(SAMPLE_DIRS|TAIL_LINES|remote_tmp) <-|build_cmd", text) &&
      !grepl("ssh", text, fixed = TRUE)) {
    env$REMOTE <- remote
    eval(e, env)
  }
}
Log <- function(dir, run, lines) {
  writeLines(lines, file.path(remote, dir,
                              sprintf("mkp_eg_run_%d.log", run)))
}
for (sd in env$SAMPLE_DIRS) {
  dir.create(file.path(remote, sd), recursive = TRUE)
  for (run in 1:2) Log(sd, run, c("Sample", "# note", "10", "20"))
}
Log(env$SAMPLE_DIRS[[1L]], 2L, character(0))
unlink(file.path(remote, env$SAMPLE_DIRS[[2L]], "mkp_eg_run_2.log"))
Log(env$SAMPLE_DIRS[[3L]], 2L, "# only a comment")
if (.Platform$OS.type == "windows") Sys.setenv(TAR_OPTIONS = "--force-local")
pack <- file.path(work, "pack.sh")
writeBin(charToRaw(gsub("/tmp", work,
                        paste(env$build_cmd, collapse = " && "), fixed = TRUE)),
         pack)
status <- system2(bash, shQuote(pack), stdout = FALSE, stderr = FALSE)
ok("an empty, absent or comment-only log does not abort the pack",
   status == 0L && file.exists(file.path(work, "mkp_eg_sample.tar.gz")))
packed <- file.path(work, "mkp_eg_sample")
ok("the other logs are packed without their comments",
   identical(readLines(file.path(packed, env$SAMPLE_DIRS[[6L]],
                                 "mkp_eg_run_2.log")),
             c("Sample", "Sample", "10", "20")))

## ---- process_pilot.R --------------------------------------------------------
pilot <- file.path(work, "pilot")
dir.create(file.path(pilot, "mkp", "dev", "m9-pilot", "syab07204"),
           recursive = TRUE)
dir.create(file.path(pilot, "neotrans", "inst", "wct"), recursive = TRUE)
## Leaf counts and outgroups of neotrans's well-corroborated trees.
shared <- c("Monodelphis", "Sarcophilus")
outgroups <- list("Ichthyornis", "aaCrocodylia", c("Tupaia", "Dermoptera"),
                  c("Didelphis", "Macropus"), shared, shared,
                  "Ornithorhynchus")
nLeaf <- c(19, 86, 26, 38, 32, 51, 18)
wct <- Map(function(out, n) {
  rtree(n, tip.label = c(out, paste0("x", seq_len(n - length(out)))))
}, outgroups, nLeaf)
Pilot <- function(order) {
  write.tree(structure(wct[order], class = "multiPhylo"),
             file.path(pilot, "neotrans", "inst", "wct",
                       "wellCorroboratedTrees.nwk"))
  Rscript(c(file.path(repo, "dev/m9-pilot/process_pilot.R"), "07204"),
          wd = file.path(pilot, "mkp"))
}
ok("trees in order pass the guard", Pilot(1:7)$status == 0L)
ok("07204 and 07205 swapped are refused",
   Pilot(c(1:4, 6:5, 7))$status != 0L)

## ---- ramp plots and checkout paths ------------------------------------------
analysis <- "dev/pilots/2026-05-12-prior-validation/analysis"
for (f in file.path(analysis, c("cid_eight_prior.R", "cid_nine_prior.R"))) {
  ok(paste(basename(f), "does not plot kObs + n as k = n"),
     !any(grepl("mk_kp1 = 1,", readLines(f), fixed = TRUE)))
}
scripts <- c(
  "data-raw/step6_profile_eg.R",
  file.path(analysis, c("cid_three_prior.R", "cid_four_prior.R",
                        "redteam_kprime_shape.R", "redteam_stratify.R")),
  Sys.glob("dev/red-team/heavy-tests/marginal-k/gibbs-p-*.R"),
  "dev/red-team/heavy-tests/marginal-k/run-phase2-overnight.sh",
  "dev/red-team/numerical/marginal-k-init-freeze.R"
)
for (f in scripts) {
  ok(paste(basename(f), "names no one machine's checkout"),
     !any(grepl("([A-Za-z]:|/c)/Users/", readLines(f))))
  if (grepl("\\.R$", f)) invisible(parse(f))
}

unlink(work, recursive = TRUE)
cat("\nALL CHECKS PASSED\n")
