#!/usr/bin/env Rscript
# Runs the heavy-test gates on fabricated bad results, which they must reject
# (#622, #623, #627). The drivers are the real ones; only MkPrime is stubbed, so
# nothing is compiled and no chain is run.
#
# Run from the repository root:
#   Rscript dev/red-team/heavy-tests/test-gate-verdicts.R
# Needs ape and TreeTools; data.table and MkPrime for check_kprime_order.R.

repo <- normalizePath(".", winslash = "/")
HT <- "dev/red-team/heavy-tests"
MK <- file.path(HT, "marginal-k")
stopifnot(dir.exists(MK))

failed <- character(0L)
ok <- function(label, cond) {
  cat(sprintf("%-68s %s\n", label, if (isTRUE(cond)) "PASS" else "*** FAIL"))
  if (!isTRUE(cond)) failed <<- c(failed, label)
}

# Top-level definition from a script, evaluated without running the script.
Definition <- function(path, name, env) {
  hit <- Filter(function(e) {
    is.call(e) && identical(e[[1L]], as.name("<-")) &&
      identical(e[[2L]], as.name(name))
  }, as.list(parse(path, keep.source = FALSE)))
  stopifnot(length(hit) == 1L)
  eval(hit[[1L]], env)
  get(name, env)
}

# A scratch tree holding what the drivers source, with MkPrime stubbed.
Sandbox <- function(stub = character(0L)) {
  wd <- tempfile("gate")
  dir.create(file.path(wd, MK), recursive = TRUE)
  dir.create(file.path(wd, HT, "kprime-viability"))
  for (f in file.path(HT, c("run-stamp.R", "kprime-viability/T-EG-C-forward.R"))) {
    if (file.exists(f)) file.copy(f, file.path(wd, f))
  }
  writeLines(c("LoadMkPrime <- function(pkgRoot = '.') invisible('stub')", stub),
             file.path(wd, HT, "load-mkprime.R"))
  wd
}

# Run `script` from the repository inside `wd`, with only the `env` given.
Run <- function(wd, script, args = character(0L), env = character(0L)) {
  clear <- c("MARGINAL_K_SBC_NSHARD", "MARGINAL_K_SBC_SHARD",
             "MARGINAL_K_SBC_AGGREGATE", "MARGINAL_K_SBC_OUTDIR",
             "MARGINAL_K_SBC_SEEDBASE", "MARGINAL_K_SBC_QUICK",
             "MARGINAL_K_SBC_RUN_ID", "SLURM_ARRAY_JOB_ID",
             "SLURM_ARRAY_TASK_ID", "MKP_BUILD_SHA", "MARGINAL_K_OVL_EXTRA",
             "MARGINAL_K_OVL_QUICK", "MARGINAL_K_OVL_CELL")
  Sys.unsetenv(clear)
  if (length(env)) do.call(Sys.setenv, as.list(env))
  old <- setwd(wd)
  on.exit({
    setwd(old)
    Sys.unsetenv(clear)
  })
  out <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    c(shQuote(file.path(repo, script)), args), stdout = TRUE, stderr = TRUE
  ))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else status,
       text = paste(out, collapse = "\n"))
}

Read <- function(...) {
  path <- file.path(...)
  if (file.exists(path)) readLines(path) else "<absent>"
}

## ---- #623: what names the commit --------------------------------------------
if (file.exists(file.path(HT, "run-stamp.R"))) {
  source(file.path(HT, "run-stamp.R"))
}
tree <- tempfile("tree")
dir.create(tree)
git <- function(...) {
  system2("git", c("-C", shQuote(tree), "-c", "user.name=t", "-c",
                   "user.email=t@t.invalid", "-c",
                   "core.fsmonitor=false", ...), stdout = FALSE,
          stderr = FALSE)
}
Commit <- function(sha = "") {
  Sys.setenv(MKP_BUILD_SHA = sha)
  on.exit(Sys.unsetenv("MKP_BUILD_SHA"))
  if (exists("RunCommit")) RunCommit(tree) else "none"
}
writeLines("a", file.path(tree, "f"))
git("init", "-q")
git("add", "f")
git("commit", "-q", "--no-verify", "-m", "m")
ok("a clean checkout names its commit", nchar(Commit()) == 40L)
dir.create(file.path(tree, "src"))
write.dcf(list(Sha = "built"), file.path(tree, "src", "mkp-build.dcf"))
ok("an older build record does not name the commit", nchar(Commit()) == 40L)
writeLines("b", file.path(tree, "f"))
ok("a dirty tree names no commit", identical(Commit(), NA_character_))
ok("MKP_BUILD_SHA beats a stale HEAD", identical(Commit("new"), "new"))

## ---- #622: sbc.R's floor on good sims and on ranks per parameter -----------
sbcR <- file.path(HT, "sbc.R")
ArmVerdict <- function(nGood, nP = nGood, mode = "full", nSim = 200L) {
  env <- new.env(parent = globalenv())
  env$mode <- mode
  env$N_SIM <- nSim
  env$L_SAMPLES <- 100L
  env$seedBase <- 1L
  env$outRoot <- tempfile("arm")
  env$ArmSeedOffset <- function(armName) 0L
  env$.adP <- function(x) 0.5
  env$.runOneSim <- function(arm, i, seed) {
    if (i > nGood) return(list(skipped = TRUE, reason = "x"))
    ranks <- list(tree_length = i %% 101L)
    if (i <= nP) ranks$p <- i %% 101L
    list(skipped = FALSE, L = 100L, wall = 0, ranks = ranks)
  }
  Run <- Definition(sbcR, ".runArm", env)
  arm <- list(name = "a", model = "Mkp", prior = "geometric", expect = "PASS")
  invisible(utils::capture.output(res <- Run(arm)))
  res$verdict
}
ok("sbc.R: 3 good sims of 200 is FAIL_EXEC", ArmVerdict(3L) == "FAIL_EXEC")
ok("sbc.R: 179 good sims of 200 is FAIL_EXEC", ArmVerdict(179L) == "FAIL_EXEC")
ok("sbc.R: 180 good sims of 200 can pass", ArmVerdict(180L) == "PASS")
ok("sbc.R: a parameter ranked in half the sims is a FAIL",
   ArmVerdict(200L, nP = 100L) == "FAIL")
ok("sbc.R: quick mode still needs only 3 of 5",
   ArmVerdict(3L, mode = "quick", nSim = 5L) == "EXEC_OK")

wd <- Sandbox()
r <- Run(wd, sbcR, c("--quick", "--arm", "MkNT_geometric", "--out", "out"))
ok("sbc.R exits non-zero when no sim completes",
   r$status != 0L && grepl("FAIL_EXEC", r$text))

if (requireNamespace("MkPrime", quietly = TRUE)) {
  wd <- Sandbox(c(
    "MkPrimeData <- function(x, ...) x",
    "MkPrimeModel <- function(...) NULL",
    "MkPrimeMCMC <- function(...) NULL",
    "RunMkPrime <- function(...) list(samples = cbind(tree_length = runif(100)))"
  ))
  r <- Run(wd, sbcR, c("--quick", "--arm", "MkNT_geometric", "--out", "out"))
  ok("sbc.R does not pass an arm whose rate_log_sd is missing",
     r$status != 0L && grepl("FAIL_EXEC", r$text))
} else {
  cat("(rate_log_sd check skipped: needs MkPrime)\n")
}

## ---- #623, #627: the marginal-k SBC drivers ---------------------------------
drivers <- file.path(MK, c(marginal = "T-SBC-marginal-geometric.R",
                           sampled = "T-SBC-sampled-geometric.R"))
names(drivers) <- c("marginal", "sampled")

N <- 200L
PERM <- (seq_len(N) * 7L) %% N + 1L
# Ranks out of L = 133: uniform at g = 1, skewed low as g grows.
Ranks <- function(g) floor(((PERM - 0.5) / N) ^ g * 134)
AdP <- function(ranks) {
  x <- (ranks + 0.5) / 134
  if (requireNamespace("goftest", quietly = TRUE)) {
    goftest::ad.test(x, null = "punif")$p.value
  } else {
    suppressWarnings(stats::ks.test(x, "punif")$p.value)
  }
}
skew <- Find(function(g) {
  p <- AdP(Ranks(g))
  p > 0.03 && p < 0.3
}, seq(1.02, 2, by = 0.01))
stopifnot(!is.null(skew), AdP(Ranks(1)) > 0.4, AdP(Ranks(4)) < 0.001)

Stamp <- function(runId, commit = "abc") {
  list(runId = runId, commit = commit, mode = "full", seedBase = 20260528L)
}
# 40 shards of 5 sims; `stamps` gives the stamp of each, NULL for none.
Shards <- function(wd, gTl = 1, gRls = 1, gP = 1,
                   stamps = rep(list(Stamp("new")), 40L)) {
  dir <- file.path(wd, "out", "shards")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tl <- Ranks(gTl)
  rls <- Ranks(gRls)
  p <- Ranks(gP)
  for (k in seq_along(stamps)) {
    idx <- (k - 1L) * 5L + 1:5
    shard <- list(idx = idx, results = lapply(idx, function(i) {
      list(skipped = FALSE, L = 133L, p_true = 0.5,
           ranks = list(tree_length = tl[i], rate_log_sd = rls[i], p = p[i]))
    }))
    shard$stamp <- stamps[[k]]
    saveRDS(shard, file.path(dir, sprintf("sims-shard-%03d.rds", k - 1L)))
  }
}
Aggregate <- function(wd, driver, runId = "new") {
  env <- c(MARGINAL_K_SBC_NSHARD = "40", MARGINAL_K_SBC_AGGREGATE = "1",
           MARGINAL_K_SBC_OUTDIR = "out")
  if (!is.null(runId)) env <- c(env, MARGINAL_K_SBC_RUN_ID = runId)
  Run(wd, driver, env = env)
}
Verdicts <- function(wd) {
  vapply(c("verdict-headline.txt", "verdict-strict.txt"),
         function(f) Read(wd, "out", f)[[1L]], "", USE.NAMES = FALSE)
}

for (arm in names(drivers)) {
  Case <- function(label, cond) ok(paste0(arm, " SBC: ", label), cond)
  driver <- drivers[[arm]]
  Fresh <- function(...) {
    wd <- Sandbox()
    Shards(wd, ...)
    wd
  }

  wd <- Fresh()
  r <- Aggregate(wd, driver)
  Case("40 good shards of this run pass",
       r$status == 0L && identical(Verdicts(wd), c("PASS", "PASS")))

  stale <- rep(list(Stamp("new")), 40L)
  stale[1:3] <- list(Stamp("old"), Stamp("old"), NULL)
  wd <- Fresh(stamps = stale)
  r <- Aggregate(wd, driver)
  Case("old and unstamped shards are not merged",
       grepl("185 / 200", r$text) && grepl("NOT MERGED", r$text))

  stale[1:5] <- list(Stamp("old"))
  wd <- Fresh(stamps = stale)
  writeLines("PASS", file.path(wd, "out", "verdict-headline.txt"))
  r <- Aggregate(wd, driver)
  Case("5 old shards leave too few sims, and no PASS behind",
       r$status != 0L &&
         identical(Verdicts(wd), rep("INSUFFICIENT_SIMS", 2L)))
  Case("the earlier verdict is kept under another name",
       length(list.files(file.path(wd, "out"),
                         "^verdict-headline\\.txt\\.superseded-")) == 1L)

  for (old in list(Stamp("old"), NULL)) {
    wd <- Fresh(stamps = rep(list(old), 40L))
    r <- Aggregate(wd, driver)
    Case(paste(if (is.null(old)) "unstamped" else "another run's",
               "shards alone fail"), r$status != 0L)
  }

  mixed <- rep(list(Stamp("new")), 40L)
  mixed[[7L]] <- Stamp("new", "def")
  wd <- Fresh(stamps = mixed)
  writeLines("PASS", file.path(wd, "out", "verdict-headline.txt"))
  r <- Aggregate(wd, driver)
  Case("shards from two commits are refused",
       r$status != 0L && identical(Verdicts(wd), rep("INCOMPLETE", 2L)))

  wd <- Fresh()
  Case("aggregating needs the run id",
       Aggregate(wd, driver, runId = NULL)$status != 0L)

  wd <- Fresh(gTl = 4)
  r <- Aggregate(wd, driver)
  Case("a FAIL exits 1", r$status == 1L && Verdicts(wd)[[1L]] == "FAIL")

  wd <- Fresh(gTl = skew, gP = skew)
  r <- Aggregate(wd, driver)
  Case("rate_log_sd alone cannot supply the AD > 0.4",
       r$status == 2L && Verdicts(wd)[[1L]] == "MARGINAL")
  Case("the retired Model B prior is not printed",
       !any(grepl("kObs_i + Geo", Read(wd, "out", "verdict.txt"), fixed = TRUE)))

  wd <- Fresh(gRls = skew)
  r <- Aggregate(wd, driver)
  Case("headline PASS, STRICT FAIL: exit status follows the driver's bar",
       identical(Verdicts(wd), c("PASS", "FAIL")) &&
         r$status == c(marginal = 2L, sampled = 0L)[[arm]])

  stale <- rep(list(Stamp("new")), 40L)
  wd <- Fresh(stamps = stale)
  writeLines("not an rds file",
             file.path(wd, "out", "shards", "sims-shard-003.rds"))
  r <- Aggregate(wd, driver)
  Case("one unreadable shard costs only its own sims",
       r$status == 0L && grepl("195 / 200", r$text))

  wd <- Sandbox("LoadMkPrime <- function(pkgRoot = '.') stop('no build')")
  Shards(wd)
  writeLines("PASS", file.path(wd, "out", "verdict-headline.txt"))
  r <- Aggregate(wd, driver)
  Case("a package that will not load leaves no PASS behind",
       r$status != 0L && identical(Verdicts(wd), rep("INCOMPLETE", 2L)))

  # One process, every sim failing at once for want of MkPrime.
  wd <- Sandbox()
  r <- Run(wd, driver, env = c(MARGINAL_K_SBC_QUICK = "1",
                               MARGINAL_K_SBC_OUTDIR = "out"))
  Case("a single-process run without sims exits 1 and says so",
       r$status == 1L &&
         identical(Verdicts(wd), rep("INSUFFICIENT_SIMS", 2L)))

  # A shard task, its sims failing at once for want of MkPrime.
  wd <- Sandbox()
  Shards(wd, stamps = list(Stamp("old")))
  Task <- function(env = character(0L)) {
    Run(wd, driver, env = c(MARGINAL_K_SBC_NSHARD = "40",
                            MARGINAL_K_SBC_SHARD = "0",
                            MARGINAL_K_SBC_OUTDIR = "out", env))
  }
  shardDir <- file.path(wd, "out", "shards")
  Case("a shard task needs a run id",
       Task(c(MKP_BUILD_SHA = "abc"))$status != 0L)
  r <- Task(c(MKP_BUILD_SHA = "abc", SLURM_ARRAY_JOB_ID = "new"))
  shard <- readRDS(file.path(shardDir, "sims-shard-000.rds"))
  Case("a shard is stamped with the run id and commit",
       r$status == 0L && identical(shard$stamp$runId, "new") &&
         identical(shard$stamp$commit, "abc"))
  kept <- list.files(shardDir, "superseded", full.names = TRUE)
  Case("another run's shard is kept, not overwritten",
       length(kept) == 1L && identical(readRDS(kept)$stamp$runId, "old"))
  writeLines("not an rds file", file.path(shardDir, "sims-shard-000.rds"))
  r <- Task(c(MKP_BUILD_SHA = "abc", SLURM_ARRAY_JOB_ID = "new"))
  Case("a requeued task replaces a shard cut off mid-write",
       r$status == 0L && identical(
         readRDS(file.path(shardDir, "sims-shard-000.rds"))$stamp$runId, "new"))
}

## ---- #627: T-OVL with no conclusive p in any cell ---------------------------
ovl <- file.path(MK, "T-OVL-sampled-vs-marginal.R")
wd <- Sandbox(c(
  "MkPrimeData <- function(x, ...) x",
  "MkPrimeModel <- function(...) NULL",
  "MkPrimeMCMC <- function(...) NULL",
  "RunMkPrime <- function(...) list(samples = cbind(",
  "  tree_length = rnorm(2000), rate_log_sd = rnorm(2000),",
  "  p = cumsum(rnorm(2000))))"  # a random walk: ESS far below the floor
))
writeLines("PASS", file.path(wd, MK, "T-OVL-gated-verdict.txt"))
r <- Run(wd, ovl, env = c(MARGINAL_K_OVL_NTIP = "8",
                          MARGINAL_K_OVL_NCHAR = "24",
                          MARGINAL_K_OVL_REP = "2"))
ok("T-OVL: p INCONCLUSIVE in every cell is not a PASS",
   r$status != 0L &&
     Read(wd, MK, "T-OVL-gated-verdict.txt")[[1L]] == "INCONCLUSIVE")

wd <- Sandbox(c(
  "MkPrimeData <- function(x, ...) x",
  "MkPrimeModel <- function(...) NULL",
  "MkPrimeMCMC <- function(...) NULL",
  "RunMkPrime <- function(mkd, tree, ...) {",
  "  n <- if (length(tree$tip.label) == 8L) 5000 else 300", # below the ESS targets
  "  list(samples = cbind(tree_length = rnorm(n), rate_log_sd = rnorm(n),",
  "                       p = rnorm(n)))",
  "}"
))
r <- Run(wd, ovl, env = c(MARGINAL_K_OVL_NTIP = "8,16",
                          MARGINAL_K_OVL_NCHAR = "24",
                          MARGINAL_K_OVL_REP = "2"))
ok("T-OVL: 8-tip cells cannot pass a grid with no conclusive 16-tip cell",
   r$status != 0L && grepl("inconclusive params: 6 / 12", r$text) &&
     !grepl("SUSPECT", r$text) &&
     Read(wd, MK, "T-OVL-gated-verdict.txt")[[1L]] == "INCONCLUSIVE")

wd <- Sandbox("LoadMkPrime <- function(pkgRoot = '.') stop('no build')")
writeLines("PASS", file.path(wd, MK, "T-OVL-gated-verdict.txt"))
r <- Run(wd, ovl)
ok("T-OVL: a package that will not load leaves no PASS behind",
   r$status != 0L &&
     Read(wd, MK, "T-OVL-gated-verdict.txt")[[1L]] == "INCOMPLETE")

## ---- #627: pool-sampled-batches.R -------------------------------------------
pool <- file.path(MK, "pool-sampled-batches.R")
Batch <- function(wd, name, mode = "sampled_k", headline = "PASS", nSkip = 0L,
                  commit = "abc") {
  dir <- file.path(wd, name)
  dir.create(dir)
  sims <- lapply(seq_len(N), function(i) {
    if (i <= nSkip) return(list(skipped = TRUE, reason = "x"))
    r <- Ranks(1)[i]
    list(skipped = FALSE, L = 133L, p_true = if (i %% 5L == 0L) 0.05 else 0.5,
         ranks = list(tree_length = max(1, min(r, 132)),
                      rate_log_sd = max(1, min(r, 132)), p = r))
  })
  saveRDS(sims, file.path(dir, "sims.rds"))
  writeLines(c(sprintf("Mode flag:     likelihoodMode = '%s'", mode),
               sprintf("Commit:        %s", commit)),
             file.path(dir, "verdict.txt"))
  writeLines(headline, file.path(dir, "verdict-headline.txt"))
}
Pool <- function(a = list(), b = list()) {
  wd <- Sandbox()
  writeLines("PASS", file.path(wd, MK, "sampled-pooled-verdict.txt"))
  do.call(Batch, c(list(wd, "b1"), a))
  do.call(Batch, c(list(wd, "b2"), b))
  c(Run(wd, pool, c("b1", "b2")), wd = wd)
}
r <- Pool()
ok("pool: two accepted batches are pooled",
   r$status == 0L && grepl("VERDICT: PASS", r$text))
r <- Pool(b = list(headline = "INSUFFICIENT_SIMS"))
ok("pool: a batch its driver rejected is refused",
   r$status != 0L && grepl("not accepted", r$text))
ok("pool: a refusal leaves no earlier PASS",
   !file.exists(file.path(r$wd, MK, "sampled-pooled-verdict.txt")))
r <- Pool(b = list(commit = "def"))
ok("pool: batches from different commits are refused",
   r$status != 0L && grepl("different commits", r$text))
r <- Pool(b = list(nSkip = 30L))
ok("pool: a batch with under 90% good sims is refused",
   r$status != 0L && grepl("only 170 / 200", r$text))
marginal <- list(mode = "marginal_k")
r <- Pool(marginal, marginal)
ok("pool: the label and file follow the batches' arm",
   grepl("VERDICT: PASS (marginal_k)", r$text, fixed = TRUE) &&
     file.exists(file.path(r$wd, MK, "marginal-pooled-verdict.txt")))
ok("pool: batches of different arms are refused",
   Pool(b = marginal)$status != 0L)

## ---- #627: check_kprime_order.R with nothing to check -----------------------
check <- "data-raw/hamilton/check_kprime_order.R"
needed <- c("data.table", "MkPrime", "TreeTools")
if (all(vapply(needed, requireNamespace, logical(1L), quietly = TRUE))) {
  empty <- tempfile("empty")
  dir.create(empty)
  for (root in c(empty, tempfile("nonexistent"))) {
    r <- Run(Sandbox(), check, c(shQuote(root), shQuote(empty)))
    ok(paste("check_kprime_order.R fails on", if (dir.exists(root))
      "an empty root" else "a nonexistent root"),
      r$status != 0L && grepl("nothing was checked", r$text))
  }
  # One task with one binary character, and a log holding `rows` draws.
  Checked <- function(rows) {
    top <- tempfile("kp")
    rep <- file.path(top, "data", "tree_01", "rep_01")
    task <- file.path(top, "results", "t01_r01")
    dir.create(rep, recursive = TRUE)
    dir.create(task, recursive = TRUE)
    ape::write.nexus.data(list(a = "0", b = "0", c = "1", d = "1"),
                          file = file.path(rep, "chr1.nex"),
                          format = "standard")
    writeLines(c("iteration\tkPrime_1", rows), file.path(task, "mkp_run.log"))
    Run(Sandbox(), check, c(shQuote(file.path(top, "results")),
                            shQuote(file.path(top, "data")), "mkp"))$status
  }
  ok("check_kprime_order.R passes a clean log", Checked("1\t3") == 0L)
  ok("check_kprime_order.R fails a log with no rows",
     Checked(character(0L)) != 0L)
} else {
  cat("(check_kprime_order.R skipped: needs data.table and MkPrime)\n")
}

## ---- #627: sbc-mixed.R keeps the sims it has finished -----------------------
mixedR <- file.path(HT, "sbc-mixed.R")
loop <- Filter(function(e) is.call(e) && identical(e[[1L]], as.name("for")),
               as.list(parse(mixedR, keep.source = FALSE)))
env <- new.env(parent = globalenv())
env$N_SIM <- 3L
env$sims <- vector("list", 3L)
env$seedBase <- 1L
env$runId <- "r1"
env$armDir <- tempfile("mixed")
dir.create(env$armDir)
saved <- integer(0L)
env$.runOneSim <- function(i, seed) {
  f <- list.files(env$armDir, "r1", full.names = TRUE)
  saved <<- c(saved, if (length(f)) length(readRDS(f)) else 0L)
  list(skipped = TRUE, reason = "x")
}
invisible(utils::capture.output(eval(loop[[1L]], env)))
ok("sbc-mixed saves each sim before starting the next",
   identical(saved, 0:2))

if (length(failed)) {
  stop(length(failed), " check(s) failed")
}
cat("\nALL CHECKS PASSED\n")
