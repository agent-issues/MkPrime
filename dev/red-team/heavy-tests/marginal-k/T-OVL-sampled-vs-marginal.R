# T-OVL: Posterior overlap, sampled-k vs marginal-k geometric arm
# ===============================================================
#
# Plan reference: dev/notes/2026-05-28-marginal-k-plan.md §7.2 (Rung 2);
# redesigned 2026-06-02 (FREEZE-003 follow-up) per advisor guidance.
#
# WHAT THIS CONFIRMS, AND WHY IT MATTERS
# --------------------------------------
# The deterministic RB identity (test-marginal-k-rb-free-topology.R) already
# proves marginal_k and sampled_k share the SAME target posterior to 1e-7 on
# arbitrary trees. That is a *likelihood-target* check: it does not exercise the
# move machinery, where a move can commit the correct logLik of wherever it
# landed yet PROPOSE from a biased distribution. Here such a move shows up if it
# biases the two arms' posteriors on (tree_length, rate_log_sd, p) differently.
#
# WHAT A PASS DOES NOT SHOW
# -------------------------
# That a move used by BOTH modes is correct. Its bias can be the same, or nearly
# so, in each arm and cancel in the comparison. Only a test against a known
# target shows that: see tests/testthat/test-*-invariance.R. A PASS here is not
# enough to enable a move. Nor does it cover tree topology, which is not compared,
# or a mode that neither arm finds: both start from the true tree.
#
# DESIGN (three fixes over the legacy version that false-FAILed)
# --------------------------------------------------------------
#  1. SIGNAL-BEARING data with GUARANTEED k' spread. The legacy harness used
#     sample(0:1) — signal-free, all kObs=2, so the latent-state marginalisation
#     was near-degenerate (k' pinned at kObs) and p was prior-dominated: the test
#     was blind to the very machinery it claimed to confirm. Here we forward-
#     simulate under JC with kTrue ~ 2 + Geo(p_true) (the inference rate
#     convention, SBC-HARNESS-003) so a real fraction of characters have
#     kObs < kTrue: the k' posterior has genuine spread and p is identifiable.
#  2. EQUIVALENCE-within-Monte-Carlo-error, not a KS test, which assumes iid draws
#     and so over-rejects on MCMC output. |mean_S - mean_M| and |log(sd_S / sd_M)|
#     are each compared with a standard error from BATCH MEANS, of the draws and
#     of their squared deviations. Neither assumes a shape for the posterior.
#     ALPHA is the nominal chance that any test in the grid fails two equal
#     posteriors; near ESS_FLOOR it is nearer 9% (test-ovl-gate.R).
#  3. ESS TARGETS set by the difference the tests must be able to see: MEAN_TOL
#     posterior SDs, or an SD_TOL-fold ratio of sds. Short of its target, a
#     cell/param cannot PASS. A difference is a FAIL from ESS_FLOOR up; below
#     that it is SUSPECT, which stops the grid from passing.
#
# BUDGET. A pilot of each arm sets the length of a separate main run, so that no
# chain is stopped because its own ESS looked good. At 1-1.3 ms (sampled_k) and
# 5.5-6.6 ms (marginal_k) an iteration, a default cell needs roughly 0.5-1.5
# million iterations per arm: 1-3 hours, or about 5 at the MAX_ITER cap.
#
# The arms have different seeds: the standard errors assume independent chains.
#
# PARAMETERISED ON MOVE-CONFIG (Phase 2 reuse): set env MARGINAL_K_OVL_EXTRA to a
# comma list of MkPrimeMCMC flags to force ON under BOTH modes, e.g.
#   MARGINAL_K_OVL_EXTRA=weightedSpr Rscript T-OVL-sampled-vs-marginal.R
# With the var unset, both modes run the PRODUCTION gated schedule (what ships).
#
# DO NOT RUN THE FULL GRID INLINE — heavy. Submit to Hamilton via the companion
# submit-marginal-k-ovl.sh. For a local end-to-end check use MARGINAL_K_OVL_QUICK=1.

source("dev/red-team/heavy-tests/run-stamp.R")

# ---------------------------------------------------------------------------
# Knobs
# ---------------------------------------------------------------------------

# Knobs are env-overridable (so a runner/Hamilton task can resize without editing):
#   MARGINAL_K_OVL_NTIP, _NCHAR  : comma lists of ints   (e.g. "8,16")
#   MARGINAL_K_OVL_REP           : reps per cell
#   MARGINAL_K_OVL_WARM          : warmup, on top of every length below
#   MARGINAL_K_OVL_PILOT         : pilot length
#   MARGINAL_K_OVL_MAXITER       : cap on the main run
#   MARGINAL_K_OVL_MAXHOURS      : wall-clock limit of each run
#   MARGINAL_K_OVL_ITER          : fixed length of the main run; no pilot
#   MARGINAL_K_OVL_CELL          : 1-based index; run ONLY that cell (Hamilton array)
.env_ints <- function(key, default) {
  v <- Sys.getenv(key, unset = "")
  if (!nzchar(v)) return(default)
  as.integer(trimws(strsplit(v, ",", fixed = TRUE)[[1]]))
}
.env_int <- function(key, default) {
  v <- Sys.getenv(key, unset = "")
  if (!nzchar(v)) return(default)
  as.integer(v)
}
GRID_NTIP  <- .env_ints("MARGINAL_K_OVL_NTIP",  c(8L, 16L))
GRID_NCHAR <- .env_ints("MARGINAL_K_OVL_NCHAR", c(24L, 48L))
N_REP      <- .env_int("MARGINAL_K_OVL_REP",  4L)   # replicate datasets per cell
N_WARM     <- .env_int("MARGINAL_K_OVL_WARM", 8000L)
N_PILOT    <- .env_int("MARGINAL_K_OVL_PILOT", 60000L)
MAX_ITER   <- .env_int("MARGINAL_K_OVL_MAXITER", 2000000L)
N_ITER     <- .env_int("MARGINAL_K_OVL_ITER", NA_integer_)
ESS_MARGIN <- 2           # a pilot's ESS estimate is noisy and tends to be high
N_STORE    <- 5000L       # draws kept per run, at least
MAX_HOURS  <- .env_int("MARGINAL_K_OVL_MAXHOURS", 5L) # wall clock, per run
P_TRUE     <- 0.25        # k' ~ 2 + Geo(0.25): mean ~5 states. Low p keeps a real
                          # fraction of characters with kObs<kTrue even at 16 tips
                          # (more tips observe more states), so k' spread + p
                          # identifiability survive => the marginalisation is exercised.
N_BATCH    <- 50L         # per chain: about 8 or more effective draws in each
ALPHA      <- 0.05        # nominal false-FAIL rate of the whole grid
POWER      <- 0.8         # chance of seeing a difference of the size below
MEAN_TOL   <- 0.25        # between means, in posterior SDs
SD_TOL     <- 1.25        # ratio of sds
ESS_FLOOR  <- 200         # least ESS at which a difference is a FAIL
MAX_STUCK  <- 200L        # successive equal draws that may mean a frozen chain
PARAMS     <- c("tree_length", "rate_log_sd", "p")
MIN_CONCLUSIVE <- 0.5     # PASS needs this fraction of each param's cells

# Extra MkPrimeMCMC flags to force ON in BOTH modes (Phase 2 move re-enable gate).
.parse_extra <- function() {
  raw <- Sys.getenv("MARGINAL_K_OVL_EXTRA", unset = "")
  if (!nzchar(raw)) return(list())
  flags <- trimws(strsplit(raw, ",", fixed = TRUE)[[1]])
  flags <- flags[nzchar(flags)]
  stats::setNames(as.list(rep(TRUE, length(flags))), flags)
}
EXTRA_MCMC <- .parse_extra()

# Quick smoke (env MARGINAL_K_OVL_QUICK=1): 1 small cell, short chains — verifies
# the driver runs end-to-end and the diagnostics are sane on the current binary.
# NOT a calibration check (ESS too small => INCONCLUSIVE by design).
QUICK <- identical(Sys.getenv("MARGINAL_K_OVL_QUICK", unset = ""), "1")
if (QUICK) {
  GRID_NTIP <- 8L; GRID_NCHAR <- 24L; N_REP <- 1L
  N_ITER <- 1500L; N_WARM <- 500L
  message("[T-OVL] QUICK smoke: 1 cell (8x24), 1500 iterations: end-to-end check only")
}

# Two tests, of mean and sd, for each parameter of each cell in the full grid.
N_TEST <- 2L * length(PARAMS) * length(GRID_NTIP) * length(GRID_NCHAR) * N_REP
Z_CRIT <- stats::qt(1 - ALPHA / (2 * N_TEST), df = 2L * (N_BATCH - 1L))
# With both arms at its target, a test has POWER to see its tolerance.
ESS_MEAN <- max(ESS_FLOOR,
                2 * ((Z_CRIT + stats::qnorm(POWER)) / MEAN_TOL) ^ 2)
ESS_SD <- max(ESS_FLOOR, ((Z_CRIT + stats::qnorm(POWER)) / log(SD_TOL)) ^ 2)

OUT_DIR <- "dev/red-team/heavy-tests/marginal-k"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Forward simulation (signal-bearing; matches inference rate convention)
# Reuses the SBC-validated simulator (SBC-TL-MIX-001 / SBC-HARNESS-003).
# ---------------------------------------------------------------------------

EXPSTEPS_FIXED <- 50         # treeLengthRate = TREE_SHAPE / EXPSTEPS_FIXED
TREE_SHAPE     <- 2          # matches MkPrimeModel() default treeLengthShape

.simTree <- function(nTip) {
  tr <- ape::rtree(nTip, tip.label = paste0("t", seq_len(nTip)))
  nEdge <- nrow(tr$edge)
  tl <- stats::rgamma(1, shape = TREE_SHAPE, rate = TREE_SHAPE / EXPSTEPS_FIXED)
  w  <- stats::rexp(nEdge, rate = 1)               # Dirichlet(1,..,1) edge fractions
  tr$edge.length <- tl * w / sum(w)
  TreeTools::Preorder(tr)
}

# One character under JC(kTrue) by root->tip draws on a Preorder edge list.
# Rate arg matches inference (src/likelihood.cpp:85): -kStates*t/(kStates-1).
.simJCchar <- function(tree, kTrue) {
  nTip <- length(tree$tip.label)
  states <- integer(2L * nTip - 1L)
  rootIdx <- nTip + 1L
  states[rootIdx] <- sample.int(kTrue, 1L) - 1L
  edges <- tree$edge; el <- tree$edge.length
  for (e in seq_len(nrow(edges))) {
    pa <- edges[e, 1L]; ch <- edges[e, 2L]; t <- el[e]
    pSame <- 1 / kTrue + (1 - 1 / kTrue) * exp(-kTrue * t / (kTrue - 1))
    if (runif(1L) < pSame) {
      states[ch] <- states[pa]
    } else {
      states[ch] <- sample(setdiff(seq.int(0L, kTrue - 1L), states[pa]), 1L)
    }
  }
  states[seq_len(nTip)]
}

.canonicalise <- function(vec) {
  uvals <- sort(unique(vec))
  match(vec, uvals) - 1L
}

# Build a signal-bearing variable-character dataset with genuine latent spread.
# Returns the dataset, the true tree, and a k'-spread diagnostic.
simulate_dataset <- function(nTip, nChar, seed) {
  set.seed(seed)
  tree <- .simTree(nTip)
  cols <- vector("list", nChar)
  kTrueVec <- integer(nChar)
  kObsVec  <- integer(nChar)
  i <- 0L
  guard <- 0L
  while (i < nChar) {
    guard <- guard + 1L
    if (guard > 50L * nChar) stop("simulate_dataset: cannot fill variable chars")
    kTrue <- 2L + stats::rgeom(1L, P_TRUE)            # k' ~ 2 + Geo(p_true)
    raw   <- .simJCchar(tree, kTrue)
    can   <- .canonicalise(raw)
    kObs  <- length(unique(can))
    if (kObs < 2L) next                                # reject invariant chars
    i <- i + 1L
    cols[[i]]   <- can
    kTrueVec[i] <- kTrue
    kObsVec[i]  <- kObs
  }
  mat <- matrix(unlist(cols), nrow = nTip, ncol = nChar,
                dimnames = list(tree$tip.label, NULL))
  list(tree = tree,
       mkd  = MkPrimeData(MatrixToPhyDat(mat)),
       kTrue = kTrueVec, kObs = kObsVec,
       frac_latent = mean(kObsVec < kTrueVec))         # fraction with unobserved states
}

# ---------------------------------------------------------------------------
# Batch-means standard errors and the test of one parameter
# ---------------------------------------------------------------------------

# `ess_sd` is on the scale of `ess`: the number of independent NORMAL draws whose
# log sd would have the same standard error. Heavy tails lower it.
bm_stats <- function(x) {
  b <- length(x) %/% N_BATCH
  x <- utils::tail(x, b * N_BATCH)
  v <- stats::var(x)
  if (b < 2L || !is.finite(v) || v == 0) {
    return(list(mean = mean(x), sd = sqrt(v), se_mean = NA_real_,
                se_log_sd = NA_real_, ess = NA_real_, ess_sd = NA_real_))
  }
  Mcse <- function(y) stats::sd(colMeans(matrix(y, nrow = b))) / sqrt(N_BATCH)
  se_mean <- Mcse(x)
  se_log_sd <- Mcse((x - mean(x)) ^ 2) / (2 * v)
  # Return:
  list(mean = mean(x), sd = sqrt(v), se_mean = se_mean, se_log_sd = se_log_sd,
       ess = v / se_mean ^ 2, ess_sd = 1 / (2 * se_log_sd ^ 2))
}

# Has a chain frozen? A slow chain repeats its value too, so its longest stretch
# of equal draws must also be far longer than its others.
Frozen <- function(x) {
  stretch <- rle(x)$lengths
  longest <- max(stretch)
  others <- (sum(stretch) - longest) / (length(stretch) - 1L)
  # Return:
  length(stretch) == 1L || (longest >= MAX_STUCK && longest > 20 * others)
}

# Equivalence verdict for one parameter, comparing two chains. A chain that
# freezes, at the start or later, or leaves the reals is a FAIL. The ESS targets
# decide only whether a PASS means anything, not whether a difference counts.
compare_param <- function(xs, xm) {
  s <- bm_stats(xs)
  m <- bm_stats(xm)
  broken <- length(xs) > 0L && length(xm) > 0L &&
    (any(!is.finite(c(xs, xm))) || Frozen(xs) || Frozen(xm))
  d_mean <- abs(s$mean - m$mean) / sqrt(s$se_mean ^ 2 + m$se_mean ^ 2)
  d_sd <- abs(log(s$sd / m$sd)) / sqrt(s$se_log_sd ^ 2 + m$se_log_sd ^ 2)
  ess <- min(s$ess, m$ess)
  ess_sd <- min(s$ess_sd, m$ess_sd)
  mean_differs <- isTRUE(d_mean > Z_CRIT)
  sd_differs <- isTRUE(d_sd > Z_CRIT)
  status <- if (broken || (mean_differs && ess >= ESS_FLOOR) ||
                  (sd_differs && min(ess, ess_sd) >= ESS_FLOOR)) {
    "FAIL"
  } else if (mean_differs || sd_differs) {
    "SUSPECT"
  } else if (isTRUE(ess >= ESS_MEAN && ess_sd >= ESS_SD)) {
    "PASS"
  } else {
    "INCONCLUSIVE"
  }
  # Return:
  list(status = status,
       mean_s = s$mean, mean_m = m$mean, d_mean = d_mean,
       sd_s = s$sd, sd_m = m$sd, d_sd = d_sd,
       ess_s = s$ess, ess_m = m$ess,
       ess_sd_s = s$ess_sd, ess_sd_m = m$ess_sd)
}

# Main-run length that should bring every parameter to its ESS targets, from a
# pilot's draws and the number of iterations they span.
MainIter <- function(samples, nIter) {
  shortfall <- vapply(PARAMS, function(pn) {
    s <- bm_stats(samples[, pn])
    max(ESS_MEAN / s$ess, ESS_SD / s$ess_sd)
  }, double(1L))
  need <- ESS_MARGIN * nIter * max(shortfall)
  # Return:
  if (is.finite(need)) {
    as.integer(min(MAX_ITER, max(N_PILOT, ceiling(need))))
  } else {
    MAX_ITER
  }
}

# What the requested flags change: `arms`, the arms whose move schedule each flag
# alters; `moves`, the moves that they add to each arm. A flag that alters neither
# arm would label a verdict with a move that the run did not test.
ExtraMoves <- function(extra, nTip, nChar, pkg = asNamespace("MkPrime")) {
  modes <- c("sampled_k", "marginal_k")
  Schedule <- function(flags, mode) {
    mcmc <- do.call(pkg$MkPrimeMCMC,
                    c(list(autoTune = FALSE, nRuns = 1L, nChains = 1L), flags))
    suppressMessages(pkg$.BuildMoves(
      nEdge = 2L * nTip - 3L, nTrans = nChar, hasNeo = FALSE, mcmc = mcmc,
      kPrimePrior = "geometric", likelihoodMode = mode
    ))
  }
  arms <- vapply(names(extra), function(flag) {
    without <- extra[names(extra) != flag]
    changed <- vapply(modes, function(mode) {
      !identical(Schedule(extra, mode), Schedule(without, mode))
    }, logical(1L))
    paste(modes[changed], collapse = " and ")
  }, "")
  if (any(arms == "")) {
    stop("MARGINAL_K_OVL_EXTRA: ", toString(names(arms)[arms == ""]),
         " changes the move schedule of neither arm, so this run would not ",
         "test it.", call. = FALSE)
  }
  MoveNames <- function(moves) vapply(moves, `[[`, "", "name")
  # Return:
  list(arms = arms, moves = lapply(stats::setNames(nm = modes), function(mode) {
    setdiff(MoveNames(Schedule(extra, mode)), MoveNames(Schedule(list(), mode)))
  }))
}

# ---------------------------------------------------------------------------
# One-cell run: both modes on the same dataset, with the same move flags.
# ---------------------------------------------------------------------------

# `added` is the `moves` element of `ExtraMoves()`.
run_cell <- function(nTip, nChar, rep, added = list()) {
  seed <- as.integer(1e3 * rep + 10 * nTip + nChar)
  sim  <- simulate_dataset(nTip, nChar, seed)
  cell_name <- sprintf("n%02d_c%02d_r%02d", nTip, nChar, rep)
  message(sprintf("[T-OVL] %s : frac_latent=%.2f (kObs<kTrue) ...",
                  cell_name, sim$frac_latent))

  # `stream` gives each run its own seed.
  run_one <- function(mode, nIter, stream) {
    model <- suppressMessages(MkPrimeModel(kPrimePrior    = "geometric",
                                           likelihoodMode = mode,
                                           coding         = "variable"))
    mcmc_args <- c(list(nIter = N_WARM + nIter,
                        thin = max(1L, nIter %/% N_STORE),
                        minWarmup = N_WARM, maxWarmup = N_WARM,
                        maxTime = MAX_HOURS * 3600,
                        autoTune = FALSE, nRuns = 1L, nChains = 1L),
                   EXTRA_MCMC)
    mcmc <- do.call(MkPrimeMCMC, mcmc_args)
    setTimeLimit(elapsed = 1.1 * MAX_HOURS * 3600)
    on.exit(setTimeLimit())
    set.seed(seed + 100000L * stream)
    fit <- suppressMessages(suppressWarnings(
      RunMkPrime(sim$mkd, sim$tree, model = model, mcmc = mcmc, overwrite = TRUE)
    ))
    # Return:
    list(samples = fit$samples[, PARAMS, drop = FALSE],
         nIter = nrow(fit$samples) * mcmc_args$thin,
         idle = Filter(function(move) !isTRUE(fit$acceptance[move] > 0),
                       added[[mode]]))
  }
  run_arm <- function(mode, stream) {
    n <- N_ITER
    if (is.na(n)) {
      pilot <- run_one(mode, N_PILOT, stream)
      n <- MainIter(pilot$samples, pilot$nIter)
    }
    run_one(mode, n, stream + 1L)
  }

  fit_s <- run_arm("sampled_k", 1L)
  fit_m <- run_arm("marginal_k", 3L)

  cmp <- lapply(stats::setNames(nm = PARAMS), function(pn) {
    compare_param(fit_s$samples[, pn], fit_m$samples[, pn])
  })
  list(cell = cell_name, seed = seed, frac_latent = sim$frac_latent,
       extra = names(EXTRA_MCMC), n_iter = c(fit_s$nIter, fit_m$nIter),
       idle = c(fit_s$idle, fit_m$idle), cmp = cmp)
}

# Verdict over every cell's status, named by what it tests: a parameter, at one
# tree size. INCONCLUSIVE counts as neither PASS nor FAIL, so each name needs its
# own floor: pooled, the others' cells would pass one that was never tested.
OvlVerdict <- function(statuses, params = PARAMS,
                       minConclusive = MIN_CONCLUSIVE) {
  if (any(statuses == "FAIL")) return("FAIL")
  tested <- vapply(params, function(pn) {
    s <- statuses[names(statuses) == pn]
    length(s) > 0L && mean(s == "PASS") >= minConclusive
  }, logical(1L))
  if (all(tested) && !any(statuses == "SUSPECT")) "PASS" else "INCONCLUSIVE"
}

# ---------------------------------------------------------------------------
# Grid sweep
# ---------------------------------------------------------------------------

if (sys.nframe() == 0L) {
  # Enumerate the cell grid; MARGINAL_K_OVL_CELL selects one (Hamilton array).
  grid <- expand.grid(rep = seq_len(N_REP), nChar = GRID_NCHAR, nTip = GRID_NTIP,
                       KEEP.OUT.ATTRS = FALSE)
  grid <- grid[order(grid$nTip, grid$nChar, grid$rep), , drop = FALSE]
  cell_sel <- .env_int("MARGINAL_K_OVL_CELL", NA_integer_)
  tag <- if (length(EXTRA_MCMC)) paste(names(EXTRA_MCMC), collapse = "+") else "gated"
  cell_rds <- function(i) {
    file.path(OUT_DIR, sprintf("T-OVL-%s-cell%02d.rds", tag, i))
  }
  cores <- if (.Platform$OS.type == "windows") 1L else {
    .env_int("SLURM_CPUS_PER_TASK", 1L)
  }
  if (!is.na(cell_sel)) {
    rows <- cell_sel
    out_rds <- cell_rds(cell_sel)
  } else {
    rows <- seq_len(nrow(grid))
    out_rds <- file.path(OUT_DIR, sprintf("T-OVL-%s-results.rds", tag))
  }
  # A single cell gets its own verdict, which says nothing about the grid.
  vfile <- file.path(OUT_DIR, if (!is.na(cell_sel))
    sprintf("T-OVL-%s-cell%02d-verdict.txt", tag, cell_sel) else
    sprintf("T-OVL-%s-verdict.txt", tag))
  SetAside(unique(c(vfile, out_rds, cell_rds(rows))))
  writeLines("INCOMPLETE", vfile)
  # Loaded only now, so that a failed build leaves no earlier verdict standing.
  suppressPackageStartupMessages({
    source("dev/red-team/heavy-tests/load-mkprime.R")
    LoadMkPrime(".")
    library("ape")
    library("TreeTools")
  })
  added <- if (length(EXTRA_MCMC)) {
    ExtraMoves(EXTRA_MCMC, min(GRID_NTIP), min(GRID_NCHAR))
  }
  # Cells run side by side in a job with several CPUs. Each saves its own result,
  # so that a job cut short keeps the cells it finished.
  results <- parallel::mclapply(rows, function(gi) {
    cell <- run_cell(grid$nTip[gi], grid$nChar[gi], grid$rep[gi], added$moves)
    saveRDS(stats::setNames(list(cell), cell$cell), cell_rds(gi))
    cell
  }, mc.cores = cores, mc.preschedule = FALSE)
  lost <- !vapply(results, is.list, logical(1L))
  if (any(lost)) {
    stop("No result from cell(s) ", toString(rows[lost]), ": ",
         toString(unlist(results[lost])))
  }
  names(results) <- vapply(results, `[[`, "", "cell")
  saveRDS(results, out_rds)

  statuses <- character(0L)
  cat(sprintf("\n[T-OVL] schedule: %s | Z_CRIT=%.2f ESS targets: mean %.0f, sd %.0f\n",
              if (length(EXTRA_MCMC)) paste(names(EXTRA_MCMC), collapse = "+")
              else "PRODUCTION (gated)", Z_CRIT, ESS_MEAN, ESS_SD))
  arms <- added$arms
  for (flag in names(arms)) {
    cat(sprintf("[T-OVL] %s changes the schedule of %s\n", flag, arms[[flag]]))
  }
  for (cn in names(results)) {
    cat(sprintf("[T-OVL] %s : %d sampled_k, %d marginal_k iterations\n", cn,
                results[[cn]]$n_iter[[1L]], results[[cn]]$n_iter[[2L]]))
    size <- substr(cn, 1L, 3L)
    for (pn in names(results[[cn]]$cmp)) {
      r <- results[[cn]]$cmp[[pn]]
      statuses <- c(statuses, stats::setNames(r$status, paste(pn, size)))
      cat(sprintf(paste0(
        "[T-OVL] %s : %-12s : %-12s d_mean=%5.2f d_sd=%5.2f ",
        "ESS=(%.0f,%.0f) sd-ESS=(%.0f,%.0f)\n"
      ), cn, pn, r$status, r$d_mean, r$d_sd, r$ess_s, r$ess_m, r$ess_sd_s,
      r$ess_sd_m))
    }
  }
  sizes <- sprintf("n%02d", unique(grid$nTip[rows]))
  verdict <- OvlVerdict(statuses, c(outer(PARAMS, sizes, paste)))
  idle <- unique(unlist(lapply(results, `[[`, "idle")))
  if (length(idle)) {
    cat("[T-OVL] never accepted in some chain:", toString(idle), "\n")
    if (verdict == "PASS") verdict <- "INCONCLUSIVE"
  }
  n_incon <- sum(statuses %in% c("INCONCLUSIVE", "SUSPECT"))
  cat(sprintf("[T-OVL] VERDICT: %s  (inconclusive params: %d / %d)\n", verdict,
              n_incon, length(statuses)))
  commit <- RunCommit()
  writeLines(c(verdict,
               sprintf("schedule: %s", tag),
               sprintf(paste0("tested: %d of %d cells; tips %s; characters %s; ",
                              "%d replicate(s)%s; commit %s"),
                       length(rows), nrow(grid), toString(GRID_NTIP),
                       toString(GRID_NCHAR), N_REP, if (QUICK) "; QUICK" else "",
                       if (is.na(commit)) "unknown" else commit),
               sprintf("%s changes the schedule of %s", names(arms), arms),
               sprintf(paste0("conclusive tests had %.0f%% power to see %.2f SD ",
                              "between means and a %.2fx ratio of sds"),
                       100 * POWER, MEAN_TOL, SD_TOL),
               sprintf("conclusive: %d / %d (PASS needs >= %.0f%% per param and tree size)",
                       sum(statuses == "PASS"), length(statuses),
                       100 * MIN_CONCLUSIVE)),
             vfile)
  # A quick smoke is INCONCLUSIVE by design.
  quit(save = "no", status = if (verdict == "PASS" ||
                                 (QUICK && verdict == "INCONCLUSIVE")) {
    0L
  } else if (verdict == "FAIL") {
    1L
  } else {
    2L
  })
}
