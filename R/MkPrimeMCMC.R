# MCMC configuration for MkPrime

#' Configure MCMC settings
#'
#' @param nIter Total iterations (including warmup). Default `Inf`, which
#'   relies on stopping criteria (`minEss`, `maxRhat`, `maxTime`) to
#'   terminate the run. Pass a finite integer to cap the number of iterations
#'   regardless of convergence.
#' @param thin Thinning interval (save every `thin`-th iteration).
#'   Default `"auto"`: initially set to the number of active move types
#'   (one "full cycle" per stored sample), then adapted at the first
#'   convergence check to `max(nMoves, round(maxACT * log(2)))` based on
#'   the observed autocorrelation time of the worst-mixing scalar
#'   parameter. This targets ~50\% correlation between consecutive
#'   stored samples. Pass a positive integer to fix the thinning interval
#'   and disable adaptation.
#' @param treeThin Thinning interval for tree samples (iterations).
#'   Default `NULL`, which stores a tree for every scalar sample
#'   (equivalent to `treeThin = thin`). Pass a positive integer that is
#'   a **multiple of `thin`** to store trees less frequently than scalar
#'   parameters. For example, `thin = 10, treeThin = 100` stores one tree
#'   for every 10 scalar samples. The multiple-of-thin constraint is
#'   validated at run time (after `thin = "auto"` is resolved).
#' @param warmup **Deprecated.** If supplied, treated as `maxWarmup`.
#'   Use `minWarmup` / `maxWarmup` instead. Retained for backward
#'   compatibility; a deprecation message is emitted when non-NULL.
#' @param minWarmup Minimum warmup iterations before the stabilisation
#'   detector can end warmup. Default 2000. Set lower for quick
#'   debugging runs.
#' @param maxWarmup Maximum warmup iterations. Warmup ends when the
#'   chain stabilises OR this ceiling is reached (with a warning).
#'   Default 50 000 when `nIter = Inf`; `nIter / 2` when finite.
#' @param autoTune Logical; if `TRUE`, a tuning phase after warmup optimises
#'   move weights for min-ESS/s; otherwise they stay as warmup left them
#'   (see **Three-phase MCMC**).
#' @param tuningBudget Integer giving the most iterations the tuning phase may
#'   use; tuning can end sooner (see **Three-phase MCMC**).
#' @param tuningRounds Integer giving the most perturbation-evaluation rounds
#'   in the tuning phase, each evaluating the current weights and three
#'   perturbed candidates.
#' @param nRuns Number of independent runs. Default 2. Each run has its
#'   own set of `nChains` chains. Convergence diagnostics (R-hat) require
#'   `nRuns >= 2`.
#' @param nChains Number of chains in the temperature ladder (parallel
#'   tempering). Default 1 (no tempering). Set to 4 for typical analyses.
#'   Chain 1 is the cold chain (beta = 1).
#' @param heat Inverse temperature of the hottest chain (0 < heat < 1),
#'   from which warmup starts. Default 0.2. The temperature ladder uses
#'   geometric spacing: `beta_i = heat^((i-1)/(nChains-1))` for
#'   i = 1, ..., nChains. Warmup adapts `heat` towards a 25% swap
#'   acceptance rate, keeping it between 0.01 and `heatMax`: a value outside
#'   that range is moved into it at the first adaptation, with a warning. The
#'   ladder is then fixed for the Tuning and Sample phases.
#'   Ignored when `nChains = 1`.
#' @param heatMax Numeric in `(0.01, 1)` giving the largest inverse temperature
#'   that warmup may give the hottest chain; larger values allow a narrower
#'   ladder. Ignored when `nChains = 1`.
#' @param maxTime Maximum wall-clock time in seconds for the whole job, shared
#'   by all its runs. `NULL` (default) means no time limit.
#' @param minEss Numeric specifying the effective sample size every monitored
#'   parameter must reach before sampling stops; `NULL` disables ESS-based
#'   stopping.
#' @param maxRhat Numeric specifying the R-hat (rank-normalized; Vehtari et al.
#'   2021) that no monitored parameter may exceed across runs before sampling
#'   stops, needing `nRuns >= 2`; `NULL` disables R-hat-based stopping.
#'   1.01 is the usual recommendation; 1.05 is a pragmatic threshold for
#'   slow-mixing phylogenetic posteriors.
#' @param minTreeEss Numeric specifying the tree-topology ESS (median
#'   pseudo-ESS, via **TreeDist**) each run must reach before it may stop;
#'   `NULL` disables tree-ESS-based stopping.
#' @param checkEvery Integer giving the iterations between convergence checks,
#'   of which two in a row must pass before sampling stops.
#' @param cancelFile Path to a cancel-signal file. `NULL` (default) disables
#'   cancel-file checking. When set, [RunMkPrime()] checks whether this file
#'   exists between batches: every 500 iterations or fewer during warmup and
#'   tuning, and every 5000 or fewer during sampling. A batch also ends at
#'   each multiple of `checkEvery`, and of `plotEvery` when a progress
#'   callback is set. The `maxTime` limit is checked at the same points.
#'   If the file exists, the run flushes any buffered samples, saves a
#'   checkpoint (if `checkpointFile` is set), and exits with
#'   `stop_reason = "cancelled"`. Create the file to request a clean stop:
#'   `file.create(cancelFile)`. See also [MkCancelPath()].
#'   A resume, or a `RunMkPrime(overwrite = TRUE)` over an old checkpoint,
#'   deletes, with a message, a cancel file that the run which wrote that
#'   checkpoint stopped for, unless the file has been touched since. Delete
#'   the file yourself before any other fresh run, or it stops after one
#'   batch.
#' @param checkpointFile Path to write checkpoint RDS files. `NULL`
#'   (default) auto-derives from `logFile` when set
#'   (e.g. `"run.log"` -> `"run.ckp"`). Set to `FALSE` to
#'   disable checkpointing. Checkpoints are saved at each
#'   convergence check interval and on cancel.
#'   Without a `logFile`, samples stream to a log beside the checkpoint
#'   (`"run.ckp"` -> `"run_mkp_run.log"`), which a resume extends; samples
#'   are also returned in memory.
#' @param treeFile Path to write sampled trees in Newick format.
#'   `NULL` (default) auto-derives from `logFile` when set
#'   (e.g. `"run.log"` → `"run_trees.nwk"`). Set to `FALSE` to
#'   disable tree file logging entirely. Trees are always stored
#'   in the returned `MkPosterior` object regardless.
#' @param logFile Path to write a tab-separated scalar parameter log
#'   (Tracer-compatible). `NULL` (default) keeps all samples in memory only.
#'   If the path has no file extension, `.log` is appended automatically.
#'   When set, samples are flushed to disk in batches of `bufferSize`, so the
#'   file can be opened in Tracer during the run.
#'   For multiple runs (`nRuns > 1`), separate files are created automatically
#'   by appending `_1`, `_2`, \dots before the file extension
#'   (e.g. `"run.log"` → `"run_1.log"`, `"run_2.log"`).
#'   See [ReadMkLog()] to load the log back into R after the run.
#' @param bufferSize Integer. Number of thinned samples to accumulate per run
#'   before flushing to `logFile`. Ignored when `logFile = NULL`. Default 500.
#'   Smaller values give more frequent flushes (lower Tracer latency, slightly
#'   more I/O); larger values amortise write overhead at the cost of slightly
#'   higher peak memory.
#' @param plotEvery Integer; invoke the progress callback every this many
#'   iterations. In interactive sessions, defaults to `checkEvery` so that
#'   live trace plots update alongside convergence checks. Set to `NULL`
#'   explicitly to disable. Typical values: 500--2000.
#' @param progressFn Progress callback function, the string `"default"`,
#'   or `NULL`. In interactive sessions, defaults to [MkpTracePlot()] for
#'   live base-R trace plots. In non-interactive sessions (e.g. `Rscript`),
#'   defaults to `NULL` (no plotting). Setting `plotEvery` without
#'   `progressFn` also implies `MkpTracePlot`. A custom function must
#'   accept a single argument: a named list with fields `iter`, `nIter`,
#'   `warmup`, `inWarmup`, `nRuns`, `nChains`, `runSamples`,
#'   `currentState`, `recentAcceptance`, and `elapsed`. See
#'   [MkpTracePlot()] for details.
#' @param gibbsSpr Logical; include the Gibbs SPR move (default `TRUE`).
#'   Cost: O(N) likelihood evaluations per proposal, where N is the number
#'   of candidate reattachment edges.
#'   Alternatively, set via `moves`.
#' @param gibbsSubtreeSwap Logical; include the Gibbs subtree-swap move
#'   (default `TRUE`). Cost: O(N) likelihood evaluations.
#'   Alternatively, set via `moves`.
#' @param weightedBranchScale Logical; include the weighted branch-length
#'   scale move (default `FALSE`). Cost: O(B) likelihood evaluations, where
#'   B = `nBranchBins`.
#'   Alternatively, set via `moves`.
#' @param weightedSpr Logical; include the weighted SPR move (default
#'   `FALSE`). Cost: O(N * B) likelihood evaluations. Enable for improved
#'   mixing on difficult tree spaces at the cost of slower iterations.
#'   Alternatively, set via `moves`.
#' @param weightedSubtreeSwap Logical; include the weighted subtree-swap
#'   move (default `FALSE`). Cost: O(N * B) likelihood evaluations.
#'   Alternatively, set via `moves`.
#' @param gibbsPMarginal Logical; use the data-augmentation
#'   Metropolis-within-Gibbs `p`-update as the PRIMARY `p`-move for
#'   `likelihoodMode = "marginal_k"` (default `FALSE`; no effect under
#'   `sampled_k`, and ignored with an informational message when
#'   `nChains > 1`, because the update is not tempered).
#'   Correctness-verified (`dev/red-team/proofs/marginal-k-gibbs-p.md`,
#'   math-prover). When enabled it improves `p`-mixing by ~3.2x over the
#'   random-walk `mh_logit_p` in the production regime (narrow, near the p->1
#'   boundary), measured apples-to-apples on an n16_c48 free-topology run
#'   (p-ESS 295 -> 956). OPT-IN / default-`FALSE` because the gain is moderate
#'   and the move forces a cold (full-pruning) likelihood evaluation on every
#'   accepted update, so ESS/second at the >=100-tip scale is unproven and may
#'   erode the per-iteration gain. A `p`-independent full-support marginal cache
#'   (deferred) would remove that cost and justify defaulting it on.
#'   Alternatively, set via `moves`.
#' @param tbr Logical; include the TBR (Tree Bisection and Reconnection)
#'   topology move (default `TRUE`). TBR is a superset of SPR: it additionally
#'   re-roots the pruned subtree at a random internal edge before regrafting,
#'   enabling larger jumps in tree space. Cost: O(nEdge) per proposal (same
#'   as SPR). The adaptive scheduler will downweight TBR on small trees where
#'   SPR is sufficient.
#'   Alternatively, set via `moves`.
#' @param pSpr Logical; include the parsimony-guided SPR move (default
#'   `TRUE`). Like standard SPR but weights candidate regraft positions by
#'   Fitch parsimony score, so topologically better positions are proposed
#'   more often. Much cheaper than Gibbs SPR (no likelihood evaluation per
#'   candidate), but better guided than uniform SPR.
#'   See Yang & Rodríguez (2013); Ronquist et al. (2020).
#'   Alternatively, set via `moves`.
#' @param gibbsWarmupFactor Numeric in (0, 1]; weight of the Gibbs kPrime
#'   sweep relative to other moves during warmup (default `1/3`). A lower
#'   value reduces warmup overhead from the sweep; the weight is restored at
#'   the warmup-to-tuning transition.
#' @param joint2d Logical; include 2D joint Bactrian proposals for
#'   correlated parameter pairs (default `TRUE`). Proposes correlated
#'   updates to tree_length × rate_log_sd (and tree_length × rate_loss
#'   when neomorphic characters are present) using a bivariate Bactrian
#'   kernel. The correlation is estimated from the chain's samples, last
#'   from the first tuning window, or with `autoTune = FALSE` from the first
#'   50 samples if warmup was too short to estimate it; it is then
#'   fixed. No effect when parameters are uncorrelated (degenerates to
#'   independent proposals).
#'   Alternatively, set via `moves`.
#' @param blockGibbsBranch Logical; include the block Gibbs branch-length
#'   sweep move (default `FALSE`). Each call sweeps over all edge pairs
#'   in random-permutation order, sampling each from an approximate
#'   conditional via `nBranchBins` bin evaluations and independent MH
#'   accept/reject. Cost: O(nEdge * B) likelihood evaluations per call.
#'   Useful when single-edge moves (BetaSimplex, weighted branch scale)
#'   mix slowly through the branch-length space. The adaptive scheduler
#'   accounts for the multi-dimensional nature of this move via its `dim`
#'   field.
#'   Alternatively, set via `moves`.
#' @param dirichletBranch Logical; include the block Dirichlet simplex
#'   branch-length move (default `TRUE`). Each proposal selects K random
#'   edges, draws new fractions from a Dirichlet centered on current values,
#'   and rescales the remaining edges to maintain the simplex. Cost: one
#'   likelihood evaluation per proposal (same as BetaSimplex).
#'   Alternatively, set via `moves`.
#' @param dirichletK Integer or `NULL`; number of edges to update per
#'   Dirichlet branch proposal. Default `NULL` uses `min(nEdge, 5)`.
#'   Smaller values give higher acceptance but smaller moves; larger
#'   values give bolder moves at the cost of lower acceptance.
#' @param localDirichlet Logical; include a localized Dirichlet branch
#'   proposal that selects K *connected* edges via BFS from a random
#'   starting edge (default `TRUE`). The connected selection produces
#'   compact dirty sets for efficient partial CL evaluation, and targets
#'   correlated local branch lengths.
#'   Alternatively, set via `moves`.
#' @param localDirichletK Integer or `NULL`; number of connected edges
#'   for the localized Dirichlet proposal. Default `NULL` uses
#'   `min(nEdge, 6)`.
#' @param nBranchBins Integer; number of branch-fraction bins for weighted
#'   and block Gibbs moves (default `10L`). Used by `weightedBranchScale`,
#'   `weightedSpr`, `weightedSubtreeSwap`, and `blockGibbsBranch`.
#'   Ignored when all bin-based moves are disabled. Higher values increase
#'   accuracy of the Gibbs approximation but cost more likelihood
#'   evaluations.
#' @param moveWeights Named numeric vector of user-pinned move weights,
#'   or `NULL` (default). When non-NULL, each named entry fixes the
#'   probability of proposing that move type. Names must match valid move
#'   names (e.g., `"nni"`, `"spr"`, `"gibbs_spr"`, `"tree_length"`, etc.).
#'   Values must be positive and sum to at most 1. Gibbs and slice moves
#'   are also pinned, at their initial weights, and a run stops with an
#'   error if the pins leave no weight for the other moves. Remaining
#'   probability is distributed among un-pinned moves by the adaptive
#'   scheduler during warmup. Example:
#'   `moveWeights = c(nni = 0.3, spr = 0.2)` fixes NNI at 30% and SPR at
#'   20%, with the remaining 50% allocated adaptively among other moves.
#'   To disable adaptive scheduling entirely, pin all moves (sum to 1).
#'   See section **Three-phase MCMC** below.
#' @param nCore Integer. Number of parallel worker processes for independent
#'   runs. Default `getOption("mc.cores", 1L)`, matching the convention used
#'   by \pkg{TreeDist}. With `nCore = 1` (the default), runs execute serially.
#'   With `nCore > 1` and `nRuns > 1`, runs are dispatched as background R
#'   processes via [callr::r_bg()] and the parent process polls for
#'   convergence. If `nRuns == 1`, `nCore` is ignored (within-run
#'   parallelism is a separate facility). When `nRuns > nCore`, runs are
#'   dispatched from a rolling pool of `nCore` workers: as each finishes,
#'   the next pending run launches in its place. Cross-run convergence
#'   (`maxRhat`) cannot trigger early in this regime — it activates only
#'   once every run has produced samples — so prefer `nRuns <= nCore`
#'   when convergence-based early stopping matters.
#'
#'   **Parallel runs are fully resumable.** Each callr worker writes its
#'   own per-run `.ckp` file every `checkEvery` iterations (paths derived
#'   from `checkpointFile`: `run.ckp` -> `run_1.ckp`, `run_2.ckp`, ...).
#'   On SIGKILL, SLURM walltime overrun, or Ctrl-C, work is lost only
#'   back to the most recent per-run checkpoint -- bounded by `checkEvery`
#'   iterations per run.  [ResumeMkPrime()] (or just re-running the same
#'   [RunMkPrime()] call with `overwrite = FALSE`) synthesises the master
#'   checkpoint from the per-run `.ckp` files when the parent process did
#'   not exit cleanly.  Checkpoint writes use a tmp+rename idiom so a
#'   SIGKILL during a save leaves the previous `.ckp` intact.
#' @param pollInterval Integer. Seconds between convergence polls in parallel
#'   mode. Ignored when `nCore = 1`. Default `10L`.
#' @param cancelGrace Integer (seconds) or `Inf`. After a stopping criterion
#'   fires (cancel file, `maxTime`, convergence), each parallel worker is sent
#'   a cancel file and given `cancelGrace` seconds to finish its current batch
#'   and exit cleanly. Workers still alive after the grace period are
#'   hard-killed. Default `30L`.
#'
#'   Trade-off:
#'   - **Shorter grace** → quicker abort, but workers mid-batch are hard-killed
#'     and their in-progress samples are lost (may trigger PAR-006-style
#'     all-killed scenarios if batches are longer than the grace period).
#'   - **Longer grace** → cancel is slower, but workers finish their batch
#'     reliably before stopping.
#'   - `Inf` → wait indefinitely; workers are never hard-killed. Use when
#'     batch completion is more important than a timely abort.
#'
#'   Ignored when `nCore = 1`.
#' @param cacheBonus Numeric specifying the factor applied to the weights of
#'   the moves that reuse cached partial likelihoods (NNI, SPR, `beta_simplex`,
#'   Dirichlet, `local_dirichlet`) on the iteration after one of them is
#'   proposed; 1 disables the boost, which has no effect when
#'   [MkPrimeModel()] sets `qHeterogeneity = TRUE` or
#'   `likelihoodMode = "marginal_k"`.
#' @param moves Named list of logicals switching moves on or off, keyed by
#'   the toggle names in the table below; moves not listed keep their default.
#'   Setting a move both here and as its own argument is an error unless the
#'   two agree.
#'
#'   | Name | Default | Name | Default |
#'   |------|---------|------|---------|
#'   | `gibbsSpr` | `TRUE` | `weightedSubtreeSwap` | `FALSE` |
#'   | `gibbsSubtreeSwap` | `TRUE` | `blockGibbsBranch` | `FALSE` |
#'   | `tbr` | `TRUE` | `gibbsPMarginal` | `FALSE` |
#'   | `pSpr` | `TRUE` | `dirichletBranch` | `TRUE` |
#'   | `joint2d` | `TRUE` | `localDirichlet` | `TRUE` |
#'   | `weightedBranchScale` | `FALSE` | `weightedSpr` | `FALSE` |
#' @param tuning Named list of initial tuning parameters for each move
#'   type. See Details.
#'
#' @details
#' Default tuning values:
#' - `scale_tree_length`: 0.5
#' - `beta_simplex`: 10
#' - `scale_rate_loss`: 0.5
#' - `scale_rate_log_sd`: 0.5
#' - `scale_p`: 0.5
#' - `int_walk_window`: 1
#' - `block_kprime_window`: 1
#' - `dirichlet_class_w_alpha`: 10, the concentration of the Dirichlet
#'   proposal on the partition class weights; larger values take smaller
#'   steps.
#'
#' Warmup adapts each value towards its move's target acceptance rate, and
#' each chain of a tempered ladder adapts its own.
#'
#' ## Stopping criteria
#'
#' Sampling stops when two consecutive convergence checks, `checkEvery`
#' iterations apart, both meet every criterion that is set; one favourable
#' check is not enough.
#'
#' The criteria judge every sampled scalar except `log_likelihood`, the
#' per-character `kPrime_i`, branch lengths, and columns no move updates
#' (such as `p` when there are no transformational characters). This includes
#' `kprime_alpha`, `kprime_beta`, `beta_scale`, the per-class `rate_log_sd`
#' columns, `w_*` and `hyper_tau`. A judged parameter whose ESS or R-hat cannot
#' be computed -- because it did not move, holds a non-finite value, or
#' different runs are stuck at different values -- blocks the stop rather
#' than being skipped.
#'
#' A run on its own (`nRuns = 1`, or serial runs with `nCore = 1`) judges
#' `minEss` on its convergence window: at first its last
#' `max(bufferSize, 4 * checkEvery / thin)` samples. A window's ESS is
#' bounded by its length, so whenever a full window falls short of
#' `minEss`, it is enlarged in proportion to the shortfall (at most
#' fourfold per check) and fills with later samples. A large `minEss`
#' thus costs memory and time, but is not capped by the window. Parallel runs, and
#' serial runs in their cross-run
#' phase, judge `minEss` and `maxRhat` on the full logs.
#'
#' With `nRuns > 1` and `nCore = 1`, a `maxRhat` job samples each run in turn
#' until its own criteria are met (or, with `maxRhat` alone, for two checks),
#' then extends every run by at least 1000 iterations at a time until the
#' cross-run check passes twice in a row. With `nCore > 1`, a check counts
#' towards the pair only once the logs have gained a `checkEvery`'s worth of
#' samples.
#'
#' `minTreeEss` is judged per run, on up to `max(1000, 1.5 * minTreeEss)`
#' evenly spaced trees. With `nCore > 1`, each run reports its verdict to the
#' cross-run check, which stops the job only once every run meets
#' `minTreeEss`; with `minTreeEss` alone, each run stops when it meets it. A
#' run that has sampled a single topology has no tree ESS, and warns: one run
#' cannot tell a stuck chain from a posterior concentrated on one topology.
#' Runs, which start apart, can: once every run has settled on the same
#' topology, `minTreeEss` is met. With `nCore = 1`, a run that meets every
#' other criterion stops so that the next can start; if the runs then disagree,
#' or `nRuns = 1`, the job stops as `"single_topology"`, unconverged.
#'
#' A criterion that can never be met -- `maxRhat` with one run, or
#' `minTreeEss` with a fixed topology -- does
#' not prevent the run, but draws a warning: the run then ends only at
#' `nIter`, `maxTime` or a cancel file.
#'
#' ## Parallel tempering
#'
#' When `nChains > 1`, chains run at different temperatures. The cold
#' chain (beta = 1) targets the true posterior. Heated chains (beta < 1)
#' flatten the likelihood surface, aiding exploration. Chain swap proposals
#' (see M-030) exchange states between adjacent temperatures.
#'
#' ## Gibbs and weighted moves
#'
#' The Gibbs moves (`gibbsSpr`, `gibbsSubtreeSwap`) evaluate all candidate
#' topologies and sample proportional to their posterior weight. They cost
#' O(N) likelihood evaluations per proposal (where N is the number of
#' candidates, roughly the number of edges) but often achieve much better
#' mixing than standard NNI/SPR. On larger trees (> ~20 tips), the
#' per-invocation cost grows quadratically and may outweigh the mixing gain.
#' Initial Gibbs weights are therefore capped to limit their time share;
#' the adaptive scheduler refines further during warmup.
#'
#' The weighted moves (`weightedBranchScale`, `weightedSpr`,
#' `weightedSubtreeSwap`) additionally marginalise over a discrete grid
#' of branch-fraction placements. This produces proposals that are
#' approximately independent of the current state but costs
#' O(B) or O(N * B) likelihood evaluations. These are off by default
#' and recommended only when standard + Gibbs moves show poor mixing.
#'
#' The block Gibbs branch-length sweep (`blockGibbsBranch`) updates all
#' edge pairs in a single MCMC move via random-permutation-scan
#' MH-within-Gibbs. Each edge pair is sampled from an approximate
#' conditional (bin-based, same as `weightedBranchScale`) and
#' accepted/rejected independently. Cost: O(nEdge * B). Off by default.
#' The adaptive scheduler accounts for its multi-dimensional nature via
#' a `dim` field (= nEdge) in the score formula.
#'
#' ## Three-phase MCMC: Warmup / Tuning / Sample
#'
#' The MCMC engine runs in three phases, shown in the progress display:
#'
#' **Warmup.** Tuning parameters (scale, window), move weights
#' (acceptances per second of wall-clock time), and temperatures (parallel
#' tempering) all adapt. Each chain tunes its own step sizes, but move
#' weights are adapted from the cold chain alone and shared by every chain
#' in the temperature ladder. The phase ends automatically when the cold
#' chain's log-posterior stabilises (Geweke z-score test), or when
#' `maxWarmup` is reached. No samples are saved.
#'
#' **Tuning.** The chain is approximately stationary. Move weights
#' are optimised to maximise min-ESS/s (minimum effective sample
#' size per second across parameters) using a perturbation bandit.
#' Each round evaluates the current and perturbed weight vectors
#' over short windows, adopting a candidate only when it beats the
#' incumbent by more than the noise in its ESS estimate. Tuning samples
#' are discarded. Step sizes are frozen at their warmup values, and
#' joint-proposal correlations at their estimate from the first tuning
#' window. The phase ends after
#' `tuningRounds` rounds or `tuningBudget` iterations, or, when `minEss`
#' is set, sooner once tuning stops paying for itself: when, in two
#' consecutive rounds, the
#' time already spent on warmup and tuning exceeds the time the best
#' kernel needs to collect this run's share of `minEss`.
#' With finite `nIter`, its windows are sized so that it uses at most about
#' half the iterations left after warmup. If even one round cannot end before
#' `nIter`, the run stops there with a warning and `stop_reason` `"too_short"`,
#' rather than spend the rest of its iterations without sampling.
#' Set `autoTune = FALSE` to skip this phase.
#'
#' **Sample.** Move weights are frozen and posterior samples are
#' collected; a joint-proposal correlation that warmup could not estimate is
#' estimated from the first 50 samples, then fixed. Convergence is checked
#' every `checkEvery` iterations.
#' The run terminates when the stopping criteria are met (see
#' **Stopping criteria**), `maxTime` is reached, or `nIter`
#' iterations complete.
#'
#' Use `moveWeights` to pin specific move frequencies and exclude
#' them from adaptation in all phases.
#'
#' @return An S3 object of class `MkPrimeMCMC`.
#' @family model setup
#' @export
MkPrimeMCMC <- function(
    nIter = Inf,
    thin = "auto",
    treeThin = NULL,
    warmup = NULL,
    minWarmup = 2000L,
    maxWarmup = NULL,
    autoTune = TRUE,
    tuningBudget = 24000L,
    tuningRounds = 5L,
    nRuns = 2L,
    nChains = 1L,
    heat = 0.2,
    heatMax = 0.5,
    maxTime = NULL,
    minEss = NULL,
    maxRhat = NULL,
    minTreeEss = NULL,
    checkEvery = 1000L,
    cancelFile = NULL,
    checkpointFile = NULL,
    treeFile = NULL,
    logFile = NULL,
    bufferSize = 500L,
    plotEvery = NULL,
    progressFn = NULL,
    gibbsSpr = TRUE,
    gibbsSubtreeSwap = TRUE,
    tbr = TRUE,
    pSpr = TRUE,
    joint2d = TRUE,
    weightedBranchScale = FALSE,
    weightedSpr = FALSE,
    weightedSubtreeSwap = FALSE,
    blockGibbsBranch = FALSE,
    gibbsPMarginal = FALSE,
    dirichletBranch = TRUE,
    dirichletK = NULL,
    localDirichlet = TRUE,
    localDirichletK = NULL,
    nBranchBins = 10L,
    moveWeights = NULL,
    cacheBonus = 5,
    tuning = list(),
    nCore = getOption("mc.cores", 1L),
    pollInterval = 10L,
    cancelGrace = 30L,
    gibbsWarmupFactor = 1/3,
    moves = list()
) {
  nIter <- if (is.infinite(nIter)) Inf else as.integer(nIter)
  if (!identical(thin, "auto")) {
    thin <- as.integer(thin)
    if (is.na(thin) || thin < 1L) {
      cli::cli_abort("{.arg thin} must be {.val auto} or a positive integer.")
    }
  }
  if (!is.null(treeThin)) {
    treeThin <- as.integer(treeThin)
    if (is.na(treeThin) || treeThin < 1L) {
      cli::cli_abort("{.arg treeThin} must be a positive integer or NULL.")
    }
  }
  # --- Three-phase warmup / tuning / sampling parameters ---
  # Legacy `warmup` maps to `maxWarmup` with deprecation notice.
  # When warmup is explicitly passed and autoTune was not, disable
  # autoTune for backward compatibility (old two-phase behaviour).
  autoTuneExplicit <- "autoTune" %in% names(match.call())

  if (!is.null(warmup)) {
    cli::cli_warn(c(
      "{.arg warmup} is deprecated; use {.arg maxWarmup} instead.",
      "i" = "Setting {.arg maxWarmup} = {warmup}."
    ))
    if (is.null(maxWarmup)) maxWarmup <- as.integer(warmup)
    # Legacy compat: disable autoTune unless user explicitly asked for it
    if (!autoTuneExplicit) autoTune <- FALSE
  }
  if (is.null(maxWarmup)) {
    maxWarmup <- if (is.finite(nIter)) as.integer(nIter / 2L) else 50000L
  }
  maxWarmup  <- as.integer(maxWarmup)
  minWarmup  <- as.integer(minWarmup)
  autoTune   <- as.logical(autoTune)
  tuningBudget <- as.integer(tuningBudget)
  tuningRounds <- as.integer(tuningRounds)

  if (minWarmup > maxWarmup) {
    cli::cli_warn(c(
      "{.arg minWarmup} ({minWarmup}) exceeds {.arg maxWarmup} ({maxWarmup}).",
      "i" = "Setting {.arg minWarmup} = {.arg maxWarmup}."
    ))
    minWarmup <- maxWarmup
  }
  if (autoTune && tuningBudget < 1L) {
    cli::cli_abort("{.arg tuningBudget} must be a positive integer.")
  }
  if (autoTune && tuningRounds < 1L) {
    cli::cli_abort("{.arg tuningRounds} must be a positive integer.")
  }

  # Backward compat: store maxWarmup in the `warmup` slot so that

  # existing code paths (.RunMkPrimeSingleRun) can use it as the
  # hard ceiling. The state machine will handle auto-detection.
  warmup <- maxWarmup

  nRuns <- as.integer(nRuns)
  nChains <- as.integer(nChains)

  if (nRuns < 1L) {
    cli::cli_abort("{.arg nRuns} must be at least 1.")
  }
  if (nChains < 1L) {
    cli::cli_abort("{.arg nChains} must be at least 1.")
  }
  if (nChains > 1L) {
    if (!is.numeric(heatMax) || length(heatMax) != 1L || is.na(heatMax) ||
        heatMax <= 0.01 || heatMax >= 1) {
      cli::cli_abort("{.arg heatMax} must be a number in (0.01, 1), got {heatMax}.")
    }
    if (heat <= 0 || heat >= 1) {
      cli::cli_abort("{.arg heat} must be in (0, 1), got {heat}.")
    }
    if (heat < 0.01 || heat > heatMax) {
      cli::cli_warn(c(
        "{.arg heat} = {heat} lies outside [0.01, {heatMax}].",
        "i" = "Warmup will move it to {max(0.01, min(heat, heatMax))} when it \\
               first adapts the temperature ladder."
      ))
    }
  }
  if (!is.null(cancelFile)) {
    if (!is.character(cancelFile) || length(cancelFile) != 1L) {
      cli::cli_abort("{.arg cancelFile} must be a length-1 character string or NULL.")
    }
  }
  if (!is.null(logFile)) {
    if (!is.character(logFile) || length(logFile) != 1L) {
      cli::cli_abort("{.arg logFile} must be a length-1 character string or NULL.")
    }
    # Append .log if no extension
    if (!grepl("\\.", basename(logFile))) {
      logFile <- paste0(logFile, ".log")
    }
    # Auto-derive treeFile from logFile when not specified
    if (is.null(treeFile)) {
      treeFile <- sub("\\.[^.]+$", "_trees.nwk", logFile)
    }
    # Auto-derive checkpointFile from logFile when not specified
    if (is.null(checkpointFile)) {
      checkpointFile <- sub("\\.[^.]+$", ".ckp", logFile)
    }
  }
  # FALSE → disable (convert to NULL for downstream code)
  if (identical(treeFile, FALSE)) treeFile <- NULL
  if (identical(checkpointFile, FALSE)) checkpointFile <- NULL
  bufferSize <- as.integer(bufferSize)
  if (bufferSize < 1L) {
    cli::cli_abort("{.arg bufferSize} must be a positive integer.")
  }

  moves <- .CheckMoves(moves)
  given <- intersect(.kMoveToggles, names(match.call()))
  for (m in names(moves)) {
    if (m %in% given && !identical(as.logical(get(m)), moves[[m]])) {
      cli::cli_abort(
        "{.arg {m}} is {.val {get(m)}} but {.code moves${m}} is          {.val {moves[[m]]}}; set it once."
      )
    }
    assign(m, moves[[m]])
  }

  tbr <- as.logical(tbr)
  pSpr <- as.logical(pSpr)
  joint2d <- as.logical(joint2d)
  gibbsSpr <- as.logical(gibbsSpr)
  gibbsSubtreeSwap <- as.logical(gibbsSubtreeSwap)
  weightedBranchScale <- as.logical(weightedBranchScale)
  weightedSpr <- as.logical(weightedSpr)
  weightedSubtreeSwap <- as.logical(weightedSubtreeSwap)
  blockGibbsBranch <- as.logical(blockGibbsBranch)
  gibbsPMarginal <- as.logical(gibbsPMarginal)
  dirichletBranch <- as.logical(dirichletBranch)
  if (!is.null(dirichletK)) {
    dirichletK <- as.integer(dirichletK)
    if (is.na(dirichletK) || dirichletK < 2L) {
      cli::cli_abort("{.arg dirichletK} must be at least 2, got {dirichletK}.")
    }
  }
  localDirichlet <- as.logical(localDirichlet)
  if (!is.null(localDirichletK)) {
    localDirichletK <- as.integer(localDirichletK)
    if (is.na(localDirichletK) || localDirichletK < 2L) {
      cli::cli_abort("{.arg localDirichletK} must be at least 2, got {localDirichletK}.")
    }
  }
  nBranchBins <- as.integer(nBranchBins)
  if (nBranchBins < 2L) {
    cli::cli_abort("{.arg nBranchBins} must be at least 2, got {nBranchBins}.")
  }

  # Validate moveWeights (M-092: adaptive scheduler)
  if (!is.null(moveWeights)) {
    if (is.list(moveWeights)) moveWeights <- unlist(moveWeights)
    if (!is.numeric(moveWeights) || is.null(names(moveWeights))) {
      cli::cli_abort(
        "{.arg moveWeights} must be a named numeric vector or NULL."
      )
    }
    validNames <- .ValidMoveNames()
    nms <- names(moveWeights)
    # Per-class moves are instantiated as "<type>_<classIdx>".
    isPerClass <- grepl("_[0-9]+$", nms) &
      sub("_[0-9]+$", "", nms) %in% .kPerClassMoveTypes
    bad <- nms[!(nms %in% validNames | isPerClass)]
    if (length(bad) > 0L) {
      cli::cli_abort(
        "{.arg moveWeights} contains unknown move name{?s}: {.val {bad}}."
      )
    }
    if (any(moveWeights <= 0)) {
      cli::cli_abort("All {.arg moveWeights} values must be positive.")
    }
    if (sum(moveWeights) > 1.0 + 1e-8) {
      cli::cli_abort(
        "{.arg moveWeights} sum to {sum(moveWeights)}, which exceeds 1.0."
      )
    }
  }

  defaults <- list(
    scale_tree_length = 0.5,
    beta_simplex = 10,
    scale_rate_loss = 0.5,
    scale_rate_log_sd = 0.5,
    scale_p = 0.5,
    scale_logit_p = 1.0,
    scale_rate_neo = 0.5,
    scale_beta_scale = 0.5,
    scale_joint_tl_rls = 0.5,
    scale_joint_tl_rl = 0.5,
    scale_joint_tl_rn = 0.5,
    dirichlet_alpha = 0.1,
    local_dirichlet_alpha = 0.1,
    scale_class_rate_log_sd = 0.5,
    scale_hyper_tau         = 0.5,
    dirichlet_class_w_alpha = 10,
    int_walk_window = 1,
    block_kprime_window = 1,
    slice_width_rate_loss = 1.0,
    slice_width_rate_neo = 1.0,
    slice_width_rate_log_sd = 1.0,
    slice_width_tree_length = 1.0,
    slice_width_beta_scale = 1.0,
    # (s, r) reparameterisation: s is on log scale (concentration); r is on
    # logit scale (shape). A wider initial r-width is sensible because the
    # logit scale stretches the unit interval to (-∞, ∞).
    slice_width_kprime_s = 0.5,
    slice_width_kprime_r = 1.0
  )
  tuning <- modifyList(defaults, tuning)

  if (!is.null(checkEvery)) checkEvery <- as.integer(checkEvery)
  if (!is.null(plotEvery)) plotEvery <- as.integer(plotEvery)

  nCore <- as.integer(nCore)
  if (is.na(nCore) || nCore < 1L) {
    cli::cli_abort("{.arg nCore} must be a positive integer.")
  }
  physCores <- parallel::detectCores(logical = FALSE)
  if (!is.na(physCores) && nCore > physCores) {
    cli::cli_warn(c(
      "{.arg nCore} = {nCore} exceeds physical cores ({physCores}).",
      "i" = "Proceeding anyway; reduce if memory-bound."
    ))
  }
  pollInterval <- as.integer(pollInterval)
  if (pollInterval < 1L) {
    cli::cli_abort("{.arg pollInterval} must be a positive integer.")
  }
  # cancelGrace: positive integer (seconds) or Inf (wait forever).
  # Inf is stored as-is; .RunParallelRuns converts it to .Machine$integer.max
  # for processx's wait(timeout = ...) which does not accept Inf directly.
  if (is.infinite(cancelGrace)) {
    cancelGrace <- Inf
  } else {
    cancelGrace <- suppressWarnings(as.integer(cancelGrace))
    if (is.na(cancelGrace) || cancelGrace < 1L) {
      cli::cli_abort(
        "{.arg cancelGrace} must be a positive integer (seconds) or {.val Inf}."
      )
    }
  }
  cacheBonus <- as.numeric(cacheBonus)
  if (is.na(cacheBonus) || cacheBonus < 1) {
    cli::cli_abort("{.arg cacheBonus} must be >= 1, got {cacheBonus}.")
  }

  # Resolve progressFn / plotEvery defaults
  # Use match.call() to distinguish "user passed NULL" from "user omitted arg"
  mc <- match.call()
  plotEveryExplicit   <- "plotEvery"  %in% names(mc)
  progressFnExplicit <- "progressFn" %in% names(mc)

  # In interactive sessions, enable live trace plots unless explicitly disabled
  if (interactive() && !plotEveryExplicit && !progressFnExplicit) {
    plotEvery <- checkEvery
    progressFn <- MkpTracePlot
  }

  if (identical(progressFn, "default")) {
    progressFn <- MkpTracePlot
  }

  # If plotEvery is set but progressFn was not explicitly provided,
  # default to MkpTracePlot
  if (!is.null(plotEvery) && !progressFnExplicit && is.null(progressFn)) {
    progressFn <- MkpTracePlot
  }

  if (!is.null(progressFn) && !is.function(progressFn)) {
    cli::cli_abort(
      "{.arg progressFn} must be a function, {.val default}, or {.val NULL}."
    )
  }

  structure(
    list(nIter = nIter, thin = thin, treeThin = treeThin, warmup = warmup,
         minWarmup = minWarmup, maxWarmup = maxWarmup,
         autoTune = autoTune, tuningBudget = tuningBudget,
         tuningRounds = tuningRounds,
         nRuns = nRuns, nChains = nChains, heat = heat, heatMax = heatMax,
         maxTime = maxTime, minEss = minEss, maxRhat = maxRhat,
         minTreeEss = minTreeEss, checkEvery = checkEvery,
         cancelFile = cancelFile, checkpointFile = checkpointFile,
         treeFile = treeFile, logFile = logFile, bufferSize = bufferSize,
         plotEvery = plotEvery, progressFn = progressFn,
         tbr = tbr, pSpr = pSpr, joint2d = joint2d,
         gibbsSpr = gibbsSpr, gibbsSubtreeSwap = gibbsSubtreeSwap,
         weightedBranchScale = weightedBranchScale,
         weightedSpr = weightedSpr,
         weightedSubtreeSwap = weightedSubtreeSwap,
         blockGibbsBranch = blockGibbsBranch,
         gibbsPMarginal = gibbsPMarginal,
         dirichletBranch = dirichletBranch,
         dirichletK = dirichletK,
         localDirichlet = localDirichlet,
         localDirichletK = localDirichletK,
         nBranchBins = nBranchBins,
         moveWeights = moveWeights,
         cacheBonus = cacheBonus,
         tuning = tuning,
         nCore = nCore, pollInterval = pollInterval,
         cancelGrace = cancelGrace,
         gibbsWarmupFactor = gibbsWarmupFactor),
    class = "MkPrimeMCMC"
  )
}

.kMoveToggles <- c(
  "gibbsSpr", "gibbsSubtreeSwap", "tbr", "pSpr", "joint2d",
  "weightedBranchScale", "weightedSpr", "weightedSubtreeSwap",
  "blockGibbsBranch", "gibbsPMarginal", "dirichletBranch", "localDirichlet"
)

# Validate the `moves` argument of [MkPrimeMCMC()]; returns it unchanged.
#
# @keywords internal
.CheckMoves <- function(moves) {
  if (!is.list(moves)) {
    cli::cli_abort("{.arg moves} must be a named list of logicals.")
  }
  nms <- names(moves) %||% character(length(moves))
  if (anyNA(nms) || any(!nzchar(nms))) {
    cli::cli_abort("Every element of {.arg moves} must be named.")
  }
  if (anyDuplicated(nms)) {
    cli::cli_abort(
      "{.arg moves} names each move once; repeated:        {.val {unique(nms[duplicated(nms)])}}."
    )
  }
  bad <- setdiff(nms, .kMoveToggles)
  if (length(bad)) {
    nearest <- vapply(bad, function(b) {
      d <- utils::adist(b, .kMoveToggles, ignore.case = TRUE)
      if (min(d) <= 3) .kMoveToggles[which.min(d)] else NA_character_
    }, character(1))
    valid <- .kMoveToggles
    hint <- if (anyNA(nearest)) {
      c("i" = "Valid moves: {.val {valid}}.")
    } else {
      c("i" = "Did you mean {.val {nearest}}?")
    }
    cli::cli_abort(c(
      "{.arg moves} has unknown move{?s}: {.val {bad}}.", hint
    ))
  }
  notLgl <- nms[!vapply(moves, function(v) {
    is.logical(v) && length(v) == 1L && !is.na(v)
  }, logical(1))]
  if (length(notLgl)) {
    cli::cli_abort(
      "{.arg moves} values must be {.val TRUE} or {.val FALSE};        check {.val {notLgl}}."
    )
  }
  # Return:
  moves
}
