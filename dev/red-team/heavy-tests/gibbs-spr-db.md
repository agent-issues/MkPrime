# gibbs-spr-db — exact π-invariance magnitude measurement and regression gate for `gibbs_spr`

## What this tests

The original `gibbs_spr` was **not π-invariant**, confirmed analytically
(`dev/red-team/proofs/esjd-allocation.md` §Q4). Under the flat Dirichlet(1,…,1)
branch prior the set **E** of trees carrying two exactly-equal incident edges is
π-null; every accepted move landed in **E**; therefore `(πK)(E) > 0 = π(E)`.
`a1ceb37` replaced it with a Metropolis–Hastings kernel
(`dev/plans/2026-08-12-gibbs-spr-fix-design.md`).

This harness exists for two jobs:

* **(a) Magnitude.** How far is the sampled distribution from the exact target,
  in units someone can act on — what fraction of posterior samples sit on the
  π-null manifold, and how badly is the branch-length distribution distorted?
* **(b) Regression gate.** Fail on a non-invariant kernel. The
  `spr_fixed_surrogate` arm (uniform τ + Jacobian + MH) passes the same gate, so
  a red gate is meaningful.

It also settles the subsidiary dispute in `hastings-tree-moves.md` §5, which
called the move "watertight with caveats" on the grounds that the τ = 1/2
restriction "is compensated by separate branch-length moves" — that is the
harness's **Q2**.

### Which code path is driven

`gibbs_spr` has three evaluation paths in `src/mcmc.cpp`, sharing
`gibbs_spr_plan()` and `gibbs_spr_finish()`:

| Path | Function | Driven here? |
|---|---|---|
| main partial-CL | `gibbs_spr_impl()` | **yes** |
| Q-heterogeneity | `gibbs_spr_impl_het()` | no |
| full-evaluation fallback | `gibbs_spr_impl_full()` | no |

The fixture uses no Q-heterogeneity and `coding = "variable"`, so it takes the
**main partial-CL path**, the one a default run executes.

## Theoretical basis

### The exact target

Set **β = 0**. `do_move_cpp(..., beta = 0)` passes β straight to the move
implementations, so every Gibbs weight becomes `exp(0 · (LL − max)) = 1` and
every MH log-ratio loses its likelihood term. The target reduces to the prior,
and in `cpp_log_prior` the branch-fraction prior is

```cpp
// Dirichlet(1,...,1) = log((n-1)!) = lgamma(n)
lp += std::lgamma(static_cast<double>(relBrLengths.size()));
```

i.e. **flat on the simplex**, with no topology term. None of the kernels tested
alters `treeLength`, so we condition on `treeLength = 1`. The exact target is

> π = Uniform{labelled unrooted binary topologies on n tips} ⊗ Dirichlet(1,…,1)
> on the 2n−3 edge fractions, the two factors independent.

For n = 6: 105 topologies × the uniform 8-simplex. Crucially **π is exactly
i.i.d.-sampleable**, so the reference is *truth*, not another sampler: a uniform
labelled unrooted topology comes from sequential random-edge insertion (attaching
taxon k+1 at a uniformly chosen edge of a uniform tree on k taxa is uniform over
the (2k−3)!! trees on k+1 taxa), and Dirichlet(1,…,1) from normalised Exp(1)
draws. The script *verifies* the generator in-run — a 105-bucket chi-squared on
the reference draw plus a check that it produces zero exact ties — rather than
asserting it.

A side effect worth recording: because the branch-fraction prior is *constant*,
`gibbs_spr`'s failure to update `state->logPrior` after reallocating branch
lengths is harmless. That is one candidate mechanism ruled out, not a defence of
the move.

### The test: πKᴮ = π from an exact stationary start

A kernel K is π-invariant iff πKᴮ = π for every B. So: draw `x_r ~ π`
**exactly**, apply B sweeps of K, record `y_r`. The `y_r` are **i.i.d. draws
from πKᴮ** — independent across replicates, no burn-in, no thinning, and no
ergodicity or mixing assumption anywhere. Comparing `{T(y_r)}` against `{T(z_j)}`
for an independent exact π sample is then an ordinary two-sample test with valid
p-values. This is strictly stronger than a long thinned chain, whose nominal
p-values are invalid under autocorrelation, and it makes every arm directly
comparable at equal cost.

Bias grows and then saturates in B (πKᴮ → the kernel's own stationary law), so B
is kept moderate and the budget spent on replicates.

### What β = 0 can and cannot show

At β = 0 every selection weight is 1, so the selection-probability ratio in the
acceptance is zero and this gate cannot see errors in it
(`tests/testthat/test-gibbs-spr-candidates.R` covers it). The magnitude numbers
are distortions of the β = 0 target and need not equal the β = 1 posterior
distortion. A β = 1 magnitude estimate is obtainable by prior importance
sampling (draw from π exactly, weight by `exp(logLik)`) and is left as an
extension.

### Statistics — and why the topology marginal is the wrong test on its own

The defect is in the *continuous* part, and the measured results confirm the
earlier proof's concession that the topology marginal is fine. The panel is
therefore dominated by branch-fraction statistics, each with an exact reference:

| Statistic | Exact law under π |
|---|---|
| `topo` — topology bucket (bipartition key) | Uniform over (2n−5)!! buckets |
| `int_frac` — total fraction on internal edges | Beta(n−3, n) |
| `ord_min`, `ord_med`, `ord_max` — order statistics of the fraction vector | uniform spacings |
| `simpson` — Σ xᵢ² | exactly simulable |
| `bal_min` — min over *adjacent* edge pairs of \|xᵢ/(xᵢ+xⱼ) − 0.5\| | exactly simulable; > 0 a.s. |
| `n_tie` — count of adjacent edge pairs with **bit-exactly equal** lengths | **exactly 0 with probability 1** |

`n_tie` is the sharpest diagnostic and is measure-theoretic rather than
statistical: under any continuous π, P(two specified edges exactly equal) = 0.
Both a bit-exact count and a relative-difference (≤ 1e-12) count are reported so
that a last-bit artefact from `preorder_weighted_impl` cannot be mistaken for
the signal, or vice versa. (In practice the two agree exactly.)

Topology keys come from descendant-tip bitmasks over the `parent`/`child`
arrays — root-invariant by construction. `ape::prop.part` is **never** used: it
is root-dependent and has caused a real scoring bug in this project
(`project_scoring_bug`). Adjacency is likewise computed from the arrays
(rooting-invariant: two edge rows are adjacent iff they share a node).

Total-variation distance on the topology marginal is reported against a
**matched H0 baseline** — the TV of an exact π subsample of the same size —
because TV is noise-dominated at small n/nTopos and would otherwise look like a
large deviation for a perfectly correct kernel.

## Arms

Every C++ arm drives the **real compiled kernel** through
`do_move_cpp(dataPtr, statePtr, code, 0L, 0.5, 0.5, 1L, beta = 0)`. Nothing
about those moves is re-implemented in R.

| Arm | Kernel | Role | Gated? |
|---|---|---|---|
| `gibbs_spr` | code 10 alone | the accused (Q1) | yes |
| `gibbs_spr+br_1to1` | code 10, code 4 alternating | composite (Q2) | yes |
| `gibbs_spr+br_1to10` | code 10 then 10 × code 4 | composite, defence's better shot | yes |
| `gibbs_spr+br_1to30` | code 10 then 30 × code 4 | branch-mixing dose-response (full mode only) | no |
| `spr` | code 6 → `spr_proposal_impl` | **primary positive control** | yes |
| `branch_lengths` | code 4 alone | **positive control** for the branch-fraction statistics | yes |
| `tbr` | code 17 → `tbr_proposal_impl` | second correct reference, corroborating | no |
| `spr_fixed_surrogate` | R-level MH on `spr_proposal`, accept at `log U < logHastings` | **gate validity**: the corrected kernel | yes |
| `weighted_spr` | code 13 | report-only (GSPR-003) | no |
| `Rspr_c0.95 … c0.00` | R-level MH accepting at `log U < c · logHastings` | **power ladder** | no |

**Why `spr` is the control.** `spr_proposal_impl()` (`src/proposals.cpp`)
draws `tau = unif_rand()` and returns
`logHastings = log(lRegraft) − log(lMerge)`. The symmetric fraction
density cancels, leaving the Jacobian as the only required term — exactly
correct. `tbr_proposal_impl()` (`src/tree_moves.cpp`) is a second correct
reference, kept *corroborating rather than gating* only because it is a compound
move with more surface area (path reversal, the degenerate `x == v` branch that
consumes an RNG draw and sets `lMergeSub = lSubEdge`), so a deviation there
would be more ambiguous to attribute.

**`weighted_spr` is not a control.** `weighted_spr_impl()` applies the SPR
merge/split Jacobian (GSPR-003, `36ac030`) and the bin-mixture proposal density
(`dev/red-team/proofs/weighted-spr-hastings.md`). It is report-only and
**never** enters the `gibbs_spr` verdict.

**Why the power ladder matters.** `c = 1` is exactly correct; `c < 1` is a
*smooth, non-atomic* bias of tunable size. It measures the detection floor for
biases that do **not** leave the atomic tie fingerprint, which is what makes a
null result on the composite arms interpretable instead of merely quiet.

## Pass criterion

Stated before the code was written.

* **Continuous statistics** (`int_frac`, `ord_min`, `ord_med`, `ord_max`,
  `simpson`, `bal_min`): two-sample Kolmogorov–Smirnov against the exact
  reference. An arm fails a statistic if **p < 2.08e-4**.
* **Topology**: chi-squared against uniform over the (2n−5)!! buckets; fails if
  **p < 2.08e-4**. Full bucket occupancy is additionally required *only* when
  the expected count per bucket is ≥ 20 — below that, empty buckets are ordinary
  Poisson noise under H0 and requiring all of them spuriously fails correct
  kernels (the same trap recorded as SBC-HARNESS-001 in `subtree-swap-db.R`).
* **Ties (`n_tie`)**: fails if the fraction of replicates with at least one
  bit-exactly-equal adjacent edge pair exceeds **1e-3**, against an exact
  reference that must show **exactly 0**. This is a floating-point-coincidence
  guard, not a statistical threshold: two independent doubles coincide with
  probability ~2⁻⁵².

**Threshold rationale.** 6 gated arms × 8 statistics = 48 tests; a family-wise
α of 0.01 gives Bonferroni 0.01/48 = 2.08e-4. The same threshold applies to
accused and control arms alike — which makes the controls *easier* to pass
(correct behaviour) and detection of the accused *harder*, i.e. conservative in
the direction that matters. No tolerance was widened anywhere to obtain a
verdict; the one criterion that was changed after first execution was the
topology-occupancy rule above, which was **loosening a spurious FAIL on correct
kernels**, not loosening a FAIL on the accused (`gibbs_spr` fails on `n_tie`,
`int_frac`, `ord_min` and `bal_min` regardless).

**Verdict logic** — Q1 and Q2 are kept separate, since conflating them is how
this dispute started:

1. Generator self-check fails, **or** either primary control (`spr`,
   `branch_lengths`) fails, **or** `spr_fixed_surrogate` fails → **WARN**: the
   harness is suspect (or the gate cannot certify a fix) and nothing else is
   interpretable.
2. Otherwise `gibbs_spr` failing any gated statistic → **Q1 = FAIL**.
3. Otherwise, PASS is reported **only** if the power ladder detected the smooth
   violation at c = 0.90 (`requiredFloorC`) and every larger one, and
   `gibbs_spr` accepted at least 0.25 of its moves (`requiredAccept`); if not,
   the verdict is **INCONCLUSIVE**. Why 0.25: at 20 000 replicates c = 0.90 is
   still detected 6/6 with the ladder's accepted moves cut to the equivalent of
   0.26 acceptance, and 6/6 at about 0.11.
4. `gibbs_spr+br_1to1` or `gibbs_spr+br_1to10` failing → **Q2 = FAIL**, and the verdict is FAIL. Their
   passing is always reported against the ladder's detection floor, never as a
   bare PASS.

Exit status: 0 PASS, 1 FAIL, 2 WARN, 3 INCONCLUSIVE. Only 0 is a pass, so the
script can be used directly as a CI-style gate.

## How to run

The driver is `do_move_cpp`; **`RunMkPrime()` is never called**, so the mandatory
triple-guard (`maxTime` + `setTimeLimit()` + bash `timeout`) is **vacuous** here.
There is no engine invocation, no streaming output, and no convergence criterion
that can run away — the cost is the fixed reps × sweeps product, printed at
startup. Exactness comes from tiny trees, not long chains.

* **Small-N (execution check):**
  `Rscript dev/red-team/heavy-tests/gibbs-spr-db.R --quick`
  n = 6, 600 replicates, 40 sweeps, 4 800 exact reference draws.
  **Measured: 161–274 s** single-threaded (i7-10700,
  optimized build), about two-thirds of it in `weighted_spr`. It can return FAIL, but its
  power floor (c = 0.50) is too coarse to certify a PASS, so a correct kernel
  reads INCONCLUSIVE (exit 3).
* **Headline configuration** (the committed `verdict.txt`):
  `Rscript dev/red-team/heavy-tests/gibbs-spr-db.R --reps 5000 --sweeps 150`
  The committed file predates the c ≥ 0.9 rule. Its ladder detected c = 0.75
  but not c = 0.90, so its `PASS` reads **INCONCLUSIVE** under that rule. Ladder
  seeds are fixed, so expect the same from a rerun at this scale: certifying a
  PASS needs the full default. It is a rerun on the corrected kernel; the headline FAIL
  on the unfixed kernel is the `verdict.txt` of `30e3f98`, and `a1ceb37`'s was a
  quick-mode 600 × 40 run. A rerun at `f71a19a` gave power floor |relBias|
  0.092, `gibbs_spr` E[int_frac] bias −0.82 %, KS min p 0.169.
  **Measured** 18.8 min of arm time plus 14 s reference generation.
  The two most expensive arms are `gibbs_spr+br_1to30` (466 s) and
  `weighted_spr` (212 s). That timing no longer holds: a 200-replicate probe
  projects about 3 h at this scale, mostly `weighted_spr`.
* **Full default:** `Rscript dev/red-team/heavy-tests/gibbs-spr-db.R`
  (20 000 replicates, 150 sweeps) — **projected ~13 h** local, single-threaded
  (optimized build, scaled from 200 replicates), of which the gated arms and the
  ladder are under 3 h; the rest is report-only arms, mostly `weighted_spr` and
  `br_1to30`.
  The scale for a PASS verdict. With the fixed ladder seeds it detects
  c = 0.95 (p = 3.9e-7), 0.90 (7.3e-15) and 0.75 (c = 0.50 and 0.00 were not
  rerun). Across other seeds c = 0.90 was detected 8/8 at 20 000 replicates and
  15/20 at 5 000; c = 0.95 6/8 at 20 000.
* Overrides: `--reps N --sweeps B --n NTIP --ref-mult M`.
* Only the headline and full-default scales write
  `gibbs-spr-db-results/`; any other run writes to
  `gibbs-spr-db-local/n…-r…-s…-m…/` (untracked).
* **Hamilton is not recommended and deliberately not scripted.** Nothing here
  needs it: an unfixed kernel fails at a few hundred replicates, and Q2's power is
  replicate-limited rather than wall-clock-limited. If a detection floor an
  order of magnitude below the local one were ever wanted, the ask would be a
  16-task array (one seed per task, `--reps 200000 --sweeps 150`, ~2 h/task),
  each task writing only its per-replicate statistic matrix (~20 MB), so the
  `feedback_no_oversample` /nobackup budget is untouched.

## Measured result on the unfixed kernel (`30e3f98`; n = 6, 5 000 replicates, 150 sweeps)

`VERDICT: FAIL`. All four reference kernels are indistinguishable from the exact
target (`spr` p = 0.093, `branch_lengths` p = 0.284, `tbr` p = 0.103,
`spr_fixed_surrogate` p = 0.15 — all far above α = 2.08e-4), and every one of
them puts **zero** mass on the π-null set. The detection floor for a *smooth*
violation is c = 0.75, i.e. |relBias| ≈ 0.09, coarser than the c ≥ 0.9 that a
PASS now requires.

| Arm | π-null mass | E[`int_frac`] bias | min KS p |
|---|---|---|---|
| `gibbs_spr` | **1.0000** | **−31.4 %** | 0 |
| `gibbs_spr+br_1to1` | 0.6314 | −26.2 % | 0 |
| `gibbs_spr+br_1to10` | 0.0082 | −6.8 % | 2.3e-21 |
| `gibbs_spr+br_1to30` | 0.0000 | −0.7 % | not detected |
| `weighted_spr` (before `36ac030`) | 0.0000 | −29.3 % | 0 |
| `spr` / `branch_lengths` / `tbr` / `spr_fixed_surrogate` | 0.0000 | ≤ 1.2 % | ≥ 0.093 |

Two things to read carefully:

* **The topology marginal is clean for every arm**, including `gibbs_spr`
  (χ² p = 0.63; TV 0.058 against an H0 baseline of 0.064). A harness that
  checked only topology frequencies would have reported no problem. The defect
  is entirely in the continuous part — exactly the concession `hastings-tree-moves.md`
  §5 made, which is why that concession was not a defence.
* **`br_1to30` being "not detected" is not a certificate.** Its residual bias
  (−0.7 %) is simply below this configuration's floor (9 %). Non-invariance is
  proven analytically and does not go away with dose; heavy branch-move mixing
  only dilutes it. Read that row as a dose-response measurement, not as an
  exemption.

## Output interpretation

`dev/red-team/heavy-tests/gibbs-spr-db-results/`:

* `verdict.txt` — headline `VERDICT:` and the `Commit:` that produced it
  (`-dirty` if tracked files were modified), then blocks in this order: reference
  generator self-check, controls, **gate validity**, Q1, Q2, **magnitude**,
  power ladder, `weighted_spr`, limitation, interpretation.
* `summary.rds` — config (including which commit path was driven), per-arm seeds
  and acceptance rates, the per-replicate statistic matrices, topology tables,
  the power ladder and every test result.

Read in this order: (1) the generator self-check and the control block — if
either is red, stop, the harness is broken; (2) `gate-on-correct-kernel` — if
that is red the gate cannot certify a fix; (3) the `n_tie` line of the
`gibbs_spr` row, which settles Q1 by itself; (4) the magnitude block; (5) the
composite rows against the power floor.

## What a failure would mean

* **`gibbs_spr` fails, controls and the corrected surrogate pass** — the gate is
  red: the kernel does not leave π invariant. A non-zero `n_tie` rate means a
  split is being committed without a drawn τ.
* **Composite arms fail** — branch-length moves do not compensate, and default
  runs (`gibbsSpr = TRUE`) sample something other than the posterior.
* **A control fails** — the harness is the first suspect: non-uniform topology
  generator (checked in-run), a mis-set β, or a state not rebuilt from an exact
  π draw. A genuine defect in `spr` or `beta_simplex` would be a much larger
  finding needing its own harness.
* **`spr_fixed_surrogate` fails** — the gate is unusable and must be repaired
  before it can certify any fix; this is why it is gated rather than merely
  reported.
* The other two evaluation paths are not driven here.
