# Provenance — read before reusing anything in this directory

Audited 2026-09-18 against the open correctness issues on `agent-issues/MkPrime`.
Amended 2026-09-19: EG-003's headline correlation was wrong because of a pairing
error. Whether issue #19 affects the `u` marginal is unconfirmed.

## EG-003's ρ ≈ −0.1 was an artefact of the analysis, not of the sampler (#54)

`run_one.R` builds its character matrix from `sort(list.files(…, "^chr[0-9]+\.nex$"))`,
which is **lexical** — `chr1, chr10, chr11, …, chr2` — so `kPrime_i` is the i-th
lexically sorted file. `ground_truth.csv` is in **numeric** order.
`analysis/eg001_upost_compare.R` paired the two positionally, so every published
per-character statistic compared one character's posterior against a different
character's truth.

The falsifier needs no modelling assumption: `k' ≥ kObs` holds by construction,
so `u_post < 0` is impossible for a correctly aligned pair.

| | published pairing | corrected pairing |
|---|---|---|
| geo: `u_post < 0` | **248** / 1300 char-tasks | **0** |
| EG: `u_post < 0` | **115** / 1300 | **0** |
| geo Spearman | −0.119 | **+0.308** |
| EG Spearman | −0.111 | **+0.310** |
| geo mean `u_post` | 0.136 | 0.136 (exactly invariant) |
| EG mean `u_post` | 1.313 | 1.313 (exactly invariant) |
| geo P(`u_post` < 0.5) | 0.812 | 0.995 |
| EG P(`u_post` < 0.5) | 0.216 | 0.122 |

**Survives:** "`u_post` is prior-dominated" *for the geometric arm, as a
statement about location* — geo shrinks `u` to ≈ 0.14 against a `u_true` mean
of 1.246. EG is well calibrated in location.

**False:** "`u_post` does not track `u_true`". Both arms track at ρ ≈ +0.31.
The published figure was a permutation null by construction: the analysis could
not have detected tracking had there been any.

The means are *exactly* invariant because the error permutes a multiset. That
is the internal check on the correction. Only the mean and bias of `u_post` are
invariant: the median, P(`u_post` < 0.5) and the rest of its distribution are
computed per character and change. **This is a re-analysis, not a
re-run** — the stored samples are fine, because the sampler does not care what
order the characters are in.

The corrected column comes from
`../2026-09-18-gspr-eg003-sensitivity/01-character-order-audit.R`, which assumes
lexical order for summaries lacking `char_idx`. `analysis/eg001_upost_compare.R`
joins on `char_idx` and refuses such summaries (#286), which includes every
summary recorded for this campaign.

**Not regenerable from this repository.** That script, and
`../2026-09-18-gspr-eg003-sensitivity/01-character-order-audit.R`, need inputs
that are not committed:

- `summary/` (gitignored; on the maintainer's machine);
- `mkprime/report-data/mkp-eg-260/post_means.rds` (sibling `mkprime` directory);
- the ground-truth trees and characters in `mkprime/tree-inference/`.

## Produced by a sampler that was not π-invariant (issue #19)

Driver: `data-raw/hamilton/run_one.R`. It calls `MkPrimeMCMC()` (line 164) with **no
`fixTopology`** and **no `gibbsSpr` override**, so every run in `summary/` was made under
free topology with `gibbsSpr = TRUE` — the exact configuration issue #19 covers.

`gibbs_spr` committed a deterministic `0.5 * lReg` edge split with no Metropolis–Hastings
step. Under the flat Dirichlet branch prior the set of trees with two exactly-equal
incident edges is π-null, and every accepted move landed in it, so the chain did not target
the posterior. The fix is PR #30.

**What that distorts:** adjacent edge-length fractions at regraft sites, pulled toward
equality; and the **topology posterior**, because candidates were scored at the τ = ½ point
value while the current state was scored at its adapted lengths — under-weighting
topologies whose best attachment fraction is far from mid-edge. `tree_length` is affected
only at second order (the sum is preserved). Magnitude unquantified.

## NOT affected by issues #25 / #26

Checked, not assumed: the `mkp_eg` streamed logs carry no `rate_neo` column, so these
datasets contain **no neomorphic characters**. `compute_partition_scales` therefore returns
`(1, 1)` and the missing transformational scale factor is identically zero here. The `mk`
arms additionally pin `k` through `knownStates`, so the case-25 Gibbs k′ sweep — the second
symptom of #25 — never runs for them either.

## Whether #19 affects the `u` marginal is unconfirmed

Do not cite EG-003 as settled with respect to #19.

`dev/pilots/2026-09-18-gspr-eg003-sensitivity/` runs a matched `gibbsSpr` TRUE/FALSE grid —
8 datasets × 3 seeds × 2 arms, 200k iterations — and finds **Δ mean `u_post` ≤ 0.011** and
**Δρ ≤ 0.022** between arms at 95% confidence. This does not test #19: the commit that added
the grid (`9c6a58fe`) says both arms ran a post-fix kernel, so they should agree whatever
the defect did, yet that commit's own `src/mcmc.cpp` still has the defective splits. Which
binary ran cannot be confirmed (#553).

The sensitivity grid drew its start trees unseeded and did not record them, so
its arms are not paired on start tree (extra noise, not bias), and its cells
carry no build commit.

The other support is indirect: `04-conditional-u-sensitivity.R` there perturbs branch
fractions and topology on 4 trees, with random branch fractions and fixed `p` and
`rate_log_sd`. Its output is not committed.

The **topology** posteriors — `cid_mk`, `cid_mkp`, `cid_mkp_eg` and `thinned_trees` — were
not compared between arms, and are where #19 does its damage. Treat those, and everything
else here, as contaminated. The character-ordering artefact above is independent of the
sampler.

## One further reason these numbers are not current

The `u_post` values predate the Model A (`priorVariant = "unconditional"`) flip in `2b3c054`
/ `5f12d9c`. Anyone wanting values from current code needs a re-run for **that** reason,
independently of everything above.
