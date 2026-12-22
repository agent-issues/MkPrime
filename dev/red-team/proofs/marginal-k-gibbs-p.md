# Marginal-k Mk′ — data-augmentation Gibbs-p update (Metropolis-within-Gibbs)

> **Lane.** Red-team derivation for the `marginal-k` feature on branch
> `feat/marginal-k` at `C:\Users\pjjg18\GitHub\worktrees\mkp\marginal-k`.
>
> **Problem.** Under `likelihoodMode="marginal_k"` the latent state counts
> $k'_i$ are integrated out, so the chain holds no $u_i = k'_i - k_{\mathrm{obs},i}$
> to feed the conjugate Beta full-conditional that `sampled_k` (case 9) used.
> `p` therefore moves **only** via the random-walk `mh_logit_p` (case 30), and
> mixes poorly (measured p-ESS 45–256 at 80–200k vs `sampled_k`'s ~1250). This
> note derives a **data-augmentation Metropolis-within-Gibbs** `p`-update that
> recovers near-Gibbs mixing for `marginal_k` **without changing the target**.
>
> **Citation style.** Code is cited by function name plus a distinctive comment
> or identifier, never by line number, so that re-checking a claim is a grep.
> A proof whose references no longer resolve cannot be re-checked as written,
> and an unre-checkable proof keeps its conclusion long after the code has
> moved: `hastings-tree-moves.md` §5 went on clearing `gibbs_spr` as sound
> after it had stopped being π-invariant (#19).
>
> **Deliverable.** The exact augmented target, the imputation distribution, the
> proposal, the closed-form Metropolis accept ratio (Model A and Model B), the
> reduction to the `sampled_k` conjugate Gibbs in the untruncated limit, an
> invariance / detailed-balance argument, the numerical guards, and the code
> sites. **No patch in this note** — it is the pre-implementation correctness
> artefact; implementation follows once math-prover-checked.

---

## 0. TL;DR for the implementer

> **Revised for #511.** Only the unconditional model (Model A below) survives in
> the code; the conditional variant (Model B) was retired, and the passages that
> still mention it are history. The accept ratio now carries the joint
> ascertainment term $A(p)$ (§1), which the first version of this note omitted,
> and the move refills a cold cache instead of skipping (§4, §6.1).

A single `p`-update sweep. It reads the per-(char,k′) cache (`charLLCacheReady`,
support `nEff_i = charLLNCand[i]`, raw LL in `charLLCache[i,·]`), first
refilling it cold at the current $p$ if a preceding move left it cold (§6.1):

1. **Impute** $u_i$ for each transformational character $i$ independently:
   $$u_i \sim \mathrm{Categorical}\big(\{0,\dots,n\mathrm{Eff}_i-1\}\big),\qquad
     P(u_i = u)\ \propto\ \exp\!\big(\underbrace{\mathrm{charLLCache}[i,u] + \log p + u\log(1-p)}_{=\ \mathrm{charLogW}[i,u]}\big).$$
   (The factor $(1-p)^{k_{\mathrm{obs},i}-2}$, the normaliser $Z(p)$ and the
   joint ascertainment term $A(p)$ are constant in $u$, so they cancel out of
   the categorical.) Accumulate $S \equiv \sum_i u_i$ and $n \equiv |\text{trans}|$.

2. **Propose** $p^\star$ from the **untruncated** conjugate Beta (independence
   proposal):
   $$p^\star \sim \mathrm{Beta}\big(a+n,\ b + S + c_A\big),\qquad
     c_A = \textstyle\sum_i (k_{\mathrm{obs},i}-2),$$
   with $a=\texttt{kprimeHyperA}$, $b=\texttt{kprimeHyperB}$.

3. **Accept** with probability $\min(1,e^{\log\alpha})$,
   $$\boxed{\ \log\alpha\ =\ n\big[\log Z(p)-\log Z(p^\star)\big]\;+\;A(p)-A(p^\star)\ }$$
   with $Z(p) = 1-(1-p)^{K-1}$, $K=\texttt{kprimeTruncK}$ (default 200), and
   $A(p)$ the joint ascertainment term of §1 (`joint_asc_shift` from the
   state's hyperparameters to $p^\star$ returns $A(p)-A(p^\star)$). On accept
   set `state->p = p*` and recompute `logLik` (cold, §6.6) and `logPrior`; on
   reject leave all three. Because the early-terminated support $S_i$ depends
   on $p$, $\alpha$ also carries the indicator
   $\prod_i\mathbf 1\{u_i<|S_i(p^\star)|\}$ (§6.7, #372).

**Why it is fast.** For the default $K=200$ and any non-tiny $p$, $(1-p)^{K-1}$
underflows to $0$, so $Z\approx 1$ and the move is a Gibbs draw corrected only
by the joint ascertainment term. The truncation correction bites only in the
deep small-$p$ tail ($p\lesssim 1/K$), where the truncation actually distorts
the geometric.

**Keep `mh_logit_p` in the move set.** The new move is added, not substituted;
`mh_logit_p` guarantees irreducibility across the whole $(0,1)$ range (incl. the
small-$p$ tail where this independence proposal can stall), and the Gibbs-p just
accelerates the bulk.

---

## 1. The marginal-k target as a function of `p`

Hold the tree $T$, branch lengths, and the other scalars $\theta=(\text{rateLoss},
\text{rateLogSd},\text{rateNeo},\dots)$ fixed. The shipped marginal evaluator
`cpp_log_likelihood_marginal` (`src/mcmc.cpp`, the warm branch opened by
`// Cache fast-path: if the charLL cache is valid, skip the helper call`) computes,
per transformational character $i$,
$$\log m_i(p) \;=\; \operatorname*{logSumExp}_{u\in S_i}\big(\mathrm{charLLCache}[i,u] + \log p + u\log(1-p)\big)\;+\;\Delta_i(p)\;-\;\log Z(p),$$
with support $S_i=\{0,\dots,n\mathrm{Eff}_i-1\}$ (the early-termination
support at the current $p$, which `marginal_support_at_p` replays on the cached
raw LLs; §6.7), raw per-(char,$k'$) log-likelihood $\mathrm{charLLCache}[i,u]
=\log L_i(u)$, the shift $\Delta_i(p)=(k_{\mathrm{obs},i}-2)\log(1-p)$ (the two
`charLL = mx + std::log(s) + (kObs_ti - 2) * log1mP - logZA` lines in
`cpp_log_likelihood_marginal`, one per cache path), and the truncation
normaliser $Z(p) = 1-(1-p)^{K-1}$.

The per-character marginals carry no ascertainment correction. Instead each
transformational partition $P$ subtracts, once, its joint ascertainment term
$A_P(p)$ (`trans_joint_asc_log`, `joint_asc.h`; the evaluator's
`return totalLL - jointAsc();`), which depends on $p$ through the $k'$ prior
over $[2,K]$ (`kprime_log_prior_table`) and on no character's $u$. Write
$A(p)=\sum_P A_P(p)$; it is zero under `coding = "none"`.

`compute_log_prior` under `marginalK` adds **only** the bare Beta prior on $p$
(`cpp_log_prior`, outside the `if (!data.marginalK)` gate that drops every
$k'$-prior and $Z$ term); all $k'$ / truncation mass lives in the likelihood.
Hence the `p`-conditional target is
$$\pi(p\mid\theta,T,\text{data}) \;\propto\; \mathrm{Beta}(p;a,b)\,e^{-A(p)}\prod_{i\in\text{trans}} m_i(p),\qquad
m_i(p)=\frac{g_i(p)\sum_{u\in S_i} L_i(u)\,p(1-p)^{u}}{Z(p)},$$
where $g_i(p)=(1-p)^{k_{\mathrm{obs},i}-2}$, i.e. $\Delta_i = \log g_i$.

**Note on exactness.** $Z(p)$ is the analytic full-$K$-truncation normaliser,
whereas the numerator sums only over the cached/early-terminated support
$S_i$, which can be a strict subset of $\{0,\dots,K-k_{\mathrm{obs},i}\}$.
This mismatch is **the evaluator's own definition of $m_i(p)$** — the derivation
below leaves *that* $m_i(p)$ invariant exactly, whatever $S_i$ and $Z$ are, so
the Gibbs-p targets precisely the posterior the rest of the marginal sampler
already targets (and hence, by the RB identity in
`marginal-k-sampled-rb-consistency.md`, the `sampled_k` posterior up to the same
controlled early-termination approximation that is already shared between modes).

---

## 2. Data augmentation

Introduce one latent $u_i\in S_i$ per transformational character with augmented
joint (as a function of $p$ and $\{u_i\}$, other params fixed)
$$\pi_{\mathrm{aug}}(p,\{u_i\}) \;\propto\; \mathrm{Beta}(p;a,b)\,e^{-A(p)}\prod_{i\in\text{trans}}\frac{g_i(p)\,L_i(u_i)\,p(1-p)^{u_i}}{Z(p)}.$$

**Marginalisation identity.** $Z(p)$, $g_i(p)$ and $A(p)$ do not depend on
$u_i$, so
$$\sum_{\{u_i\}} \pi_{\mathrm{aug}}(p,\{u_i\}) = \mathrm{Beta}(p;a,b)\,e^{-A(p)}\prod_i \frac{g_i(p)\sum_{u\in S_i}L_i(u)p(1-p)^u}{Z(p)} = \pi(p),$$
**exactly**, for any $S_i$, $Z$ and $A$. So a sampler that leaves
$\pi_{\mathrm{aug}}$ invariant leaves the $p$-marginal $\pi(p)$ invariant.

---

## 3. The two Gibbs sub-steps

### 3.1 Impute $u_i \mid p,\theta,T,\text{data}$ (exact conditional)
From $\pi_{\mathrm{aug}}$, the $u_i$ are conditionally independent with
$$P(u_i=u\mid p,\dots) = \frac{L_i(u)\,p(1-p)^u}{\sum_{u'\in S_i}L_i(u')\,p(1-p)^{u'}},\quad u\in S_i,$$
since $g_i(p)\,e^{-A(p)}/Z(p)$ cancels between numerator and the normalising
sum. In log
weights this is $\mathrm{charLLCache}[i,u] + \log p + u\log(1-p) = \mathrm{charLogW}[i,u]$,
the **exact** quantity the evaluator already forms in its per-char logSumExp
(`cpp_log_likelihood_marginal`, `// Per-char logSumExp on charLogW directly ==
marginal LL for char ti`). A standard Gumbel-max / inverse-CDF categorical draw
from these weights is an exact conditional sample. $\Rightarrow$ leaves
$\pi_{\mathrm{aug}}$ invariant.

### 3.2 Draw $p \mid \{u_i\},\theta,T,\text{data}$ (Metropolis-within-Gibbs)
Collect the $p$-dependence of $\pi_{\mathrm{aug}}$ at fixed $\{u_i\}$:
$$\pi(p\mid\{u_i\}) \;\propto\; \underbrace{p^{a-1}(1-p)^{b-1}}_{\text{Beta prior}}\;\cdot\; \prod_i \Big[p\,(1-p)^{u_i}\,g_i(p)\Big]\;\cdot\;Z(p)^{-n}\,e^{-A(p)}.$$
Using $\prod_i p = p^{n}$, $\prod_i(1-p)^{u_i}=(1-p)^{S}$, and $\prod_i g_i(p)=
(1-p)^{c_A}$ with $c_A=\sum_i(k_{\mathrm{obs},i}-2)$,
$$\pi(p\mid\{u_i\}) \;\propto\; p^{\,a+n-1}(1-p)^{\,b+S+c_A-1}\cdot Z(p)^{-n}\,e^{-A(p)}.$$

Let the **independence proposal** be the conjugate density that drops the last
two factors,
$$q(p^\star) = \mathrm{Beta}\big(p^\star;\,a+n,\ b+S+c_A\big)\ \propto\ (p^\star)^{a+n-1}(1-p^\star)^{b+S+c_A-1}.$$
Because $q$ is exactly the Beta-kernel factor of $\pi(\cdot\mid\{u_i\})$, the
Metropolis–Hastings ratio for an independence proposal,
$$\alpha = \min\!\Big(1,\ \frac{\pi(p^\star\mid u)\,q(p)}{\pi(p\mid u)\,q(p^\star)}\Big),$$
has its entire Beta-kernel cancel — up to the proposal normaliser
$B(a+n,b+S+c_A)$, which is **identical** in $q(p)$ and $q(p^\star)$ because
$S$ and $c_A$ are fixed during the $p$-step (the imputation precedes the draw),
and up to the unknown $\pi(\cdot\mid u)$ normaliser; both cancel in the product:
$$\frac{\pi(p^\star\mid u)}{q(p^\star)} \propto Z(p^\star)^{-n}e^{-A(p^\star)},\qquad
\frac{q(p)}{\pi(p\mid u)} \propto Z(p)^{n}e^{A(p)},$$
$$\boxed{\ \log\alpha = n\big[\log Z(p) - \log Z(p^\star)\big] + A(p) - A(p^\star).\ }$$
(The proportionality constants in the two factors are reciprocals of one another
and cancel, so the boxed result is **exact**, not merely proportional.)
This is a valid MH step targeting $\pi(p\mid\{u_i\})$ $\Rightarrow$ leaves
$\pi_{\mathrm{aug}}$ invariant.
(This treats the candidate set as fixed. With the early-terminated support of
§6.7, $S_i$ moves with $p$ and $\alpha$ gains the indicator
$\prod_i\mathbf 1\{u_i<|S_i(p^\star)|\}$.)

### 3.3 Closed forms
* $n\log Z(p) = n\,\log\!\big(1-(1-p)^{K-1}\big)$: case 35 computes it as
  `(double)nTrans * mkp::log1m_exp((K - 1) * log1mP)`, and the marginal
  evaluator subtracts `logZA = mkp::log1m_exp((K - 1) * log1mP)` once per
  character.
* $A(p)-A(p^\star)$ is the `joint_asc_shift` term of `logAlpha` in case 35,
  which sums `trans_joint_asc_log` over the transformational partitions at
  each of the two hyperparameter sets: the same term the evaluator subtracts.

So the Gibbs-p uses the same arithmetic as the target it samples.

---

## 4. Composite move and invariance

One Gibbs-p sweep = (3.1) then (3.2). Each sub-step leaves $\pi_{\mathrm{aug}}$
invariant; their composition therefore leaves $\pi_{\mathrm{aug}}$ invariant, and
by §2 the $p$-marginal $\pi(p)$ is preserved. Detailed balance is not required of
the composite (Gibbs sweeps need only invariance of each kernel); sub-step (3.1)
is an exact conditional draw and (3.2) is a $\pi(\cdot\mid u)$-reversible MH
kernel. Irreducibility/aperiodicity of the **whole** sampler is supplied by the
retained `mh_logit_p` move and the rest of the move set; the Gibbs-p need not be
irreducible on its own.

**Whether the move fires must not depend on the state.** The scheduler draws
this move with a fixed probability. If the move then runs only when some
auxiliary flag $r$ is set, the chain is a chain on $(x, r)$. Its stationary law
puts mass $\pi(x)\,a(x)$ on $r = 1$, where $a(x)$ is the probability that the
flag is set at $x$, and the move preserves that only if
$(\pi a)K_{35} = \pi a$, which fails unless $a$ is constant in $p$. The first
implementation ran only on a warm cache. Every other move clears the cache on
entry; an accepted MH move refills it, while a rejection, a refusal, a
self-accepting multi-configuration move or a slice move leaves it cold. So
whether the move fired depended on the preceding move's acceptance, which
depends on $p$, and beside `scale_p` the move biased the posterior sd of $p$
by up to 17% (#511). The move therefore refills a cold cache at the current
$p$ (§6.1). The refusals that remain depend only on the data and the chain:
the geometric arm, $\beta = 1$ and $n > 0$. Beyond those, it returns early on
a degenerate target, where a character has empty support or no finite
candidate, and on `pass == 1`: when, after a refill at the current $p$,
`marginal_support_at_p` still finds a character's stored candidates short.
That return does depend on the state, but it needs the replay to disagree with
the sweep's cutoff at the same $p$, which only rounding at the boundary could
cause (the cache stores `(ll + lp) - lp`, not `ll`); no case of it is known.

---

## 5. Reduction to the `sampled_k` conjugate Gibbs (untruncated limit)

As $K\to\infty$ (or, numerically, whenever $(1-p)^{K-1}$ and $(1-p^\star)^{K-1}$
underflow), $Z(p),Z(p^\star)\to 1$, so $\log\alpha\to A(p)-A(p^\star)$. Under
`coding = "none"`, $A\equiv 0$ and the move accepts the Beta draw with
probability 1:
$$p \sim \mathrm{Beta}(a+n,\ b+S+c_A).$$
The $c_A$ term follows from the $(1-p)^{k_{\mathrm{obs},i}-2}$ factor the
marginal evaluator carries. (Numerically confirmed: dropping $c_A$ from the
proposal while keeping the boxed accept ratio biases $E[p]$ by 0.35 —
`gibbs-p-identity-check.R`.) The old `sampled_k` conjugate draw (case 9) omitted
$c_A$; case 9 is now refused on every arm.

This is the unit-test oracle: with `coding = "none"` and `kprimeTruncK` large
enough that the truncation underflows, repeated Gibbs-p draws at fixed imputed
$u$ must match `rbeta(a+n, b+S+c_A)` in distribution.

---

## 6. Numerical guards (implementation must include)

1. **Cache precondition.** Impute only from a cache filled against the
   committed tree and rates. If a preceding move left it cold, refill it cold
   at the current $p$ (`compute_full_loglik`) and go on. Returning `false`
   instead would make the firing depend on the state (§4, #511). Do **not**
   impute from a stale cache.
2. **Empty support.** If any `nEff_i = charLLNCand[i] <= 0` (i.e. $k_{\mathrm{obs},i}>K$,
   $-\infty$ character) the target is already degenerate — return `false`.
3. **Proposal in the open interval.** Both proposal shapes exceed 1
   ($a+n>1$ for $n\ge1$ and any $a>0$; $b+S+c_A>1$), so $\mathrm{Beta}$ has no
   boundary atom and the chain never *occupies* $0$/$1$; still, `R::rbeta` can
   round to exactly $0$/$1$ for extreme shapes, so if `p* <= 0 || p* >= 1`
   return `false` (rejecting only the boundary *proposal*, never the reverse).
4. **$\log\alpha$ finiteness.** In the deep tail $Z\to0$, $\log Z\to-\infty$;
   $\log\alpha$ may be $-\infty-(-\infty)$. Guard: if either $n\log Z(p)$ or
   $n\log Z(p^\star)$ is non-finite, return `false` (reject); `mh_logit_p`
   covers that region. A joint shift that is infinite at both points comes
   back as $-\infty$ (`joint_asc_shift`), which rejects.
5. **logSumExp imputation.** Use the max-shift trick on `charLogW[i,·]` over
   $u\in S_i$ when forming the categorical, mirroring the evaluator, to avoid
   over/underflow; sample by inverse-CDF on the exponentiated shifted weights.
6. **State updates — FORCE COLD on accept (not the warm fast-path).** On accept:
   `state->p=p*`; **`state->charLLCacheReady=false`** then
   `state->logLik = compute_full_loglik` (which now takes the COLD path: re-prune
   the raw LLs and re-run the M-164 early-termination at $p^\star$);
   `state->logPrior = compute_log_prior`. On reject: leave `p`, `logLik` and
   `logPrior` untouched (the cache keeps any entry refill, made against the
   committed state). The new move id IS added to the entry/
   reject carve-outs (the two `moveType != 30 && moveType != 35` guards in
   `do_move_impl`, one on entry and one on the reject path) so
   that on *entry* a warm cache, filled at the current $p$ by the preceding
   move, is reused for the imputation — but on *accept* the move deliberately
   refills it cold. **Why cold and not warm** (see §6.7): the cached candidate *support*
   is $p$-dependent, so the warm fast-path silently undercounts after a large
   downward $p$-jump.

---

## 6.7. The p-dependent cached support (why accept forces a cold refill)

The persisted cache stores, per character, the **raw** per-$(char,k')$
log-likelihoods $L_i(u)$ (p-independent) over a candidate set
$S_i=\{0,\dots,n\mathrm{Eff}_i-1\}$ whose *size* $n\mathrm{Eff}_i$ is set by the
M-164 prior-ceiling early-termination (the `M-164` pre-filter in the per-$k'$
pruning loop, cutoff $\log = -25$) **at the $p$ in force when the cache was filled**. The geometric
weight $p(1-p)^u$ has a heavier upper tail at smaller $p$, so candidates that are
negligible (dropped) at a fill-$p$ can carry real mass at a much smaller $p$.

Consequence: the warm fast-path (`// Cache fast-path: if the charLL cache is valid`)
re-weights only the *stored*
candidates. After a **large downward $p$-jump** it cannot recover the now-relevant
high-$u$ tail it never stored, and **undercounts** the marginal (empirically
$\sim10^{-6}$ nat on the 8-tip fixture; unbounded in principle for an extreme
jump). `mh_logit_p` (case 30) never hits this because its random-walk steps keep
$p^\star\approx p$, so $S_i(p^\star)\approx S_i(p)$ and warm $\approx$ cold to
$10^{-11}$. This Gibbs move makes **independence** jumps and routinely lands far
from $p$, so it MUST refill cold at $p^\star$ (re-deriving $S_i(p^\star)$).

What this means for invariance:

* The **imputation** (§3.1) always reads the cache at the *current* $p$ (the
  preceding move, this move's cold refill on entry (§6.1) or its cold refill
  on an earlier accept leaves the cache filled at the current $p$), so $S_i$ is the early-termination-appropriate
  support for $p$ and the imputed $u_i$ capture all mass down to $e^{-25}$.
* Because the support moves with $p$, the augmented target the move samples is
  $\pi(p,u)\propto\pi_{\mathrm{aug}}(p,u)\cdot\prod_i\mathbf 1\{u_i<|S_i(p)|\}$,
  and the exact accept ratio for the conjugate proposal is the ratio of §3.2 **times** $\prod_i\mathbf 1\{u_i<|S_i(p^\star)|\}$. The
  $Z$-ratio alone is not exact: it can accept into a state of zero augmented
  density (#372; the violation rate is $\lesssim10^{-10}$ per move, of the
  order of the $e^{-25}$ truncation itself). The code applies the indicator:
  on a would-be accept it replays `marginal_support_at_p` at $p^\star$ on the
  raw (p-independent) cached LLs and rejects if some $u_i\ge|S_i(p^\star)|$;
  a return of $-1$ means $S_i(p^\star)$ extends past the evaluated candidates,
  which contain $u_i$, so the indicator holds.
* The move therefore leaves invariant $\pi_{S(p)}$, the target whose support at
  each $p$ is that $p$'s early-termination support. This differs from the ideal full-support
  $\pi_{\mathrm{full}}$ only by the early-termination tail ($\le e^{-25}$ per
  dropped candidate at the appropriate $p$; the $\sim10^{-6}$ figure above is the
  *warm-cache* artefact, which the cold refill removes from the committed state).
  This residual is **the same controlled early-termination approximation the
  entire marginal_k sampler already lives with** (every move's MH ratio compares
  a committed LL against a later cold eval), and is explicitly out of scope here
  per `marginal-k-truncation-normaliser.md`. An *exact* variant would store the
  full $p$-independent candidate set (no early termination) in the marginal
  cache; deferred as an efficiency/exactness lever, not a correctness blocker.

Verified: `tests/testthat/test-marginal-k-free-topology.R` asserts
committed $==$ cold and warm $==$ cold to $10^{-8}$ after every case-35 fire
and that the case-35 chain's $E[p]$ matches the
grid-tabulated analytic $\pi(p\mid\theta,\text{tree})$ to $0.02$.

---

## 7. Scope and what is *not* claimed

* **Plain geometric arm only.** Like the marginal evaluator (v1), this is for
  the geometric prior; `logseries` / `beta_geometric` / `empirical_geometric`
  carry no scalar conjugate `p` and must not schedule the move.
* **Neomorphic characters** carry $k=k_{\mathrm{obs}}$, no `p` dependence, and do
  not enter $n$, $S$, or $c_A$ (sum is over `transIdxGlobal` only) — matching
  the prior.
* **Not a new target.** The move changes mixing, not the stationary
  distribution. The pre-registered acceptance gates are: (i) untruncated-limit
  reduction to `rbeta(a+n,b+S+c_A)` under `coding = "none"`;
  (ii) RB/posterior consistency on `p` between `marginal_k`+Gibbs-p and
  `sampled_k` (the overlap harness, now expected to show the p-ESS jump);
  (iii) full testthat green incl. a free-topology coherence guard that the move
  leaves `logLik`/cache coherent.
* **`sampled_k` is out of scope here** but the same MwG (with $u_i$ read from
  `state->kPrime` instead of imputed) would correctly re-enable a fast `p`-move
  there too (replacing the truncation-disabled case 9). Deferred.

---

## 8. Code sites

Written against the pre-patch tree, as a plan for the implementation that
became case 35 (`gibbs_p_marginal`, opt-in via `gibbsPMarginal`). Kept for the
reasoning, not as a description of the shipped code.

* New move impl + dispatch case in `src/mcmc.cpp` next to the case-30
  `mh_logit_p` block; reuse the cache fast-path arithmetic for the per-char
  weights and the `logZA` / `logZB` forms.
* Add the new move id to the $p$-only carve-outs: the entry invalidation and the
  post-move cache note, both keyed on `moveType != 30`.
* Schedule the move in `R/RunMkPrime.R` `.BuildMoves` (geometric arm,
  `marginalK` only), alongside — not replacing — `mh_logit_p`.
* Oracle/unit test: `tests/testthat/` — untruncated-limit Beta match + a
  free-topology coherence assertion; extend the overlap harness verdict.
