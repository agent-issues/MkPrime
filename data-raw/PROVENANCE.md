# Provenance of the `step*.rds` analyses

None of these can be regenerated from this repository alone.

| Script | Output | Input not committed |
|---|---|---|
| `step1_hamilton_logp_decomp.R` | `step1_hamilton_summary.rds` | `inst/hamilton/mkp-study-17140607-17141180/`, fetched from Hamilton by `inst/hamilton/mkp-study-retrieve.R` |
| `step6b_replicate_check.R` | `step6b-replicate-summary.rds` | `tree-inference/` in the `mkprime` directory |
| `step7_prior_vs_data.R` | `step7-prior-vs-data.rds` | the same |

The step1 and step6b outputs were committed on 2026-05-27 (`f9ea652`). They
predate the `gibbs_spr` fix (issue #19, merged 2026-09-19 in PR #30) and the
Model A k′ prior default (`2b3c054`, `5f12d9c`, 2026-06-04), so they
describe neither the current sampler nor the current prior. The step7 output
was committed with them and predates the script's present parsing of
`{01}` and `(0,1)` states.
