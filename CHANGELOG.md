# Changelog

## Unreleased

- Reuse exact LP-DiD and RCS stacked primitives, complete UN-DID/DID-INT/CSDID deletion batches, and coefficient-only CSDID evaluation.
- Add optional deterministic Windows RI workers with progress, atomic checkpoints, strict identity checks, and explicit restart.
- Preserve every deletion and assignment failure and recompute treatment-dependent support and weights.


## Unreleased

- Prepare CDH state-year moments once per inference call, preserving the original
  sample and recomputing assignment-specific adjustment, support, and weights.
- Share coefficient and native-studentized RI evaluations; retain coefficient
  results when only native inference fails.
- Use complete exact backend deletion batches for TWFE, did2s, BJS, and FLEX,
  with transparent fallback and unchanged all-cluster diagnostics.
- Skip analytic variance calculations in CDH point-only evaluations. Add scalar,
  event, weighted, surviving-cohort, failure, and assignment-statistic regressions.
  See [performance scope](PERFORMANCE.md).

## 0.2.0 — 11 December 2026

### Numerical change: DID-INT common adoption

When all treated clusters adopt in the same period, DID-INT now uses Eric
Jamieson's development 0.12.0 definition: a state-year regression over all
available periods, weighted by observation counts, with state and year fixed
effects and absorbing treatment. The previous definition compared supported
post-treatment outcomes with the last pre-treatment period. Consequently,
common-adoption estimates and standard errors can change even with identical
data and options. Do not combine results from these definitions without stating
which one was used.

The pinned comparator is DiDInt.jl commit
`a90db9636e1e55d8f4f4a82d63259035e11015d2`; this is the development definition,
not the older published v0.11.0 definition. On the unadjusted synthetic common
fixture, ATT changes from -1.8473486749 to -1.9609142968, with new jackknife SE
0.6493608321. These numbers illustrate the definition change, not a correction
to an empirical finding.

With integrated covariates, treatment-dependent evaluation points are recomputed
for each assignment and deletion. Staggered adoption retains its supported
ATT(s,t) aggregation. Its internal jackknife retains that parent rule if a cohort
disappears, reweighting surviving estimable terms. A fresh single-cohort call
instead selects the common-adoption regression. Every required deletion must be
estimable; unavailable deletions are never omitted.

### CDH and suite integration

- Add the built-in binary absorbing-treatment CDH dynamic estimator, including
  native analytic inference, complete cluster jackknife, and shared-assignment
  coefficient and native-studentized RI. See `CDH.md` for exact scope.
- Accept `dch` as an alias for `cdh`, with canonical `cdh` output and explicit
  duplicate rejection. `estimators(all)` includes CDH once.
- Add a runnable school-policy CDH example and pinned independent regression
  fixtures. The supported CDH treatment paths are documented in `CDH.md`.
- Align suite ado, help, package manifest, catalog, and citation metadata at 0.2.0.

### Comparisons, tables, and diagnostics

- Add named `specs()` comparisons with model-specific covariates, options, and
  sample flags. Preserve the original single-specification interface.
- Generate deterministic unique RI alternatives with `seed()` and `reps()`, or
  accept a validated supplied matrix. Reuse draws for same-family models with
  identical declared samples; record separate streams and sample intersections.
- Add compact default output, `full`, confidence limits, model/variant/target
  metadata, and `didsuite_export` for escaped LaTeX and Markdown tables.
- Add `diagnostics` and `didsuite_diagnostics`, with separate method status
  codes, declared sample counts, cohort loss, and available deletion-support
  information. Preserve all required deletion estimates and surviving ATT
  aggregation; do not replace unavailable inference with invented values.

### Dynamic output and compatibility checks

- Add `didsuite_event` and `didsuite_plot` for genuine CDH, Stacked, and LP-DiD
  event results. The common schema records horizon estimates, native/jackknife
  pointwise intervals, actual treated contributors, and unavailable horizons.
- Add source-bound licensed-run evidence to the pinned upstream CI gate, a
  separate nonblocking latest-source monitor, and a runnable live official CDH
  numerical comparison. Document engines, scope, tolerances, and limitations.
  Hosted CI verifies the evidence; it does not execute licensed Stata.

## 0.1.0

Initial public GitHub suite interface and native estimator adapters. Historical
results must retain their original suite/backend commit records.
