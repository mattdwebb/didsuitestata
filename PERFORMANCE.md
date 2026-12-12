# Reusing calculations in clustered inference

Normal suite commands reuse exact, call-owned primitives. Treatment assignments,
comparison groups, supported effects, nuisance models, and aggregation weights
are evaluated under the assignment or deletion being tested.

- CDH prepares weighted state-year means, weight totals, and observation counts.
  LP-DiD prepares panel outcome changes and covariate lags for the requested
  pooled scalar. Neither rebuilds these transformations for each draw.
- Repeated-cross-section stacked DiD prepares weighted cell QR factors and raw
  score cross-products, retaining within-cell covariate variation. Assignment-specific
  stacks and corrective weights are rebuilt; native corrections use original N.
  Panel stacked DiD retains the transparent path. Ill-conditioned or
  cancellation-prone compressed regressions also use the transparent path.
- UN-DID and DID-INT prepare comparison primitives or cell outcome models.
  DID-INT recomputes treated targets and common-adoption standardization under
  each assignment. Complete deletion batches retain failures, remaining term
  counts, and support-change flags based on exact term keys.
- CSDID coefficient-only calls skip influence-function variance work. Cohort
  weighting uses its complete exact-refit deletion batch with keyed support
  diagnostics; comparison-period weighting retains its separate path.
- TWFE, did2s, BJS, and FLEX retain their exact backend deletion batches.
- Coefficient and native-studentized RI share an assignment evaluation when both
  are requested. A failed native variance does not discard a valid coefficient.

Every required deletion enters the mean-centered jackknife variance, using
Student t with G−1 degrees of freedom. Surviving estimable aggregates remain
valid when support or weights change. An incomplete batch returns to individual
deletions to retain failure diagnostics. Missing deletions are never omitted.
Scalar-only paths skip unrequested event/horizon output and native variance work.
No approximate or linearized deletion estimates replace exact refits.

## Optional Windows RI jobs

Serial execution remains the default on every supported platform. On Windows:

```stata
didsuite y x, time(year) cluster(state) gvar(first_treated) ///
    estimators(csdid) inference(full) seed(12345) reps(999) ///
    riworkers(2) richeckpoint("my-ri-run") riprogress
```

Repeat the command with `riresume` to continue. The worker count may change.
The dataset, row order, assignments, options, requested statistics, source files,
and Stata executable must match. Source updates invalidate old checkpoints.
Keep the directory intact; it stores analysis data and needs the same access
restrictions as the original data. Each specification and estimator has its own
subdirectory.

Draw order is fixed before workers start. Chunks contain 25 preassigned draws.
Hidden workers use one computation thread each. Only processes created by this
invocation are stopped on cancellation or worker failure. Completed chunks are
atomically published and checked by SHA256 before restart and final reduction.
Full request contents are also compared exactly. Statistical failures are
retained as completed draws, never replaced by new assignments. Worker failures
stop the command and retain completed chunks for explicit restart. Corrupt
completed chunks are rejected rather than replaced.

`riworkers(1)` through `riworkers(8)` are accepted. More than one worker and
`riresume` require `richeckpoint()`. Workers require Windows, local licensed Stata,
and Windows PowerShell. The external original CSDID backend remains serial.
Default methods, zero-null RI boundaries, tie rules, and plus-one p-values are
unchanged. Parallel startup can cost more than it saves on small jobs.

Portable regressions compare complete deletion vectors and statistics with
transparent evaluations. The licensed source-bound suite record also checks
public worker execution, restart with a different worker count, and identity
mismatch. Additional retained development checks cover killed-worker restart,
payload corruption, all ten families, and normal-command timings. Hosted CI
verifies source-bound evidence; it does not execute licensed Stata.
