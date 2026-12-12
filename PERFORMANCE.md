# Reusing calculations in clustered inference

The normal `didsuite` commands automatically reuse calculations in three places:

- CDH prepares weighted state-year outcome and covariate means, weight totals,
  and observation counts once per analysis specification. Every assignment and
  deletion still recalculates control eligibility, the covariate adjustment,
  supported horizons, aggregation weights, and analytic variance contributions.
  Original observations and sample diagnostics remain available. Event-study
  jackknife uses the same preparation. Calls requiring only a point estimate
  skip analytic variance calculations.
- Coefficient and native-studentized RI share an assignment evaluation when
  both are requested. A failed analytic standard error does not discard a valid
  coefficient estimate. The observed assignment is restored before returning.
- TWFE, did2s, BJS, and FLEX use their exact backend deletion batches when all
  cluster estimates are available. If a batch fails or is incomplete, the suite
  returns to individual deletion evaluations so failure diagnostics are retained.

No approximate deletion estimates are substituted. Every required cluster
deletion enters the mean-centered jackknife variance, with the existing
Student t reference degrees of freedom. Cohorts and weights may change after
deletion according to the estimator's supported aggregation rule. Missing
deletions are never silently omitted. UN-DID, DID-INT, and CSDID retain individual
evaluations: their batch vectors alone do not supply the suite's per-deletion
remaining-term counts. CSDID comparison-period weighting also has a separate
aggregation path. Stacked DiD and LP-DiD retain their existing deletion routes.
Batch speed measurements from a separate prototype are not implemented gains
for these routes.

Preparation belongs to one call and one analysis specification. It is not a
persistent cache. CDH uses the transparent path if preparation fails or if a
row subset is not a complete collection of cached clusters. Treatment-dependent
nuisance parameters and standard errors are never held fixed across assignments.
The supported designs, nonzero-null RI limitation, tie rule, and plus-one
p-values are unchanged.

`tests/prepared_inference.do` compares every deletion and assignment statistic
with transparent evaluations, including unequal individual weights, disappearing
cohorts, rank failure, zero native variance, and a transformed outcome. The
source-bound licensed test record includes this regression alongside the
established numerical references. Runtime depends on the dataset and requested
methods; fewer repeated observation-level operations do not imply equal gains
for every estimator.
