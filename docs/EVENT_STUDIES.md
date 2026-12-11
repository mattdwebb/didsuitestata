# Event studies

`didsuite_event` provides one output schema for the genuine dynamic results of
CDH, corrective-weighted Stacked DiD, and LP-DiD. It does not turn an estimator's
scalar aggregate into an event study. Other families are explicitly unsupported
by this interface. Each estimator retains its own dynamic target and comparison
groups.

```stata
didsuite_event outcome age education, time(year) cluster(state) ///
    gvar(first_treat) estimator(cdh) window(0 3) citype(jackknife)
didsuite_plot, export(event_study.pdf) replace
```

Use `estimator(stacked) window(-2 3)` for the backend's corrective-weighted
coefficients, including normalized reference period -1. LP-DiD requires a genuine
panel and `ivar(unit)`, for example `estimator(lpdid) window(-2 3) ivar(person)
datamode(panel)`. CDH uses event time 0 for adoption and permits post-adoption
horizons only. A horizon is measured in periods; CDH can use equally spaced years
with gaps, whereas the current Stacked and LP-DiD implementations use their
documented integer-period conventions.

`citype(native)` is the default. It preserves native horizon standard errors and
reference distributions: normal for CDH and adjusted reweighted LP-DiD; Student t
for Stacked and other supported LP-DiD specifications. `citype(jackknife)` uses
all input-cluster deletion estimates at each horizon, mean-deletion centering,
and Student t(G-1). Missing deletion estimates invalidate that horizon's
jackknife interval, not the full-sample estimate or other identified horizons.
Support and weights are recomputed after each deletion. A zero estimated
variance is reported as unavailable inference. Intervals are pointwise.

`e(event_study)` contains:

| Column | Meaning |
|---|---|
| `event_time` | Relative adoption period |
| `estimate` | Genuine backend horizon coefficient |
| `native_se`, `native_df` | Native SE and t degrees of freedom; missing df means normal |
| `native_ll`, `native_ul` | Native interval endpoints |
| `jackknife_se`, `jackknife_df` | Complete deletion SE and G-1 reference |
| `jackknife_ll`, `jackknife_ul` | Jackknife interval endpoints |
| `n_treated_clusters` | Distinct contributing treated clusters at this horizon |
| `status` | 0 PASS; 1 estimation failed; 2 inference unavailable; 3 reference period |

`e(event_deletions)` retains G-by-horizon deletion estimates when requested.
`e(ci_method)`, `e(level)`, and `e(estimator)` identify the selected display.
`saving(file)` and `csv(file)` export this schema with readable labels.

Contributing counts use the actual supported comparisons, not all treated
clusters in the input. CDH requires an eligible comparison at the endpoint;
Stacked counts its retained window-supported cohorts; LP-DiD follows the native
horizon response, lagged covariates, and clean-control rule. The LP-DiD reference
period is fixed zero and has no estimated contributor count. The plot marks
normalized references and displays counts above interval endpoints. Unavailable
intervals are omitted, and unsupported effects remain gaps.

Regressions in `tests/event_study.do` compare native matrices directly, verify
every CDH physical deletion, check horizon-specific loss of support, verify
contributor-count changes and interval distributions, and execute plotting and
CSV/DTA export. Backend numerical fidelity to the official estimators is covered
by the separate pinned upstream fixtures.
