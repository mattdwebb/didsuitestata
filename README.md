# DiD Suite for Stata

**Compare difference-in-differences estimates and their uncertainty in one table.**

Suppose some schools adopt a policy earlier than others. You may want to see how
the estimated effect changes across TWFE, imputation, group-time comparisons,
and other DiD approaches. `didsuite` runs the supported native Stata commands,
organizes their results, and exports a comparison file. It also applies a common
delete-cluster jackknife without requiring you to write the deletion loop.

The suite does not make the estimators target the same weighted treatment effect.
Their treatment windows, comparison groups, and aggregation rules still matter.

## Install

Requires Stata 16 or later. No R or Python runtime is used for estimation.
The estimator packages are separate: installing this wrapper alone does not
install them. Install the wrapper and the three backends used below from GitHub:

```stata
net install didsuite, from("https://raw.githubusercontent.com/mattdwebb/didsuitestata/main/") replace
net install fasttwfe, from("https://raw.githubusercontent.com/mattdwebb/fasttwfestata/main/") replace
net install fastdid2s, from("https://raw.githubusercontent.com/mattdwebb/fastdid2sstata/main/") replace
net install fastbjs, from("https://raw.githubusercontent.com/mattdwebb/fastbjsstata/main/") replace
discard
didsuite_discover
```

For CSDID, use `net install fastcsdid, from("https://raw.githubusercontent.com/mattdwebb/fastcsdid/78312e22c7e13a99d7cee7d7d0f4f0668667d88b/stata/") replace`.
This exact post-v1.0.1 source commit supplies the prepared inference APIs used by
the suite. It is an unreleased source pin; the immutable v1.0.1 tag is unchanged.
The public Fast CSDID distribution is the canonical CSDID dependency. For
UN-DID, install the separately named `suite_undid` adapter; it does not replace
the upstream SSC `undid` command. Source checkouts can also be added with
`adopath ++` for a session-local trial.

The commands found by `didsuite_discover` determine what can run. Do not substitute
unrelated installed commands for missing suite dependencies.

## A first comparison

The bundled fictional example has 960 pupil observations in twelve schools over
eight years. Four schools adopt in 2013, four in 2015, and four remain untreated.
The outcome is a test score; the adjustment variable is a predetermined baseline
score. Pupils are repeated cross sections, and uncertainty is clustered by school.
See the [data guide](examples/DATA_GUIDE.md) for definitions and the generator.

```stata
clear
set type double
insheet using "examples/school_policy.csv", comma names clear
didsuite test_score baseline_score, time(year) cluster(school) ///
    gvar(first_treat) estimators(twfe did2s bjs) datamode(rcs) ///
    inference(standard) csv(comparison.csv)
matrix list e(results)
```

The executed comparison includes:

| Estimator | Estimate (score points) | Native SE | Jackknife SE |
|---|---:|---:|---:|
| twfe | 2.012599 | 0.367339 | 0.401294 |
| did2s | 2.316869 | 0.285375 | 0.336814 |
| bjs | 2.316869 | 0.290170 | 0.336814 |

TWFE estimates about 2.01 score points; did2s and BJS estimate about 2.32 points.
The latter use the same untreated-outcome model and aggregate here, so their
point estimates and deletion estimates agree. Their analytic variance formulas
differ, which explains their different native standard errors. The jackknife
uses all twelve school deletions and Student t(11) inference.

The artificial data generator adds a two-point effect, but these numbers are a
worked software example, not evidence about an actual school policy or a test
of the estimators' general performance. `comparison.csv` contains estimates,
standard errors, p-values, targets, and status information at full precision.
The command restores the input dataset after building its results table.

`do examples/school_policy.do` reproduces the comparison and verifies that the
point estimates and jackknife standard errors are available.

## Add estimators and choose a specification

| Estimator | Stata dependency | Principal scope |
|---|---|---|
| TWFE | fasttwfe | Pooled coefficient, cluster/time fixed effects |
| Gardner two-stage DiD | fastdid2s | Static aggregate from untreated first stage |
| BJS imputation | fastbjs | Static imputation aggregate |
| FLEX | fastflex | Historical state-group flexible specification |
| CSDID | fastcsdid | Stationary repeated cross sections; none/reg/ipw/dripw |
| UN-DID | suite_undid | Never-treated comparisons; no native analytic SE |
| DID-INT | suite_didint | Fully interacted fitted-value specification; no native analytic SE |
| Corrective-weighted stacked DiD | faststacked | Explicit event window containing -1 |
| LP-DiD | fastlpdid | Genuine panel; explicit horizon window |
| CDH dynamic DiD | Built in | Binary absorbing treatment; complete group-period grid |

For the nine supported RCS estimators, after making their repositories available:

```stata
didsuite test_score baseline_score, time(year) cluster(school) ///
    gvar(first_treat) datamode(rcs) ///
    estimators(twfe did2s bjs flex csdid undid didint stacked cdh) ///
    csdidmethod(reg) stackedwindow(-1 1) inference(standard)
```

This explicitly selects regression-adjusted CSDID. `csdidmethod(dripw)` selects
the nonlinear doubly robust method; its exact-refit jackknife may take longer.
The default CSDID method is dripw. Missing native inference for UN-DID and
DID-INT is expected and is not replaced by a jackknife under a native label.

For LP-DiD, use the separate genuine school panel:

```stata
insheet using "examples/school_panel.csv", comma names clear
didsuite test_score baseline_score, time(year) cluster(school) ///
    ivar(school) gvar(first_treat) datamode(panel) estimators(lpdid) ///
    lpdidwindow(0 1) inference(standard)
```

Do not request all ten on RCS data and expect ten supported rows: LP-DiD uses
panel equations. Likewise, the supported CSDID implementation uses RCS equations.
Omit `baseline_score` for an unadjusted model. Never-treated cohorts are zero in
the common interface; the wrapper translates that convention for stacked DiD.

### CDH dynamic DiD

The built-in `cdh` estimator follows `did_multiplegt_dyn` for binary absorbing
treatment. No other estimator package is required for this row:

```stata
didsuite test_score baseline_score, time(year) cluster(school) ///
    gvar(first_treat) estimators(cdh) cdheffects(2) inference(standard)
```

`estimators(dch)` is an accepted alias. Results use the canonical name `cdh`,
and `estimators(all)` includes it once. Run `do examples/cdh.do` from the
repository root for a standalone example with native and jackknife standard
errors and p-values. Keep the option names `cdheffects()` and `cdhcontrol()`.

`cdheffects(2)` includes the adoption period and the following period. The
default is one effect. The scalar is CDH's average total effect, weighted by
treated group-period sample mass. Not-yet-treated controls are the default;
`cdhcontrol(never)` selects never-treated controls. Native analytic inference,
complete cluster jackknives, coefficient RI, and native-studentized RI are
supported. RI can generate assignments from `seed()` and `reps()`, or use a
supplied assignment matrix.
See [CDH definitions and limits](CDH.md).

## Compare named specifications

Use `specs()` to give each model a name, one estimator, and its own options.
Separate models with `|`. For example, compare two CSDID nuisance methods:

```stata
didsuite test_score baseline_score, time(year) cluster(school) ///
    gvar(first_treat) datamode(rcs) ///
    specs("RA: csdid, csdidmethod(reg) | DRIPW: csdid, csdidmethod(dripw)") ///
    inference(full) seed(417) reps(999) diagnostics full ///
    csv(csdid_comparison.csv)
```

Each model inherits the covariates after the outcome. A model can instead use
`covariates(varlist)` or `nocovariates`, and `sample(flag)` restricts it to rows
where the numeric flag equals one. Model names must be distinct Stata names.
The outcome, time, cluster, and treatment variables are shared. The original
`estimators(twfe did2s bjs)` syntax remains available for a single specification.

Named models use complete observations for their outcome, covariates, time,
cluster, treatment information, and weights within the outer `if`/`in` sample.
The `diagnostics` option reports their declared observation and cluster counts,
cohorts, periods, and sample differences. `e(sample_overlap)` records pairwise
observation intersections; `e(sample)` is the union of declared samples.
These quantities do not describe every estimator's internal comparison sample:
an event window, control rule, or rank condition can restrict backend support.

RI draws are reused across models of the same estimator family only when their
declared rows and cluster/cohort structure agree. Thus RA and DRIPW share draws
when their samples match. Different samples, or different estimator families,
receive separate deterministic streams. The CSV records `ri_group`, `ri_shared`,
and `ri_share_reason`; the actual matrices are in `e(assignments1)`,
`e(assignments2)`, and so on. Keep the data, model order, seed, and replication
request fixed to reproduce the draws. A supplied matrix can be used across
identical declared samples; it is rejected when sample differences prevent that
sharing. Sharing assignments does not assert that the models have the same ATT.

## Results tables and diagnostics

The default console table shows the model, ATT, native SE, jackknife SE, and
status. Add `full` to display p-values, confidence limits, estimator variants,
and target labels. `level(95)` is the default confidence level. Native intervals
retain the backend's reference distribution; jackknife intervals use Student
t(G-1), with all input inference clusters included in G.

Export a complete table after either a single or named comparison:

```stata
didsuite_export using comparison.tex, format(latex) replace
didsuite_export using comparison.md, format(markdown) replace
didsuite_diagnostics
```

The LaTeX output is a fragment for a document with `\usepackage{booktabs}`.
Both formats use one readable block per model, with its target, ATT, status,
input counts, SEs, intervals, p-values, and reference distributions. Unavailable
quantities appear as `N/A`. Labels are escaped for the output format. The
exporter reads stored results without re-estimating or changing the input data.

`e(results)` retains the original 13 numeric columns and appends native and
jackknife CI endpoints. `e(model#)`, `e(variant#)`, and `e(target#)` identify each
row. `e(method_status)` separately records point, native, jackknife, coefficient
RI, and native-studentized RI status:

| Code | Meaning |
|---:|---|
| 0 | `PASS` |
| 1 | `NOT_REQUESTED` |
| 2 | `NATIVE_UNAVAILABLE` |
| 3 | `UNSUPPORTED` |
| 4 | `IDENTIFICATION_FAILURE` |
| 5 | `NUMERICAL_FAILURE` |

Deletion diagnostics identify the omitted cluster, deleted estimate, return
code, cohort loss, and backend-reported term counts when available. See
`e(deletion_diagnostics1)` and later numbered matrices, with indices mapped by
`e(cluster_order1)`. Missing support information means it was not exposed by the
backend, not that support stayed unchanged. Successful deletion estimates
recompute their aggregation weights, including when only one estimable
sub-aggregate survives.

## Event studies

The separate `didsuite_event` command standardizes genuine dynamic output from
CDH, corrective-weighted Stacked DiD, and LP-DiD. It does not convert the other
families' scalar estimates into artificial event studies.

```stata
didsuite_event test_score baseline_score, time(year) cluster(school) ///
    gvar(first_treat) estimator(cdh) window(0 2) citype(jackknife) ///
    csv(event_study.csv) replace
didsuite_plot, export(event_study.pdf) replace
```

The plot shows point estimates, explicitly labelled pointwise intervals, and
the number of contributing treated clusters at each horizon. `citype(native)`
is the default; `citype(jackknife)` requires every cluster deletion at each
horizon. Losing support at one horizon leaves its interval missing without
discarding estimates at other horizons. CDH begins at event time zero; Stacked
includes normalized period -1; LP-DiD requires a genuine panel and `ivar()`.
Each retains its own target and control rules. The standardized matrix is
`e(event_study)`. See [event-study definitions, schema, and examples](docs/EVENT_STUDIES.md).

## Inference and unavailable results

`inference(point)` requests estimates only; `inference(standard)` adds native
clustered and jackknife inference. The jackknife refits each deleted sample,
reaggregating surviving estimable effects and weights. It requires one estimate
for every input inference cluster. A failed deletion does not erase a valid
full-sample estimate, and is not dropped to manufacture a standard error.

`inference(full)` also requests coefficient RI and native-studentized RI.
Without `assignments()`, the suite generates up to `reps(999)` unique
nonobserved assignments while preserving cohort counts, using `seed(0)` by
default. A supplied `assignments(matrix)` must have one column per cluster in
sorted cluster-label order, preserve the observed cohort counts, exclude the
observed assignment, and contain no duplicate rows. RI requires a zero null.
Native-studentized RI recalculates the native SE under every assignment.

Read each row's status and failure reason. `PARTIAL` can mean that a point
estimate and jackknife are valid but native inference is unavailable.
`UNSUPPORTED` identifies an unavailable package or specification. Missing
values are not zero effects or zero p-values. The exported `nobs` is input
sample size, not the size of every estimator's internally trimmed/stacked sample.

## Help and reproducibility

- [Command help](didsuite.sthlp)
- [Method and targets](METHOD_SPECIFICATION.md)
- [Inference definitions](INFERENCE.md)
- [Calculation reuse and performance scope](PERFORMANCE.md)
- [Publication exporter](didsuite_export.sthlp)
- [Diagnostics](didsuite_diagnostics.sthlp)
- [Event studies and plotting](docs/EVENT_STUDIES.md)
- [Upstream compatibility checks](docs/UPSTREAM_COMPATIBILITY.md)
- [Version 0.2.0 notes](RELEASE_NOTES.md), including the DID-INT definition change
- [Technical development reference](docs/DEVELOPMENT_REFERENCE.md)
- [License](LICENSE); estimator packages retain their own licenses and citations.

Record the release commit manifest along with your analysis. The package uses
native targets; harmonized common-target/common-sample modes are not advertised
as implemented. Developers can run `tests/run_release_tests.ps1` with a licensed
Stata installation. Report reproducible problems through this repository's Issues
page using artificial or otherwise shareable data.

The pinned upstream CI gate verifies numerical reference comparisons and
source-bound evidence from an actual licensed local Stata run. Hosted CI does
not run licensed Stata. A separate scheduled/manual upstream monitor records
new upstream commits without treating unexecuted numerical checks as passes.
The documented live CDH comparator produces a numerical diff; full live-latest
numerical checks for every estimator family are not automated. The compatibility
guide states the comparator engines, covered quantities, tolerances, and pin
update procedure.


## Inference scope and deletion support

The suite provides coefficient RI (`ri_beta`) and native-studentized RI
(`ri_t_native`) in addition to native and standalone jackknife inference.
These tests are implemented by the suite. Standalone Fast CSDID intentionally
has a narrower public inference API, so its API checker rejects those option
names; that restriction does not remove the suite's separately tested methods.
See [jackknife support and identification](JACKKNIFE_SUPPORT.md) for surviving
ATT aggregation, full-sample failures, overlap limits, and interface differences.

## Repeated inference and optional RI workers

The suite reuses exact estimator primitives and complete deletion batches where supported. Serial execution remains the default. Optional Windows `riworkers()`, `richeckpoint()`, `riresume`, and `riprogress` controls provide deterministic checkpointed RI. See [performance and restart instructions](PERFORMANCE.md) for platform limits, failure handling, and a complete example.
