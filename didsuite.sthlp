{smcl}
{title:Native DiD Suite}
{p 4 4 2}
DiD Suite, version 0.2.0. See the documented estimator scope and validation record.

{title:Syntax}
{p 4 4 2}
{cmd:didsuite} outcome [covariates] [if] [in] [aw=weight],
{cmd:time(}time{cmd:)} {cmd:cluster(}cluster{cmd:)}
[{cmd:gvar(}cohort{cmd:)} {cmd:treatment(}binary{cmd:)}
{cmd:estimators(}names{cmd:)} {cmd:inference(}methods{cmd:)}
{cmd:specs(}"name: estimator, options | name: estimator, options"{cmd:)}
{cmd:assignments(}matrix{cmd:)} {cmd:seed(}integer{cmd:)} {cmd:reps(}integer{cmd:)}
{cmd:ivar(}unit{cmd:)}
{cmd:datamode(}auto|rcs|panel{cmd:)}
{cmd:stackedwindow(}lo hi{cmd:)} {cmd:stackedcontrol(}both|never_treated|not_yet_treated{cmd:)}
{cmd:lpdidwindow(}lo hi{cmd:)} {cmd:csdidmethod(}method{cmd:)}
{cmd:cdheffects(}positive integer{cmd:)} {cmd:cdhcontrol(}not_yet|never{cmd:)}
{cmd:csdidcontrol(}never|not_yet{cmd:)} {cmd:csdidweights(}fullwindow|comparison{cmd:)}
{cmd:csdidbackend(}suite|original{cmd:)} {cmd:undidweights(}post|comparison{cmd:)}
{cmd:level(}95{cmd:)} {cmd:full} {cmd:diagnostics}
{cmd:csv(}path{cmd:)} {cmd:saving(}path{cmd:)}]

{p 4 4 2}
Supply cohort or absorbing treatment. Cohort zero means never. Default native
controls are preserved. Stacked uses both and translates zero to missing.
Native windows are estimator-specific; global window() remains available for
single-estimator calls. Harmonized/common sample modes are unsupported.

{title:Named specifications}

{p 4 4 2}{cmd:specs()} accepts distinct Stata model names, each followed by a
colon, one estimator, and optional comma-separated estimator options. Separate
models with {cmd:|}. Each inherits the covariates after the outcome unless it
specifies {cmd:covariates(varlist)} or {cmd:nocovariates}. A model-specific
{cmd:sample(flag)} retains rows where the numeric flag equals one. Keep the
outcome, time, cluster, and treatment definition outside {cmd:specs()}.
Use {cmd:estimators()} instead for the original single-specification interface.

{p 4 4 2}{cmd:didsuite wage age, time(year) cluster(state) gvar(first_treat) specs("RA: csdid, csdidmethod(reg) | DRIPW: csdid, csdidmethod(dripw)") inference(full) seed(417) reps(999) diagnostics}

{p 4 4 2}Named models use complete rows for their declared analysis variables
within the outer {cmd:if}/{cmd:in} sample. The diagnostics compare those rows,
clusters, periods, and declared cohorts. An estimator may use fewer internal
comparisons because of its window, controls, or rank conditions. Neither the
input counts nor {cmd:e(sample)} claim identical backend comparison support.

{title:Inference and results}
{p 4 4 2}
{cmd:inference(point)} requests point estimates. {cmd:inference(standard)} is
the default and requests native and jackknife inference. {cmd:inference(full)}
also requests coefficient RI and native-studentized RI. Alternatively, provide
a space-separated list of {cmd:native jackknife ri_beta ri_t_native}.
All deletions and assignment-specific native denominators are re-estimated.
Undefined methods produce missing values and PARTIAL, retaining point estimates.

{p 4 4 2}When RI is requested without {cmd:assignments()}, the suite generates
unique nonobserved assignments from {cmd:seed()} (default 0), up to
{cmd:reps()} (default 999) or the available alternatives, whichever is smaller.
Every assignment preserves the observed cohort counts. A supplied matrix must
also exclude the observed assignment and contain no duplicate rows, with
columns in sorted cluster-label order. RI requires null zero.

{p 4 4 2}Same-estimator named models reuse draws only when their declared rows
and cluster/cohort structure agree. Other models receive separate deterministic
streams. Model order is part of reproducibility. A supplied matrix is rejected
when differing declared samples prevent sharing. Inspect {cmd:e(ri_group1)},
{cmd:e(assignments1)}, and the corresponding later results. The CSV includes
{cmd:ri_group}, {cmd:ri_shared}, and {cmd:ri_share_reason}.

{p 4 4 2}The default console output is compact. {cmd:full} adds estimator and
target labels, p-values, and native/jackknife confidence limits. {cmd:level()}
sets their confidence level. Native intervals use the backend reference;
jackknife intervals use Student t(G-1). These are pointwise intervals.

{p 4 4 2}
{cmd:e(results)} retains the original 13 columns and appends
{cmd:native_ci_lower native_ci_upper jackknife_ci_lower jackknife_ci_upper}.
The corresponding model, variant, target, and row-status macros are
{cmd:e(model#)}, {cmd:e(variant#)}, {cmd:e(target#)}, and {cmd:e(status#)}.
{cmd:e(estimators)} identifies the families. Observed assignments are stored in
{cmd:e(observed#)}; the original {cmd:e(observed_assignment)} alias remains for
a single specification. {cmd:csv()} and {cmd:saving()} export the result dataset.
See README for exact adapter availability, unsupported methods, schema limitations,
validation provenance and independent installation of native estimators.

{title:Publication tables}

{p 4 4 2}Run {help didsuite_export} after estimation to write the stored
single- or multiple-specification results as LaTeX or Markdown:

{p 4 4 2}{cmd:didsuite_export using comparison.tex, format(latex) replace}
{p 4 4 2}{cmd:didsuite_export using comparison.md, format(markdown) replace}

{p 4 4 2}Each model has its own readable block with its ATT, variant, target,
status, input counts, and inference rows. Unavailable quantities appear as N/A.
Special characters are escaped. The LaTeX fragment needs the {cmd:booktabs}
package. Export does not re-estimate or alter the input dataset.

{title:Diagnostics and status codes}

{p 4 4 2}Use {cmd:diagnostics} with estimation or run
{help didsuite_diagnostics} afterward. {cmd:e(analysis_diagnostics)} stores
declared observations, clusters, treated clusters, controls, and period counts.
{cmd:e(sample_overlap)} stores pairwise row intersections; {cmd:e(sample)} is
the union of declared samples. Cohort and period macros describe this input
scope, not a certified common internal comparison sample.

{p 4 4 2}{cmd:e(method_status)} has columns for point, native, jackknife,
coefficient RI, and native-studentized RI. Codes are 0 PASS; 1 NOT_REQUESTED;
2 NATIVE_UNAVAILABLE; 3 UNSUPPORTED; 4 IDENTIFICATION_FAILURE;
5 NUMERICAL_FAILURE. These method-specific codes supplement the row status.

{p 4 4 2}{cmd:e(deletion_diagnostics#)} records deleted estimates, return
codes, removed cohorts, backend-reported full/deleted term counts, support
changes, successful weight recomputation, and control deletion. Cluster
indices follow {cmd:e(cluster_order#)}. Missing support information means
unavailable information, not unchanged support.

{title:Estimable support and weights}

{p 4 4 2}The jackknife refits after every cluster deletion, allowing adoption
cohorts to disappear and reweighting the surviving estimable effects. A valid
variance requires all deletion estimates. {cmd:e(deletions)} stores them in
sorted cluster order, with columns in estimator order, for standalone jackknife requests.

{p 4 4 2}UN-DID tests whether the post-period coefficient is estimable in each
local regression. DID-INT compares predicted changes only where both predictions
at the target covariate mean are estimable. Within each treated state-year the
supported controls are reweighted, followed by reweighting across supported
treated state-years. The exported cells_used, min_controls and max_controls
describe this realized support. LP-DiD requires a longitudinal individual panel.

{p 4 4 2}{cmd:undidweights(post)} is the native default. For the merit paper's
simple UN-DID, {cmd:undidweights(comparison)} weights treated-state changes inside
each cohort-year by both periods and cohort-years by their post counts.
{cmd:csdidweights(fullwindow)} is the native CSDID default;
{cmd:csdidweights(comparison)} weights each supported cohort-year by treated
counts or sampling-weight mass in its two comparison years. The same choices
apply to all deletions and reassignments. An unidentified CSDID cell invalidates
the full-sample aggregate. For a jackknife deletion, estimable surviving cells
are retained and reweighted; their counts are cells_used and cells_eligible.

{title:CDH dynamic DiD}

{p 4 4 2}{cmd:estimators(cdh)} selects the built-in binary absorbing-treatment
implementation of de Chaisemartin and D'Haultfoeuille's {cmd:did_multiplegt_dyn}.
{cmd:estimators(dch)} is an alias; output keeps the name {cmd:cdh}.
{cmd:estimators(all)} includes this family once. Specifying both names is a duplicate.
{cmd:cdheffects(2)} includes the adoption period and the following period;
the default is one effect. The scalar is the average total effect, using
treated group-period masses across supported horizons. It is not a normalized
event-study effect. {cmd:cdhcontrol(not_yet)} is the default; {cmd:cdhcontrol(never)}
uses only never-treated controls. The analysis requires equally spaced periods
and observations in every cluster-period cell. Nonbinary treatment, reversals,
placebos, and additional trend options are unsupported. Covariates enter an
untreated first-difference regression with period effects. Native analytic
inference uses a normal reference; the complete jackknife uses t(G-1).
All regressions, comparisons, and aggregation weights are recomputed after
reassignment or deletion. See CDH.md and the pinned numerical fixtures.

{p 4 4 2}{cmd:csdidbackend(original)} explicitly calls the separately installed
Stata {cmd:csdid} command with {cmd:agg(simple)} and its comparison-period
weights. Use {cmd:csdidmethod(dripw)} for the original adjusted merit example.
The default backend is the independent suite implementation. The CSV identifies
the selected backend; reference and suite support conventions may differ.

{title:Event studies and plotting}

{p 4 4 2}{help didsuite_event} provides genuine dynamic output for CDH,
corrective-weighted Stacked DiD, and LP-DiD. Other scalar families are not
converted into event studies. The common matrix {cmd:e(event_study)} records
event time, estimate, native/jackknife SEs and pointwise intervals, reference
degrees of freedom, actual treated contributors, and horizon status.

{p 4 4 2}{cmd:didsuite_event wage age, time(year) cluster(state) gvar(first_treat) estimator(cdh) window(0 2) citype(jackknife)}
{p 4 4 2}{cmd:didsuite_plot, export(event_study.pdf) replace}

{p 4 4 2}{cmd:citype(native)} is the default. Jackknife intervals require
all input-cluster deletion estimates separately at each horizon. Unsupported
horizons remain gaps; an unavailable interval does not erase the full-sample
point estimate. {help didsuite_plot} labels the CI method and annotates
contributing treated clusters. CDH starts at event time zero; Stacked includes
reference -1; LP-DiD needs a genuine panel with {cmd:ivar()}.

{title:Validation}

{p 4 4 2}See docs/UPSTREAM_COMPATIBILITY.md for exact comparator commits,
engines, quantities, tolerances, and pin updates. The pinned hosted gate verifies
source-bound evidence from a licensed local Stata run. Hosted CI does not run
licensed Stata. Latest-source monitoring is separate and is not numerical
agreement; the live CDH comparator produces an explicit numerical diff.

{title:See also}
{p 4 4 2}{help didsuite_export}, {help didsuite_diagnostics},
{help didsuite_event}, {help didsuite_plot}, {help didsuite_discover}

{title:Optional Windows RI workers}

{p 4 4 2}{cmd:riworkers(1)} through {cmd:riworkers(8)} use hidden licensed Stata processes when {cmd:richeckpoint(directory)} is supplied. Default serial execution is portable. {cmd:riresume} requires the same data, row order, assignments, options, source, and executable; the worker count may change. {cmd:riprogress} reports progress. Statistical failures retain their original assignments; completed chunks are never replaced. The original external CSDID backend remains serial. See PERFORMANCE.md for restart and checkpoint data-storage details.
