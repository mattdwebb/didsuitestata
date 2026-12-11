{smcl}
{* *! didsuite_event 0.2.0, 11dec2026}{...}
{title:Title}
{p 4 4 2}{cmd:didsuite_event} — Standardized genuine dynamic DiD results

{title:Syntax}
{p 4 8 2}{cmd:didsuite_event} {it:y [covariates]} {ifin} {cmd:[aw=weight]},
{cmd:time(time)} {cmd:cluster(cluster)} {cmd:gvar(first_treat)}
{cmd:estimator(cdh|stacked|lpdid)} {cmd:window(low high)}
[{cmd:ivar(unit)} {cmd:datamode(panel|rcs)} {cmd:controlgroup(rule)}
{cmd:weighting(reweighted|variance)} {cmd:covlag(0|1)}
{cmd:citype(native|jackknife)} {cmd:level(95)}
{cmd:saving(filename)} {cmd:csv(filename)} {cmd:replace}]

{title:Definition and scope}
{p 4 4 2}The command preserves the backend's dynamic target. CDH supplies
horizon-specific effects (the adoption period is 0), Stacked supplies its
corrective-weighted event coefficients, and LP-DiD supplies its horizon-specific
local-projection effects. These are not a common weighted estimand. Other families
are explicitly unsupported by this dynamic interface.

{p 4 4 2}CDH requires a window starting at 0, binary absorbing treatment, and a
complete equally spaced cluster-period grid. {cmd:dch} is an alias. Stacked
requires the reference period -1 and event 0 inside its window. LP-DiD requires a
genuine panel with {cmd:ivar()}, and the upper horizon must be nonnegative.
Native analytic weights are supported for CDH and Stacked, not LP-DiD.
The covariates and control rules remain estimator-specific. Zero in {cmd:gvar()}
means never treated. Missing required inputs are rejected, not silently dropped.

{p 4 4 2}{cmd:citype(native)} is the default. CDH uses its normal-reference
analytic intervals. Stacked uses its clustered Student t reference. LP-DiD
preserves its backend reference: normal for covariate-adjusted reweighted
estimation, otherwise Student t with the horizon's effective cluster count minus
one. All intervals are pointwise; no simultaneous or RI intervals are fabricated.

{p 4 4 2}{cmd:citype(jackknife)} recomputes the entire dynamic estimator after
each input-cluster deletion. Each horizon requires all G deletion estimates;
unsupported deletions are never discarded. Surviving support and weights are
recomputed. Variance is centered on the mean deletion estimate and uses t(G-1).
A horizon with an unavailable jackknife keeps its full-sample point estimate,
marks status 2, and has missing jackknife intervals. Native columns remain available.

{title:Contributing clusters}
{p 4 4 2}{cmd:n_treated_clusters} counts distinct treated assignment clusters
that contribute to each horizon under that estimator's actual comparison rule.
CDH requires an eligible control at the endpoint. Stacked uses only its retained
window-supported cohorts. LP-DiD reconstructs the backend's horizon response,
lagged controls, and clean-control eligibility. LP-DiD's normalized reference
period has a missing count because it is not estimated. These are not observation
counts or the total number of input clusters.

{title:Stored results}
{p 4 4 2}{cmd:e(event_study)} has columns:
{cmd:event_time estimate native_se native_df native_ll native_ul jackknife_se
jackknife_df jackknife_ll jackknife_ul n_treated_clusters status}.
Missing native degrees of freedom denotes the normal reference. Status codes:
0 PASS; 1 estimation_failed; 2 inference_unavailable; 3 reference_period.
The normalized reference is a fixed zero, not a zero-SE estimated effect.
{cmd:e(event_deletions)} stores all input-cluster by horizon estimates when the
jackknife is requested. {cmd:e(ci_method)}, {cmd:e(level)}, {cmd:e(estimator)},
and {cmd:e(N_clust)} identify inference and input scope. CSV/DTA exports include
method, confidence level, and readable status labels.

{title:Example}
{p 4 4 2}{cmd:didsuite_event wage age, time(year) cluster(state) gvar(first_treat) estimator(cdh) window(0 3) citype(jackknife)}
{p 4 4 2}{cmd:didsuite_plot, export(event_study.pdf) replace}

{title:See also}
{p 4 4 2}{help didsuite}, {help didsuite_plot}
