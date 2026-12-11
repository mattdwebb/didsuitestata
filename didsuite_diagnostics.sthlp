{smcl}
{title:DiD Suite diagnostics, version 0.2.0}
{p 4 4 2}{cmd:didsuite_diagnostics} displays stored analysis-sample counts,
method status codes, adoption cohorts, periods, and deletion diagnostics.
The {cmd:diagnostics} option on {cmd:didsuite} produces the same report.
{p 4 4 2}{cmd:e(method_status)} distinguishes native inference unavailable
(code 2) from identification failures (4) and other estimation failures (5).
Codes 0, 1, and 3 mean success, not requested, and unsupported respectively.
{p 4 4 2}Each {cmd:e(deletion_diagnostics#)} records the estimator index,
cluster index, deleted estimate, return code, number of removed cohorts,
full/deleted backend-reported term counts, a support-change indicator,
whether weights were recomputed successfully, and whether a control was removed.
Missing term counts or support-change indicators mean the backend did not
expose that information. They do not mean unchanged support. Cohort loss is
reported independently. Cluster indices map to {cmd:e(cluster_order#)}.
All required deletions must produce an estimate for the jackknife to be valid.
{p 4 4 2}{cmd:e(sample)} describes the union of declared analysis samples.
{cmd:e(sample_overlap)} records their observation intersections. These are
not claims that different estimators use identical internal comparisons.
