# DiD Suite for Stata 0.2.0

**DID-INT common-adoption estimates can change.** The suite now follows Eric
Jamieson's development all-period weighted regression definition, rather than
the earlier last-pre-period aggregation. The precise comparator commit,
illustrative before/after estimate, and surviving-cohort jackknife behavior are
documented prominently in `CHANGELOG.md`.

The suite also includes CDH dynamic DiD for the documented binary absorbing
specification. Select `estimators(cdh)` or `estimators(dch)`; the latter is an
alias. Native analytic inference, complete cluster jackknife, coefficient RI,
and native-studentized RI are supported. This release does not implement all
options of the official CDH package. See `CDH.md` for supported treatment paths.

Named specifications make adjusted/unadjusted and CSDID-RA/DRIPW comparisons
available in one call. Each model keeps its own options and declared sample.
Same-family models share deterministic RI draws when their samples agree;
sample differences and separate streams are recorded. Backend comparison
support can still differ. The original single-specification syntax is retained.

The console table remains compact, with `full` for details. Native and
jackknife confidence limits, variant labels, and target labels are stored with
the estimates. `didsuite_export` produces readable LaTeX or Markdown blocks,
escaping labels and marking unavailable quantities. `didsuite_diagnostics`
reports declared sample information, method-specific status, and available
deletion-support information. A surviving estimable sub-aggregate remains valid
for a deletion; a jackknife still requires all deletion estimates.

`didsuite_event` and `didsuite_plot` expose genuine CDH, Stacked, and LP-DiD
dynamic results through a common horizon schema. Plots label the pointwise
native or jackknife interval and annotate treated-cluster contributors. Other
families are explicitly unsupported by this dynamic interface. See
`docs/EVENT_STUDIES.md` for the exact scope and normalized reference periods.

Install from the directory or published commit containing `stata.toc` and
`didsuite.pkg`. Record the suite commit and `estimator-lock.json` with an analysis.
For a reproducible historical comparison, retain the original backend pins as
well: changing the suite alone does not make old and new DID-INT definitions
equivalent. The suite's pinned fast DID-INT backend implements the new definition.

The source validation distinguishes actual licensed local Stata execution from
hosted checks. The pinned compatibility gate verifies source-bound local
transcripts and numerical reference results. A separate scheduled check compares
fresh official R CDH results with those licensed Stata outputs. A local command
also executes pinned or latest official Stata CDH sources. See
`docs/UPSTREAM_COMPATIBILITY.md` for pins,
tolerances, comparator engines, and gaps in live-latest coverage.
