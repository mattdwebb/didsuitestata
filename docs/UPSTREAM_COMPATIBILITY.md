# Upstream compatibility

The checks separate numerical agreement against frozen, independently generated
references from monitoring newly published upstream source. A newer commit is
not evidence of a numerical change, and a source-monitor success is not a passed
numerical comparison.

## Blocking pinned reference gate

`Pinned upstream compatibility / pinned-upstream` is the PR check to require in
branch protection. Hosted runners have no licensed Stata installation. The check
therefore verifies **source-bound evidence from an actual local licensed run**;
it does not pretend to run Stata in hosted CI.

The evidence contains all current `tests/release_checks.json` tests, their return
codes and hashed transcripts, the exact suite/test/fixture source hashes, pinned
backend commits, and 422 numeric values. Those values are independently compared
again in hosted CI: 342 CDH estimate/native-SE/jackknife-SE values and 80 DID-INT
estimate/internal-deletion/jackknife-SE values. Any changed source, missing row,
changed transcript, modified fixture, wrong backend pin, or numerical discrepancy
makes the check fail. Editing estimator code requires a new licensed run.

Run from this repository with clean sibling backend checkouts at the lock pins:

```powershell
python tools/upstream_compatibility.py record --stata "$env:STATA_EXE" --backends ..
python tools/upstream_compatibility.py verify
```

The first command launches a hidden licensed Stata process, runs every release
test, and saves sanitized logs and evidence in `validation/upstream/`. It changes
no installed package or upstream checkout. Commit that evidence together with
the implementation. The second command needs only Python's standard library.
Transcript continuation lines are joined before replacing workspace, home, and
installation directories with portable placeholders. Numeric results are retained.

The gate is an auditable maintainer-evidence check, not independent remote
execution or cryptographic attestation of the Stata process. Until licensed CI
is provisioned, remote live-Stata verification remains unavailable.

## Coverage and tolerances

`tools/upstream-pins.json` records exact upstream SHAs and scope. CDH uses the
official Stata `did_multiplegt_dyn` oracle. DID-INT's authoritative comparator is
Eric Jamieson's Julia implementation, including the internal jackknife vectors;
there is no claim that it is an official Stata comparator. The frozen-input
regressions preserve that distinction.

ATT and jackknife-SE tolerance is 2e-11; native-SE tolerance is 2e-10. The complete
suite also executes the independent Stata dummy-regression TWFE test and the
existing CSDID weighting/control/deletion tests (1e-8). The latter are
cross-language fixture regressions, not a newly asserted live-official CSDID
comparison. Remaining estimator families receive their existing suite tests;
this release does not claim new independent upstream parity for every option.

## Latest upstream monitoring and live comparisons

`Latest upstream compatibility (nonblocking)` runs weekly or manually. It installs
the exact latest official **R** CDH revision, executes 162 full/deletion analyses,
and compares 342 estimates and standard errors with the source-bound licensed
Stata results. The numerical diff identifies every changed quantity; its tolerance
is 1e-8 to allow implementation-level floating-point differences. This is fresh
official R execution against retained Stata results, not hosted Stata execution.
The pinned evidence gate must pass before that comparison is accepted.

The job also saves concrete latest SHAs, old pins, source changes, and next actions.
It has no PR trigger and must not be a required status check. DID-INT remains a
source monitor in this job: its JSON explicitly records
`NOT_EXECUTED_LICENSED_OR_UPSTREAM_RUNTIME_REQUIRED`, never a numerical pass.

```sh
python tools/upstream_compatibility.py latest --output latest-upstream.json
```

For a genuine live CDH numerical comparison, freeze the desired upstream SHA in
an isolated checkout; ensure gtools is installed in a separate Stata PLUS tree:

```powershell
python tools/live_cdh.py --mode pinned --upstream ../official-cdh --stata "$env:STATA_EXE" --plus ../isolated-plus --output ../cdh-pinned-check
python tools/live_cdh.py --mode latest --upstream ../official-cdh-latest --stata "$env:STATA_EXE" --plus ../isolated-plus --output ../cdh-latest-check
```

Both commands execute the actual official package with its automatic updater
disabled. The pinned mode enforces the manifest SHA. The latest mode records
the supplied checkout's exact SHA and checks its 342 quantities against the
frozen reference. `numerical_diff.csv` identifies every design, covariate arm,
horizon, deletion and statistic with its gap and tolerance. Drift returns a
nonzero status. Updating a checkout is an explicit separate action.

DID-INT latest numerical checking uses the portable official Julia oracle driver
in its backend repository. The scheduled numerical check covers CDH; it does not
assert fresh numerical agreement for every suite family or every upstream option.

## Updating pins

1. Record the proposed upstream SHA and release notes in an isolated checkout.
2. Execute the appropriate official generator and inspect the numeric diff.
3. Determine whether changed numbers reflect a new definition, a corrected
   variance, a supported-option change, or an implementation failure.
4. Update code and references only after that explanation is documented. Preserve
   old fixtures when they explain an intentional numerical change.
5. Refresh fixture SHA-256 manifests, backend lock pins, and the licensed evidence.
6. Run both the full release tests and the blocking pinned gate. Document any
   numerical change prominently in the changelog before merging.
