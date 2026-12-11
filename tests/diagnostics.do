version 16
set more off
adopath ++ ".."
import delimited using "fixtures/cdh/single_cohorts.csv", clear varnames(1) asdouble
didsuite y x1 x2, time(time) cluster(state) gvar(g) estimators(didint) inference(standard) diagnostics
matrix status=e(method_status)
assert status[1,1]==0 & status[1,2]==2 & status[1,3]==0
assert strpos("`e(status_codes)'","2=NATIVE_UNAVAILABLE")>0
matrix d=e(deletion_diagnostics1)
assert d[1,5]==1 & d[2,5]==1
assert d[1,8]==1 & d[2,8]==1
assert d[1,9]==1 & d[2,9]==1
matrix info=e(analysis_diagnostics)
assert info[1,2]==8 & info[1,3]==2 & info[1,4]==6
replace x2=x1
didsuite y x1 x2, time(time) cluster(state) gvar(g) estimators(cdh) diagnostics
matrix status=e(method_status)
assert status[1,1]==4 & status[1,2]!=2
display "PASS diagnostics"

* A backend returning success with a missing estimate must not create a
* usable permutation p-value or a successful deletion diagnostic.
import delimited using "fixtures/cdh/staggered.csv", clear varnames(1) asdouble
quietly _didsuite_assign, time(time) cluster(state) gvar(g) seed(42) reps(3)
matrix alternatives=r(assignments)
capture program drop _didsuite_eval
program define _didsuite_eval, rclass
    version 16
    syntax anything [if] [aw] [, *]
    global DID_SUITE_TEST_CALLS=$DID_SUITE_TEST_CALLS+1
    return scalar estimate=cond($DID_SUITE_TEST_CALLS==1,1,.)
    return scalar cells_used=2
    return local target_label "test aggregate"
end
global DID_SUITE_TEST_CALLS=0
quietly _didsuite_single y, time(time) cluster(state) gvar(g) ///
    estimators(cdh) inference(ri_beta) assignments(alternatives)
matrix results=e(results)
assert missing(results[1,10])
global DID_SUITE_TEST_CALLS=0
quietly _didsuite_jk y, time(time) cluster(state) gvar(g) estimator(cdh)
assert missing(r(se))
matrix deleted=r(deletion_diagnostics)
forvalues j=1/8 {
    assert deleted[`j',3]==498
    assert deleted[`j',8]==0
}
macro drop DID_SUITE_TEST_CALLS
program drop _didsuite_eval
display "PASS non-finite backend guards"
