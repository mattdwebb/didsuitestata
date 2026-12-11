version 16
set more off
set type double
adopath ++ ".."
import delimited using "fixtures/cdh/staggered.csv", clear varnames(1) asdouble
didsuite y, time(time) cluster(state) gvar(g) ///
    specs("plain: cdh, cdheffects(2) | adjusted: cdh, covariates(x1 x2) cdheffects(2)") ///
    inference(full) seed(119) reps(9)
matrix got=e(results)
matrix a=e(assignments1)
matrix b=e(assignments2)
assert mreldif(a,b)==0
assert e(ri_group1)==e(ri_group2)
assert rowsof(got)==2
assert !missing(got[1,1],got[1,6],got[1,10],got[2,11])
count if e(sample)
assert r(N)==_N
didsuite y, time(time) cluster(state) gvar(g) ///
    specs("plain: cdh, cdheffects(2) | adjusted: cdh, covariates(x1 x2) cdheffects(2)") ///
    inference(full) seed(119) reps(9)
assert mreldif(got,e(results))==0
assert mreldif(a,e(assignments1))==0
gen byte subset=state!=8
didsuite y, time(time) cluster(state) gvar(g) ///
    specs("whole: cdh, cdheffects(2) | restricted: cdh, sample(subset) cdheffects(2)") ///
    inference(full) seed(119) reps(9)
assert e(ri_group1)!=e(ri_group2)
matrix a=e(assignments1)
matrix b=e(assignments2)
assert colsof(a)==8 & colsof(b)==7
matrix overlap=e(sample_overlap)
assert overlap[1,1]>overlap[2,2] & overlap[1,2]==overlap[2,2]
* Missing adjustment data changes the declared analysis sample even if the
* cluster list is unchanged; do not share assignment streams in that case.
replace x2=. in 1
didsuite y, time(time) cluster(state) gvar(g) ///
    specs("plain: cdh, cdheffects(2) | adjusted: cdh, covariates(x1 x2) cdheffects(2)") ///
    inference(full) seed(119) reps(9)
matrix overlap=e(sample_overlap)
assert overlap[1,1]==overlap[2,2]+1
assert e(ri_group1)!=e(ri_group2)
matrix info=e(analysis_diagnostics)
assert info[1,2]==info[2,2]
capture didsuite y, time(time) cluster(state) gvar(g) specs("same: cdh | same: cdh")
assert _rc==198
display "PASS specifications"
preserve
replace g=0
local before=c(rngstate)
capture _didsuite_assign, time(time) cluster(state) gvar(g) seed(22) reps(9)
assert _rc==498
assert c(rngstate)=="`before'"
restore
display "PASS failed assignment sampler preserves RNG"
