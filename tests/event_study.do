version 16
set more off
set type double
* Run from tests/ with the suite and optional dynamic backends on adopath.
import delimited using "fixtures/cdh/staggered.csv", clear varnames(1) asdouble
quietly _didsuite_cdh y x1 x2, time(time) cluster(state) gvar(g) effects(3)
matrix original=r(events)
quietly didsuite_event y x1 x2, time(time) cluster(state) gvar(g) estimator(cdh) window(0 2) citype(jackknife)
matrix actual=e(event_study)
matrix dels=e(event_deletions)
assert rowsof(actual)==3 & colsof(actual)==12
assert rowsof(dels)==8 & colsof(dels)==3
forvalues j=1/3 {
    assert abs(actual[`j',2]-original[`j',2])<2e-11
    assert abs(actual[`j',3]-original[`j',4])<2e-11
    assert actual[`j',8]==7
    assert actual[`j',11]>0 & actual[`j',12]==0
    matrix v=dels[1...,`j']
    mata: st_numscalar("expected_se",sqrt(7/8*sum((st_matrix("v"):-mean(st_matrix("v"))):^2)))
    assert abs(actual[`j',7]-expected_se)<2e-11
}
forvalues i=1/8 {
    quietly _didsuite_cdh y x1 x2 if state!=`i', time(time) cluster(state) gvar(g) effects(3)
    matrix physical=r(events)
    forvalues j=1/3 {
        assert abs(dels[`i',`j']-physical[`j',2])<2e-11
    }
}
* Selected plot CIs must match the requested method and retain the input data.
quietly didsuite_event y, time(time) cluster(state) gvar(g) estimator(cdh) window(0 2)
local n=_N
didsuite_plot, name(event_smoke)
assert _N==`n' & "`e(cmd)'"=="didsuite_event"
tempfile csv dta
quietly didsuite_event y, time(time) cluster(state) gvar(g) estimator(cdh) window(0 2) csv("`csv'") saving("`dta'") replace
preserve
use "`dta'", clear
assert ci_method=="native" & status_label=="PASS"
assert native_ll<estimate & native_ul>estimate
restore
* A treated singleton makes each leave-treated-out horizon unidentified.
preserve
replace g=0 if state!=1
quietly didsuite_event y, time(time) cluster(state) gvar(g) estimator(cdh) window(0 1) citype(jackknife)
matrix failure=e(event_study)
assert !missing(failure[1,2]) & missing(failure[1,7]) & failure[1,12]==2
restore
* Explicitly reject unsupported dynamic families.
capture didsuite_event y, time(time) cluster(state) gvar(g) estimator(twfe) window(-1 1)
assert _rc==198
capture didsuite_event y, time(time) cluster(state) gvar(g) estimator(cdh) window(0 1) weighting(variance)
assert _rc==198
* Cohort loss invalidates only horizons whose complete deletion target disappears.
import delimited using "fixtures/cdh/single_cohorts.csv", clear varnames(1) asdouble
quietly didsuite_event y, time(time) cluster(state) gvar(g) estimator(cdh) window(0 5) citype(jackknife)
matrix changing=e(event_study)
assert changing[1,11]==2 & changing[1,12]==0
assert changing[2,11]==2 & changing[2,12]==0
assert changing[3,11]==1 & changing[3,12]==2
assert changing[4,11]==1 & changing[4,12]==2
assert missing(changing[5,2]) & changing[5,12]==1
assert missing(changing[6,2]) & changing[6,12]==1
* Compare the genuine stacked and LP-DiD event matrices, including reference -1.
import delimited using "../examples/school_policy.csv", clear varnames(1) asdouble
gen double cohort=cond(first_treat==0,.,first_treat)
quietly faststacked test_score, time(year) cluster(school) gvar(cohort) window(-2 1) datamode(rcs) covariates(baseline_score) inference(native)
matrix original=r(event_study)
scalar original_df=r(df)
quietly didsuite_event test_score baseline_score, time(year) cluster(school) gvar(first_treat) estimator(stacked) window(-2 1)
matrix actual=e(event_study)
forvalues j=1/4 {
    assert abs(actual[`j',2]-original[`j',2])<2e-11
    assert abs(actual[`j',3]-original[`j',3])<2e-11
    assert actual[`j',4]==original_df
    assert actual[`j',11]==8
}
assert actual[2,12]==3 & missing(actual[2,5])
quietly didsuite_event test_score baseline_score, time(year) cluster(school) gvar(first_treat) estimator(stacked) window(-1 3)
matrix trimmed=e(event_study)
forvalues j=1/5 {
    assert trimmed[`j',11]==4
}
import delimited using "../examples/school_panel.csv", clear varnames(1) asdouble
quietly didsuite_event test_score baseline_score, time(year) cluster(school) gvar(first_treat) ivar(school) estimator(lpdid) window(0 4)
matrix changing=e(event_study)
assert changing[1,11]==8 & changing[3,11]==8
assert changing[4,11]==4 & changing[5,11]==4
quietly didsuite_event test_score baseline_score, time(year) cluster(school) gvar(first_treat) ivar(school) estimator(lpdid) window(0 6)
matrix longer=e(event_study)
assert !missing(longer[1,2],longer[5,2])
assert missing(longer[6,2],longer[7,2]) & longer[6,12]==1 & longer[7,12]==1
quietly fastlpdid test_score, unit(school) time(year) cluster(school) gvar(first_treat) window(-2 1) datamode(panel) covariates(baseline_score) inference(native)
matrix original=e(horizons)
quietly didsuite_event test_score baseline_score, time(year) cluster(school) gvar(first_treat) ivar(school) estimator(lpdid) window(-2 1) citype(jackknife)
matrix actual=e(event_study)
forvalues j=1/4 {
    assert abs(actual[`j',2]-original[`j',2])<2e-11
    if actual[`j',1]!=-1 {
        assert abs(actual[`j',3]-original[`j',3])<2e-11
        assert actual[`j',11]==8
        assert !missing(actual[`j',7])
    }
}
assert actual[2,12]==3 & missing(actual[2,11])
display "PASS event-study schema, native references, full horizon jackknife, support failures, counts, exports, and plotting"
