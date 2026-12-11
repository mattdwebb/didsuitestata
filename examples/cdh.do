* Run from the repository root. No external estimator packages are required.
version 16
clear all
set more off
set type double
adopath ++ "."
import delimited using "examples/school_policy.csv", clear varnames(1) asdouble
didsuite test_score baseline_score, time(year) cluster(school) gvar(first_treat) ///
    datamode(rcs) estimators(dch) cdheffects(2) inference(standard)
matrix cdh_results=e(results)
matrix list cdh_results, format(%12.8f)
assert "`e(estimators)'"=="cdh"
assert !missing(cdh_results[1,1],cdh_results[1,2],cdh_results[1,5],cdh_results[1,6],cdh_results[1,9])
assert cdh_results[1,8]==11
display "CDH_EXAMPLE_PASS"
