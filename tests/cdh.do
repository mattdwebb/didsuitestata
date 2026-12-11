version 16
set more off
set type double
adopath ++ ".."
tempfile reference
import delimited using "fixtures/cdh/reference.csv", clear varnames(1) asdouble
save `reference'
foreach design in common staggered single_cohorts {
 forvalues adjusted=0/1 {
  forvalues effects=1/3 {
   forvalues deletion=0/8 {
    use `reference', clear
    keep if design=="`design'" & adjusted==`adjusted' & effects==`effects' & deletion==`deletion'
    assert _N==1
    scalar expected_b=estimate[1]
    scalar expected_se=native_se[1]
    scalar expected_jk=jackknife_se[1]
    import delimited using "fixtures/cdh/`design'.csv", clear varnames(1) asdouble
    if `deletion'>0 drop if state==`deletion'
    local x
    if `adjusted' local x x1 x2
    if `deletion'==0 {
      quietly didsuite y `x', time(time) cluster(state) gvar(g) estimators(cdh) cdheffects(`effects') inference(standard)
      matrix got=e(results)
      assert abs(got[1,1]-expected_b)<2e-11
      assert abs(got[1,2]-expected_se)<2e-10
      assert abs(got[1,6]-expected_jk)<2e-11
      assert got[1,8]==7
    }
    else {
      quietly _didsuite_cdh y `x', time(time) cluster(state) gvar(g) effects(`effects')
      assert abs(r(estimate)-expected_b)<2e-11
      assert abs(r(native_se)-expected_se)<2e-10
    }
   }
  }
 }
}
display "PASS CDH: 162 official comparisons, including all deletions"
import delimited using "fixtures/cdh/assignments.csv", clear varnames(nonames) asdouble
mkmat *, matrix(A)
forvalues setting=0/3 {
 import delimited using "fixtures/cdh/inference_reference.csv", clear varnames(1) asdouble
 keep if setting==`setting'
 mkmat estimate native_se jackknife_se ri_beta_p ri_t_native_p, matrix(expected)
 import delimited using "fixtures/cdh/weighted.csv", clear varnames(1) asdouble
 local x
 local wopt
 local ctrl not_yet
 if `setting'>0 local x x1 x2
 if `setting'==2 local ctrl never
 if `setting'==3 local wopt [aw=w]
 quietly didsuite y `x' `wopt', time(time) cluster(state) gvar(g) estimators(cdh) cdheffects(3) cdhcontrol(`ctrl') inference(full) assignments(A)
 matrix got=e(results)
 assert abs(got[1,1]-expected[1,1])<2e-11
 assert abs(got[1,2]-expected[1,2])<2e-11
 assert abs(got[1,6]-expected[1,3])<2e-11
 assert abs(got[1,10]-expected[1,4])<2e-11
 assert abs(got[1,11]-expected[1,5])<2e-11
}
display "PASS CDH: shared-assignment, never-control, and weighted oracle checks"

* Alias uses the same estimator, complete deletions, and shared RI assignments.
matrix canonical=e(results)
matrix canonical_deletions=e(deletions)
quietly didsuite y x1 x2 [aw=w], time(time) cluster(state) gvar(g) ///
    estimators(dch) cdheffects(3) cdhcontrol(not_yet) inference(full) assignments(A)
matrix alias=e(results)
assert "`e(estimators)'"=="cdh"
local names : rownames alias
assert "`names'"=="cdh"
foreach col in 1 2 5 6 9 10 11 {
    assert abs(alias[1,`col']-canonical[1,`col'])<2e-11
}
matrix alias_deletions=e(deletions)
assert mreldif(alias_deletions,canonical_deletions)==0
capture didsuite y, time(time) cluster(state) gvar(g) estimators(cdh dch) inference(point)
assert _rc==198
capture didsuite y, time(time) cluster(state) gvar(g) estimators(dch_unknown) inference(point)
assert _rc==198
quietly didsuite y x1 x2 [aw=w], time(time) cluster(state) gvar(g) ///
    estimators(all) cdheffects(3) inference(point)
matrix all_results=e(results)
local names : rownames all_results
assert rowsof(all_results)==10
local position : list posof "cdh" in names
assert `position'>0
assert abs(all_results[`position',1]-canonical[1,1])<2e-11
display "PASS CDH: dch alias, all-selection, and duplicate rejection"
