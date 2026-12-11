version 16
set more off
set type double
adopath ++ ".."
adopath ++ "../../suitedidintstata"
tempfile reference
import delimited using "fixtures/didint_common/internal_jackknife.csv", clear varnames(1) asdouble
keep if ccc=="int"
save `reference'
foreach design in common common_sparse single_cohorts {
 forvalues adjusted=0/1 {
  local value false
  if `adjusted' local value true
  use `reference', clear
  keep if design=="`design'" & adjusted=="`value'"
  sort deletion
  scalar expected_b=estimate[1]
  scalar expected_jk=jackknife_se[1]
  drop if deletion==0
  mkmat estimate, matrix(expected_delete)
  import delimited using "fixtures/didint_common/`design'.csv", clear varnames(1) asdouble
  local x
  if `adjusted' local x x1 x2
  quietly _didsuite_jk y `x', time(time) cluster(state) gvar(g) estimator(didint) datamode(rcs)
  assert abs(r(se)-expected_jk)<2e-11
  matrix delta=r(deletions)-expected_delete
  mata: assert(max(abs(st_matrix("delta")))<2e-11)
  quietly didsuite y `x', time(time) cluster(state) gvar(g) estimators(didint) inference(jackknife)
  matrix result=e(results)
  assert abs(result[1,1]-expected_b)<2e-11
  assert abs(result[1,6]-expected_jk)<2e-11
  assert result[1,8]==7
 }
}
display "PASS suite common-adoption regression and parent staggered deletion rule"
