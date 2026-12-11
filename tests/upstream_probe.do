*! upstream_probe 0.2.0, Matthew D. Webb; MIT license
version 16
set more off
set type double
args root output
adopath ++ "`root'"
tempfile ref generated
tempname out result deletes
postfile `out' str8 family str24 design byte adjusted effects deletion str20 metric double actual using `generated', replace
import delimited using "`root'/tests/fixtures/cdh/reference.csv", clear varnames(1) asdouble
save `ref'
foreach design in common staggered single_cohorts {
    forvalues adjusted=0/1 {
        forvalues effects=1/3 {
            forvalues deletion=0/8 {
                import delimited using "`root'/tests/fixtures/cdh/`design'.csv", clear varnames(1) asdouble
                if `deletion'>0 drop if state==`deletion'
                local x
                if `adjusted' local x x1 x2
                quietly _didsuite_cdh y `x', time(time) cluster(state) gvar(g) effects(`effects')
                post `out' ("cdh") ("`design'") (`adjusted') (`effects') (`deletion') ("estimate") (r(estimate))
                post `out' ("cdh") ("`design'") (`adjusted') (`effects') (`deletion') ("native_se") (r(native_se))
                if `deletion'==0 {
                    quietly _didsuite_jk y `x', time(time) cluster(state) gvar(g) estimator(cdh) datamode(rcs) cdheffects(`effects')
                    post `out' ("cdh") ("`design'") (`adjusted') (`effects') (0) ("jackknife_se") (r(se))
                }
            }
        }
    }
}
foreach design in common common_sparse staggered single_cohorts {
    forvalues adjusted=0/1 {
        import delimited using "`root'/tests/fixtures/didint_common/`design'.csv", clear varnames(1) asdouble
        local x
        if `adjusted' local x x1 x2
        quietly _didsuite_eval y `x', time(time) cluster(state) gvar(g) estimator(didint) datamode(rcs)
        post `out' ("didint") ("`design'") (`adjusted') (0) (0) ("estimate") (r(estimate))
        quietly _didsuite_jk y `x', time(time) cluster(state) gvar(g) estimator(didint) datamode(rcs)
        post `out' ("didint") ("`design'") (`adjusted') (0) (0) ("jackknife_se") (r(se))
        matrix `deletes'=r(deletions)
        forvalues deletion=1/8 {
            post `out' ("didint") ("`design'") (`adjusted') (0) (`deletion') ("estimate") (`deletes'[`deletion',1])
        }
    }
}
postclose `out'
use `generated', clear
format actual %24.17g
export delimited using "`output'", replace
display "UPSTREAM_NUMERICAL_PROBE_PASS"
