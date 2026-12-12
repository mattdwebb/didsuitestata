version 16
clear all
set more off
set type double
set seed 917113
set obs 640
generate state=ceil(_n/80)
generate time=mod(ceil(_n/10)-1,8)+1
generate id=(state-1)*10+mod(_n-1,10)+1
generate g=cond(state<=2,4,cond(state<=4,6,0))
generate x1=rnormal()+state/7+time/5
generate x2=rnormal()+state*time/30
generate y=rnormal()+state/8+time/5+x1*.3-x2*.2
generate w=.5+mod(_n,17)/10
tempfile fixture
save `fixture'

// Transparent versus prepared CDH, including every deleted state, varying
// individual weights, disappearing cohorts, and a transformed outcome.
foreach design in ordinary weighted singleton adjusted {
    use `fixture', clear
    local wopt
    if "`design'"=="weighted" local wopt [aw=w]
    if "`design'"=="singleton" replace g=0 if inlist(state,2,4)
    if "`design'"=="adjusted" replace y=y-.7*(g>0 & time>=g)
    _didsuite_cdh y x1 x2 `wopt', time(time) cluster(state) gvar(g) prepare(C)
    forvalues deleted=0/8 {
        quietly _didsuite_cdh y x1 x2 if state!=`deleted' `wopt', time(time) cluster(state) gvar(g) effects(3)
        scalar b=r(estimate)
        scalar se=r(native_se)
        matrix ev=r(events)
        quietly _didsuite_cdh y x1 x2 if state!=`deleted' `wopt', time(time) cluster(state) gvar(g) effects(3) cdhcache(C)
        assert reldif(r(estimate),b)<1e-11
        assert reldif(r(native_se),se)<1e-11
        mata: assert(mreldif(st_matrix("ev"),st_matrix("r(events)"))<1e-11)
        quietly _didsuite_cdh y x1 x2 if state!=`deleted' `wopt', time(time) cluster(state) gvar(g) effects(3) cdhcache(C) point
        assert reldif(r(estimate),b)<1e-11
        assert missing(r(native_se))
    }
    // Arbitrary within-state selection is not a whole-state deletion: fallback.
    quietly _didsuite_cdh y x1 x2 if mod(_n,7)!=0 `wopt', time(time) cluster(state) gvar(g) effects(3)
    scalar b=r(estimate)
    quietly _didsuite_cdh y x1 x2 if mod(_n,7)!=0 `wopt', time(time) cluster(state) gvar(g) effects(3) cdhcache(C)
    assert reldif(r(estimate),b)<1e-11
}

// Exact backend batches must reproduce all G point deletions, including
// changing cohort support. The suite still builds its detailed diagnostics.
foreach design in ordinary singleton weighted rank {
    use `fixture', clear
    local wopt
    if "`design'"=="weighted" local wopt [aw=w]
    if "`design'"=="singleton" replace g=0 if inlist(state,2,4)
    if "`design'"=="rank" replace x2=x1
    foreach est in twfe did2s bjs flex {
        capture quietly _didsuite_jk y x1 x2 `wopt', time(time) cluster(state) gvar(g) estimator(`est') datamode(rcs)
        local jkrc=_rc
        if `jkrc' {
            capture quietly _didsuite_eval y x1 x2 `wopt', time(time) cluster(state) gvar(g) estimator(`est') datamode(rcs)
            assert _rc==`jkrc'
            continue
        }
        matrix dels=r(deletions)
        matrix diag=r(deletion_diagnostics)
        assert r(df)==7
        forvalues c=1/8 {
            capture quietly _didsuite_eval y x1 x2 if state!=`c' `wopt', time(time) cluster(state) gvar(g) estimator(`est') datamode(rcs) deletion
            local rc=_rc
            if !`rc' & missing(r(estimate)) local rc=498
            assert diag[`c',3]==`rc'
            if !`rc' assert reldif(dels[`c',1],r(estimate))<1e-10
        }
    }
}

// Incomplete batches fall back without omitting required deletions.
use `fixture', clear
keep if inlist(state,1,5)
foreach est in twfe did2s bjs flex {
    _didsuite_jk y x1 x2, time(time) cluster(state) gvar(g) estimator(`est') datamode(rcs)
    matrix diag=r(deletion_diagnostics)
    assert rowsof(diag)==2
    assert missing(r(se))
    local index=0
    foreach c in 1 5 {
        local ++index
        capture quietly _didsuite_eval y x1 x2 if state!=`c', time(time) cluster(state) gvar(g) estimator(`est') datamode(rcs) deletion
        local rc=_rc
        if !`rc' & missing(r(estimate)) local rc=498
        assert diag[`index',3]==`rc'
    }
}

// One paired assignment pass must equal two separate reference evaluations.
use `fixture', clear
matrix observed=(4,4,6,6,0,0,0,0)
matrix A=(0,4,4,6,6,0,0,0\0,0,4,4,6,6,0,0\0,0,0,4,4,6,6,0)
foreach est in twfe did2s bjs flex csdid stacked cdh undid didint {
    display "PREPARED_RI_MODEL `est'"
    local opts time(time) cluster(state) gvar(g) estimator(`est') datamode(rcs)
    if "`est'"=="csdid" local opts `opts' method(reg)
    if "`est'"=="stacked" local opts `opts' window(-1 2)
    if "`est'"=="cdh" {
        _didsuite_cdh y x1 x2, time(time) cluster(state) gvar(g) prepare(C)
        local opts `opts' cdheffects(3) cdhcache(C)
    }
    quietly _didsuite_eval y x1 x2, `opts'
    scalar full=r(estimate)
    quietly _didsuite_ri y x1 x2, cluster(state) gvar(g) assignments(A) observed(observed) point(full) options(`opts') beta native
    matrix vals=r(statistics)
    matrix codes=r(return_codes)
    local nativeok=(r(native_rc)==0)
    assert r(beta_rc)==0
    if inlist("`est'","undid","didint") assert r(native_rc)==198
    forvalues b=1/3 {
        mata: st_store(.,"g",st_matrix("A")[`b',st_data(.,"state")]')
        quietly _didsuite_eval y x1 x2, `opts'
        assert reldif(vals[`b',1],r(estimate))<1e-10
        assert codes[`b',1]==0
        capture quietly _didsuite_eval y x1 x2, `opts' native
        if !_rc {
            scalar stat=r(estimate)/r(native_se)
            if `nativeok' & !missing(scalar(stat)) assert reldif(vals[`b',2],scalar(stat))<1e-10
        }
    }
    mata: st_store(.,"g",st_matrix("observed")[1,st_data(.,"state")]')
}

// A zero native standard error must leave coefficient inference available.
replace y=0
scalar full=0
_didsuite_ri y, cluster(state) gvar(g) assignments(A) observed(observed) point(full) options(time(time) cluster(state) gvar(g) estimator(cdh) datamode(rcs) cdheffects(3)) beta native
assert r(beta_rc)==0
assert r(beta_p)==1
assert r(native_rc)==498
assert missing(r(native_p))

// Existing nonzero RI limitation remains unchanged.
capture didsuite y, time(time) cluster(state) gvar(g) estimators(cdh) inference(ri_beta) assignments(A) null(.7)
assert _rc==198
display "PREPARED_INFERENCE_TEST_PASS"
