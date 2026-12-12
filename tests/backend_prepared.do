version 16
clear all
set more off
set type double
set obs 640
generate state=ceil(_n/80)
generate time=mod(ceil(_n/10)-1,8)+1
generate id=(state-1)*10+mod(_n-1,10)+1
generate g=cond(state<=2,4,cond(state<=4,6,0))
generate x1=sin(id*.31+time*.7)
generate x2=cos(id*.13-time*.4)
generate y=state*.1+time*.2+.8*x1-.4*x2+sin(state*time*.2)+cos(id*time*.17)
tempfile fixture
save `fixture'
foreach design in ordinary singleton {
    foreach estimator in csdid undid didint lpdid stacked {
        use `fixture', clear
        if "`design'"=="singleton" replace g=0 if inlist(state,2,4)
        local opts datamode(rcs)
        if "`estimator'"=="stacked" local opts `opts' window(-1 2)
        if "`estimator'"=="lpdid" local opts datamode(panel) ivar(id) window(0 2)
        quietly _didsuite_jk y x1 x2, time(time) cluster(state) gvar(g) estimator(`estimator') `opts'
        matrix D=r(deletions)
        matrix S=r(deletion_diagnostics)
        assert r(df)==7 & rowsof(D)==8
        local adoption
        if "`estimator'"=="didint" local adoption adoption(staggered)
        forvalues omit=1/8 {
            quietly _didsuite_eval y x1 x2 if state!=`omit', time(time) cluster(state) gvar(g) estimator(`estimator') `opts' `adoption' deletion
            assert reldif(r(estimate),D[`omit',1])<1e-10
            assert S[`omit',3]==0
        }
    }
}
// The prepared RI helper must actually succeed rather than silently falling back.
matrix A=(0,4,4,6,6,0,0,0 \ 0,0,4,4,6,6,0,0 \ 0,0,0,4,4,6,6,0)
foreach estimator in undid didint {
    use `fixture', clear
    quietly _didsuite_ri_silo y x1 x2, time(time) cluster(state) gvar(g) estimator(`estimator') datamode(rcs) assignments(A)
    matrix V=r(statistics)
    assert rowsof(V)==3 & colsof(V)==1
    forvalues draw=1/3 {
        mata: st_store(.,"g",st_matrix("A")[`draw',st_data(.,"state")]')
        quietly _didsuite_eval y x1 x2, time(time) cluster(state) gvar(g) estimator(`estimator') datamode(rcs)
        assert reldif(r(estimate),V[`draw',1])<1e-10
    }
}
display "PREPARED_BACKEND_BATCHES_PASS"
