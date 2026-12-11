*! _didsuite_assign 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define _didsuite_assign, rclass
    version 16
    syntax [if], TIME(varname numeric) CLuster(varname) [GVAR(varname numeric) TREATment(varname numeric) SEED(integer 0) REPS(integer 999)]
    marksample use
    preserve
    quietly keep if `use'
    tempvar cc gg
    quietly egen long `cc'=group(`cluster')
    if "`gvar'"!="" quietly gen double `gg'=`gvar'
    else {
        if "`treatment'"=="" exit 198
        quietly bysort `cc': egen double `gg'=min(cond(`treatment'==1,`time',.))
        quietly replace `gg'=0 if missing(`gg')
    }
    bysort `cc': assert `gg'==`gg'[1]
    quietly by `cc': keep if _n==1
    sort `cc'
    tempname observed draws
    quietly mkmat `gg', matrix(`observed')
    local oldstate=c(rngstate)
    quietly set seed `seed'
    capture mata: _ds_draw("`observed'","`draws'",`reps')
    local rc=_rc
    quietly set rngstate `oldstate'
    restore
    if `rc' exit `rc'
    return matrix assignments=`draws'
end
mata:
void _ds_draw(string scalar obs,string scalar out,real scalar requested) {
    real colvector a,u,b
    real matrix draws
    real scalar logspace,i,n,B,k,attempt
    a=st_matrix(obs); n=rows(a); u=uniqrows(sort(a,1))
    logspace=lngamma(n+1)
    for(i=1;i<=rows(u);i++) logspace=logspace-lngamma(sum(a:==u[i])+1)
    B=requested
    if(logspace<ln(requested+2)) B=min((requested,round(exp(logspace))-1))
    if(B<1) _error(498)
    draws=J(B,n,.); k=0; attempt=0
    while(k<B) {
        attempt++
        if(attempt>10000000) _error(498)
        b=a[order(runiform(n,1),1)]
        if(all(b:==a)) continue
        if(k>0) {
            if(any(rowsum(draws[|1,1\k,n|]:==b'):==n)) continue
        }
        k++; draws[k,]=b'
    }
    st_matrix(out,draws)
}
end
