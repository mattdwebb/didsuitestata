*! _didsuite_ri 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define _didsuite_ri, rclass
    version 16
    syntax varlist(numeric min=1) [aw], CLuster(varname numeric) GVAR(varname numeric) ///
        ASSignments(name) OBServed(name) POINT(name) OPTions(string asis) [BETA NATIVE]
    local wopt
    if "`weight'"!="" local wopt [aw`exp']
    local B=rowsof(`assignments')
    tempname vals codes obs den hits ps
    matrix `vals'=J(`B',2,.)
    matrix `codes'=J(`B',2,.)
    matrix `obs'=J(1,2,.)
    matrix `ps'=J(1,2,.)
    matrix colnames `vals'=coefficient native_t
    matrix colnames `codes'=coefficient native_t
    matrix colnames `obs'=coefficient native_t
    local brc=0
    local nrc=0
    matrix `obs'[1,1]=scalar(`point')
    if "`native'"!="" {
        capture quietly _didsuite_eval `varlist' `wopt', `options' native
        local nrc=_rc
        if !`nrc' {
            scalar `den'=r(native_se)
            if missing(scalar(`den')) | scalar(`den')<=0 local nrc=498
            else matrix `obs'[1,2]=scalar(`point')/scalar(`den')
        }
    }
    local nativeok=("`native'"!="" & `nrc'==0)
    local bulk=0
    if "`beta'"!="" & !`nativeok' {
        if strpos(" `options' "," estimator(undid) ") | strpos(" `options' "," estimator(didint) ") {
            capture quietly _didsuite_ri_silo `varlist' `wopt', `options' assignments(`assignments')
            if !_rc {
                tempname raw
                matrix `raw'=r(statistics)
                mata: st_local("bulk",strofreal(rows(st_matrix("`raw'"))==`B' & cols(st_matrix("`raw'"))==1 & !hasmissing(st_matrix("`raw'"))))
                if `bulk' {
                    matrix `vals'[1,1]=`raw'
                    forvalues i=1/`B' {
                        matrix `codes'[`i',1]=0
                    }
                }
            }
        }
    }
    if ("`beta'"!="" | `nativeok') & !`bulk' {
    forvalues i=1/`B' {
        // The suite uses dense cluster codes in the validated inference sample.
        mata: st_store(.,"`gvar'",st_matrix("`assignments'")[`i',st_data(.,"`cluster'")]')
        local evaluated=0
        if `nativeok' {
            capture quietly _didsuite_eval `varlist' `wopt', `options' native
            local rc=_rc
            if !`rc' & missing(r(estimate)) local rc=498
            if !`rc' {
                matrix `vals'[`i',1]=r(estimate)
                local evaluated=1
                scalar `den'=r(native_se)
                if missing(scalar(`den')) | scalar(`den')<=0 local rc=498
                else matrix `vals'[`i',2]=`vals'[`i',1]/scalar(`den')
            }
            matrix `codes'[`i',2]=`rc'
            if `rc' local nrc=`rc'
        }
        // A native-only failure must not remove a valid coefficient draw.
        if "`beta'"!="" {
            local rc=0
            if !`evaluated' {
                capture quietly _didsuite_eval `varlist' `wopt', `options'
                local rc=_rc
                if !`rc' & missing(r(estimate)) local rc=498
                if !`rc' matrix `vals'[`i',1]=r(estimate)
            }
            matrix `codes'[`i',1]=`rc'
            if `rc' local brc=`rc'
        }
    }
    }
    mata: st_store(.,"`gvar'",st_matrix("`observed'")[1,st_data(.,"`cluster'")]')
    foreach j in 1 2 {
        local requested=cond(`j'==1,"`beta'","`native'")
        local rc=cond(`j'==1,`brc',`nrc')
        if "`requested'"!="" & !`rc' {
            mata: st_numscalar("`hits'",sum(abs(st_matrix("`vals'")[,`j']):>=abs(st_matrix("`obs'")[1,`j']):-64*epsilon(1)*rowmax((J(`B',1,1),abs(st_matrix("`vals'")[,`j']),J(`B',1,abs(st_matrix("`obs'")[1,`j']))))))
            matrix `ps'[1,`j']=(1+scalar(`hits'))/(`B'+1)
        }
    }
    return scalar beta_rc=`brc'
    return scalar native_rc=`nrc'
    return scalar beta_p=`ps'[1,1]
    return scalar native_p=`ps'[1,2]
    return matrix statistics=`vals'
    return matrix observed=`obs'
    return matrix return_codes=`codes'
end
