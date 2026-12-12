*! didsuite_event 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define didsuite_event, eclass sortpreserve
    version 16
    syntax varlist(numeric min=1) [if] [in] [aw], TIME(varname numeric) ///
        CLuster(varname) GVAR(varname numeric) ESTimator(string) ///
        WINDOW(numlist integer min=2 max=2) [IVAR(varname numeric) DATAMode(string) ///
        CONTROLGroup(string) WEIGHTing(string) COVLag(integer 1) ///
        CITYPE(string) Level(cilevel) SAVing(string) CSV(string) REPLACE]
    if "`estimator'"=="dch" local estimator cdh
    if !inlist("`estimator'","cdh","stacked","lpdid") {
        di as error "UNSUPPORTED: event output is available for cdh, stacked, and lpdid"
        exit 198
    }
    if "`citype'"=="" local citype native
    if !inlist("`citype'","native","jackknife") exit 198
    gettoken lo hi : window
    if `lo'>`hi' | `hi'<0 exit 198
    if "`estimator'"=="cdh" & `lo'!=0 exit 198
    if "`estimator'"=="stacked" & `lo'>-1 exit 198
    if "`estimator'"=="lpdid" & ("`ivar'"=="" | "`weight'"!="" | !inlist("`controlgroup'","","not_yet")) exit 198
    if "`estimator'"!="lpdid" & ("`weighting'"!="" | `covlag'!=1) exit 198
    if !inlist("`weighting'","","reweighted","variance") exit 198
    if !inlist(`covlag',0,1) exit 198
    if "`datamode'"=="" local datamode=cond("`estimator'"=="lpdid","panel","rcs")
    if !inlist("`datamode'","panel","rcs") exit 198
    if "`estimator'"=="lpdid" & "`datamode'"!="panel" exit 198
    if "`datamode'"=="panel" & "`ivar'"=="" exit 198
    marksample use, novarlist
    preserve
    quietly keep if `use'
    foreach v of varlist `varlist' `time' `cluster' `gvar' `ivar' {
        quietly count if missing(`v')
        if r(N)>0 exit 459
    }
    if _N==0 exit 2000
    tempvar cid wt
    quietly egen long `cid'=group(`cluster')
    quietly gen double `wt'=1
    if "`weight'"!="" quietly replace `wt' `exp'
    assert `wt'>0 & !missing(`wt')
    bysort `cid': assert `gvar'==`gvar'[1] & `gvar'>=0
    if "`datamode'"=="panel" {
        quietly isid `ivar' `time'
        bysort `ivar': assert `cid'==`cid'[1]
    }
    quietly levelsof `cid', local(ids)
    local G : word count `ids'
    foreach c of local ids {
        quietly summarize `gvar' if `cid'==`c', meanonly
        local g=r(min)
        if `g'==0 continue
        quietly count if `cid'==`c' & `time'<`g'
        if r(N)==0 exit 459
        quietly count if `cid'==`c' & `time'>=`g'
        if r(N)==0 exit 459
        quietly count if `time'==`g'
        if r(N)==0 exit 459
    }
    local wopt
    if "`weight'"!="" local wopt [aw=`wt']
    local opts time(`time') cluster(`cid') gvar(`gvar') estimator(`estimator') window(`window') datamode(`datamode') covlag(`covlag')
    if "`ivar'"!="" local opts `opts' ivar(`ivar')
    if "`controlgroup'"!="" local opts `opts' controlgroup(`controlgroup')
    if "`weighting'"!="" local opts `opts' weighting(`weighting')
    if "`estimator'"=="cdh" & "`citype'"=="jackknife" {
        tempname cdhcache
        capture quietly _didsuite_cdh `varlist' `wopt', time(`time') cluster(`cid') gvar(`gvar') prepare(`cdhcache')
        if !_rc local opts `opts' cdhcache(`cdhcache')
    }
    quietly _didsuite_event_native `varlist' `wopt', `opts'
    tempname raw events deletions sub vals se critical scale
    matrix `raw'=r(events)
    local H=rowsof(`raw')
    matrix `events'=J(`H',12,.)
    matrix colnames `events'=event_time estimate native_se native_df native_ll native_ul jackknife_se jackknife_df jackknife_ll jackknife_ul n_treated_clusters status
    matrix `deletions'=J(`G',`H',.)
    forvalues j=1/`H' {
        matrix `events'[`j',1]=`raw'[`j',1]
        matrix `events'[`j',2]=`raw'[`j',2]
        matrix `events'[`j',3]=`raw'[`j',3]
        matrix `events'[`j',4]=`raw'[`j',4]
        matrix `events'[`j',11]=`raw'[`j',5]
        matrix `events'[`j',12]=`raw'[`j',6]
        local df=`raw'[`j',4]
        scalar `critical'=invnormal(1-(1-`level'/100)/2)
        if !missing(`df') scalar `critical'=invttail(`df',(1-`level'/100)/2)
        if !missing(`raw'[`j',3]) & `raw'[`j',3]>0 & `raw'[`j',6]==0 {
            matrix `events'[`j',5]=`raw'[`j',2]-scalar(`critical')*`raw'[`j',3]
            matrix `events'[`j',6]=`raw'[`j',2]+scalar(`critical')*`raw'[`j',3]
        }
        else if "`citype'"=="native" & `raw'[`j',6]==0 matrix `events'[`j',12]=2
    }
    if "`citype'"=="jackknife" {
        local i=0
        foreach c of local ids {
            local ++i
            capture quietly _didsuite_event_native `varlist' if `cid'!=`c' `wopt', `opts' point
            if !_rc {
                matrix `sub'=r(events)
                forvalues j=1/`H' {
                    if `sub'[`j',1]!=`raw'[`j',1] exit 498
                    matrix `deletions'[`i',`j']=`sub'[`j',2]
                }
            }
        }
        forvalues j=1/`H' {
            matrix `events'[`j',8]=`G'-1
            if `raw'[`j',6]==3 continue
            if missing(`raw'[`j',2]) continue
            matrix `vals'=`deletions'[1...,`j']
            mata: st_local("complete",strofreal(!hasmissing(st_matrix("`vals'"))))
            if `complete' & `G'>1 {
                mata: st_numscalar("`se'",sqrt((rows(st_matrix("`vals'"))-1)/rows(st_matrix("`vals'"))*sum((st_matrix("`vals'"):-mean(st_matrix("`vals'"))):^2)))
                mata: st_numscalar("`scale'",max((1,abs(st_matrix("`vals'"))')))
                if scalar(`se')>64*c(epsdouble)*scalar(`scale') {
                    matrix `events'[`j',7]=scalar(`se')
                    matrix `events'[`j',9]=`raw'[`j',2]-invttail(`G'-1,(1-`level'/100)/2)*scalar(`se')
                    matrix `events'[`j',10]=`raw'[`j',2]+invttail(`G'-1,(1-`level'/100)/2)*scalar(`se')
                }
                else matrix `events'[`j',12]=2
            }
            else matrix `events'[`j',12]=2
        }
    }
    if "`saving'`csv'"!="" {
        clear
        quietly svmat double `events', names(col)
        generate str12 estimator="`estimator'"
        generate str12 ci_method="`citype'"
        generate double confidence_level=`level'
        generate str28 status_label=cond(status==0,"PASS",cond(status==1,"estimation_failed",cond(status==2,"inference_unavailable","reference_period")))
        if "`saving'"!="" quietly save "`saving'", `replace'
        if "`csv'"!="" quietly export delimited using "`csv'", `replace'
    }
    restore
    ereturn clear
    ereturn matrix event_study=`events'
    if "`citype'"=="jackknife" ereturn matrix event_deletions=`deletions'
    ereturn scalar level=`level'
    ereturn scalar N_clust=`G'
    ereturn local estimator "`estimator'"
    ereturn local ci_method "`citype'"
    ereturn local interval_scope "pointwise, not simultaneous"
    ereturn local cmd "didsuite_event"
    di as text "`estimator' event study: `level'% `citype' pointwise intervals"
    matrix list e(event_study), format(%10.5g)
    di as text "status: 0=PASS; 1=estimation_failed; 2=inference_unavailable; 3=reference_period"
end

program define _didsuite_event_native, rclass
    version 16
    syntax varlist(numeric min=1) [if] [in] [aw], TIME(varname numeric) CLuster(varname numeric) ///
        GVAR(varname numeric) ESTimator(string) WINDOW(numlist integer min=2 max=2) ///
        DATAMode(string) [IVAR(varname numeric) CONTROLGroup(string) WEIGHTing(string) COVLag(integer 1) POINT CDHCACHE(name)]
    marksample use, novarlist
    preserve
    quietly keep if `use'
    gettoken y x : varlist
    gettoken lo hi : window
    tempname raw out
    matrix `out'=J(`hi'-`lo'+1,6,.)
    matrix colnames `out'=event_time estimate native_se native_df n_treated_clusters status
    forvalues h=`lo'/`hi' {
        local j=`h'-`lo'+1
        matrix `out'[`j',1]=`h'
        matrix `out'[`j',6]=1
    }
    local wopt
    if "`weight'"!="" local wopt [aw`exp']
    local mode native
    if "`point'"!="" local mode point
    if "`estimator'"=="cdh" {
        local opt `point'
        if "`cdhcache'"!="" local opt `opt' cdhcache(`cdhcache')
        if "`controlgroup'"!="" local opt `opt' controlgroup(`controlgroup')
        quietly _didsuite_cdh `varlist' `wopt', time(`time') cluster(`cluster') gvar(`gvar') effects(`=`hi'+1') `opt'
        matrix `raw'=r(events)
        quietly levelsof `time', local(periods)
        local step : word 2 of `periods'
        local first : word 1 of `periods'
        local step=`step'-`first'
        quietly levelsof `gvar' if `gvar'>0, local(cohorts)
        forvalues i=1/`=rowsof(`raw')' {
            local h=`raw'[`i',1]
            local j=`h'+1
            matrix `out'[`j',2]=`raw'[`i',2]
            matrix `out'[`j',3]=`raw'[`i',4]
            matrix `out'[`j',6]=0
            local contributors 0
            foreach g of local cohorts {
                local endpoint=`g'+`h'*`step'
                quietly count if `time'==`endpoint' & (`gvar'==0 | (`gvar'>`endpoint' & "`controlgroup'"!="never"))
                if r(N)==0 continue
                quietly levelsof `cluster' if `gvar'==`g' & `time'==`endpoint', local(contributing)
                local n : word count `contributing'
                local contributors=`contributors'+`n'
            }
            matrix `out'[`j',5]=`contributors'
        }
    }
    else if "`estimator'"=="stacked" {
        tempvar cohort wt
        quietly gen double `cohort'=cond(`gvar'==0,.,`gvar')
        local opt
        if "`ivar'"!="" local opt `opt' unit(`ivar')
        if "`x'"!="" local opt `opt' covariates(`x')
        if "`controlgroup'"!="" local opt `opt' controlgroup(`controlgroup')
        if "`weight'"!="" {
            quietly gen double `wt' `exp'
            local opt `opt' weightvar(`wt')
        }
        quietly faststacked `y', time(`time') cluster(`cluster') gvar(`cohort') window(`window') datamode(`datamode') inference(`mode') `opt'
        matrix `raw'=r(event_study)
        local df=r(df)
        local cohorts "`r(cohorts)'"
        forvalues j=1/`=rowsof(`raw')' {
            local h=`raw'[`j',1]
            matrix `out'[`j',2]=`raw'[`j',2]
            matrix `out'[`j',3]=`raw'[`j',3]
            matrix `out'[`j',4]=`df'
            matrix `out'[`j',6]=cond(`h'==-1,3,0)
            local contributors 0
            foreach g of local cohorts {
                quietly levelsof `cluster' if `gvar'==`g' & `time'==`g'+`h', local(contributing)
                local n : word count `contributing'
                local contributors=`contributors'+`n'
            }
            matrix `out'[`j',5]=`contributors'
        }
    }
    else if "`estimator'"=="lpdid" {
        local opt
        if "`x'"!="" local opt covariates(`x')
        if "`weighting'"=="" local weighting reweighted
        * Fit each genuine horizon separately: an unidentified long horizon must
        * not erase identified shorter-horizon estimates through the pooled ATT.
        tempname one
        matrix `raw'=J(`hi'-`lo'+1,5,.)
        forvalues h=`lo'/`hi' {
            local j=`h'-`lo'+1
            matrix `raw'[`j',1]=`h'
            if `h'==-1 {
                matrix `raw'[`j',2]=0
                continue
            }
            local upper=max(0,`h')
            capture quietly fastlpdid `y', unit(`ivar') time(`time') cluster(`cluster') gvar(`gvar') window(`h' `upper') datamode(panel) inference(`mode') weighting(`weighting') covlag(`covlag') `opt'
            if !_rc {
                matrix `one'=e(horizons)
                matrix `raw'[`j',1]=`one'[1,1...]
            }
        }
        quietly xtset `ivar' `time', delta(1)
        tempvar d dt response ok n nt tag
        quietly gen byte `d'=(`gvar'>0 & `time'>=`gvar')
        quietly gen double `dt'=D.`d'
        local xs
        foreach v of local x {
            tempvar z
            if `covlag'==1 quietly gen double `z'=L.`v'
            else quietly gen double `z'=`v'
            local xs `xs' `z'
        }
        forvalues j=1/`=rowsof(`raw')' {
            local h=`raw'[`j',1]
            matrix `out'[`j',2]=`raw'[`j',2]
            matrix `out'[`j',3]=`raw'[`j',3]
            if "`weighting'"=="variance" | "`x'"=="" matrix `out'[`j',4]=`raw'[`j',5]-1
            if `h'==-1 {
                matrix `out'[`j',6]=3
                continue
            }
            if !missing(`raw'[`j',2]) matrix `out'[`j',6]=0
            if `h'<0 quietly gen double `response'=L`=-`h''.`y'-L.`y'
            else if `h'==0 quietly gen double `response'=`y'-L.`y'
            else quietly gen double `response'=F`h'.`y'-L.`y'
            local endpoint=max(0,`h')
            if `endpoint'==0 quietly gen byte `ok'=`dt'==1 | `d'==0
            else quietly gen byte `ok'=`dt'==1 | F`endpoint'.`d'==0
            quietly markout `ok' `response' `dt' `xs' `cluster'
            quietly egen double `n'=total(`ok'), by(`time')
            quietly egen double `nt'=total(`ok'*`dt'), by(`time')
            if "`weighting'"=="reweighted" & "`x'"!="" quietly replace `ok'=0 if `nt'==`n'
            else if "`weighting'"=="reweighted" quietly replace `ok'=0 if `nt'==0 | `nt'==`n'
            else quietly replace `ok'=0 if `n'<=1
            quietly levelsof `cluster' if `ok' & `dt'==1, local(contributing)
            local ntr : word count `contributing'
            matrix `out'[`j',5]=`ntr'
            drop `response' `ok' `n' `nt'
        }
    }
    restore
    return matrix events=`out'
end
