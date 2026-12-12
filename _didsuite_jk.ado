*! _didsuite_jk 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define _didsuite_jk, rclass
    version 16
    syntax varlist(min=1 numeric) [aw], TIME(varname numeric) CLuster(varname numeric) ///
        GVAR(varname numeric) ESTimator(string) [IVAR(varname) DATAMode(string) ///
        WINDOW(numlist integer min=2 max=2) METHOD(string) CONTROLGroup(string) AGGWeights(string) COHORTFirst ORIGINALCS CDHEffects(integer 0) CDHCACHE(name) LPCACHE(name) STACKCACHE(name)]
    local wopt
    if "`weight'"!="" local wopt "[aw`exp']"
    local opts time(`time') cluster(`cluster') gvar(`gvar') estimator(`estimator') datamode(`datamode')
    if "`ivar'"!="" local opts `opts' ivar(`ivar')
    if "`window'"!="" local opts `opts' window(`window')
    if "`method'"!="" local opts `opts' method(`method')
    if "`controlgroup'"!="" local opts `opts' controlgroup(`controlgroup')
    if "`aggweights'"!="" local opts `opts' aggweights(`aggweights')
    if "`lpcache'"!="" local opts `opts' lpcache(`lpcache')
    if "`stackcache'"!="" local opts `opts' stackcache(`stackcache')
    if "`cdhcache'"!="" local opts `opts' cdhcache(`cdhcache')
    local opts `opts' `cohortfirst' `originalcs'
    if "`estimator'"=="cdh" local opts `opts' cdheffects(`cdheffects')
    if "`estimator'"=="didint" {
        quietly levelsof `gvar' if `gvar'>0, local(didintcohorts)
        local ncohorts : word count `didintcohorts'
        local adoption=cond(`ncohorts'==1,"common","staggered")
        local opts `opts' adoption(`adoption')
    }
    quietly levelsof `cluster', local(ids)
    local G : word count `ids'
    if `G'<2 exit 498
    tempname dels full scale diag
    quietly _didsuite_eval `varlist' `wopt', `opts'
    scalar `full'=r(estimate)
    local fullterms=r(cells_used)
    quietly levelsof `gvar' if `gvar'>0, local(fullcohorts)
    matrix `diag'=J(`G',9,.)
    matrix colnames `diag'=cluster_index estimate return_code cohorts_removed full_terms remaining_terms support_changed weights_recomputed controls_removed
    matrix `dels'=J(`G',1,.)
    // Successful exact backend batches retain every deletion. On any failure
    // or incomplete vector, use the transparent loop for its full diagnostics.
    local batch=0
    local batchterms=0
    if inlist("`estimator'","twfe","did2s","bjs","flex") {
        local unitopt
        if "`ivar'"!="" local unitopt ivar(`ivar')
        capture quietly fast`estimator' `varlist' `wopt', time(`time') cluster(`cluster') gvar(`gvar') datamode(`datamode') inference(jackknife) `unitopt'
        if !_rc {
            tempname candidate
            capture matrix `candidate'=e(deletions)
            if !_rc {
                mata: st_matrix("`candidate'",vec(st_matrix("`candidate'")))
                mata: st_local("batch",strofreal(rows(st_matrix("`candidate'"))==`G' & !hasmissing(st_matrix("`candidate'"))))
                if `batch' matrix `dels'=`candidate'
            }
        }
    }
    if inlist("`estimator'","undid","didint") {
        local unitopt
        if "`ivar'"!="" local unitopt ivar(`ivar')
        if "`estimator'"=="didint" local unitopt `unitopt' adoption(`adoption')
        capture quietly suite_`estimator' `varlist', time(`time') cluster(`cluster') gvar(`gvar') datamode(`datamode') inference(jackknife) `unitopt' `cohortfirst'
        if !_rc {
            tempname candidate support
            matrix `candidate'=e(delete_estimates)
            matrix `support'=e(deletion_support)
            mata: st_local("batch",strofreal(rows(st_matrix("`candidate'"))==`G' & !hasmissing(st_matrix("`candidate'")) & rows(st_matrix("`support'"))==`G' & cols(st_matrix("`support'"))==5))
            if `batch' {
                matrix `dels'=`candidate'
                local batchterms=1
            }
        }
    }
    if "`estimator'"=="csdid" & "`originalcs'"=="" & "`aggweights'"!="comparison" & "`datamode'"=="rcs" {
        tempname supportlong support cells csM csD csS
        local csmethod `method'
        if "`csmethod'"=="" | "`csmethod'"=="dripw" local csmethod dr
        if "`csmethod'"=="ra" local csmethod reg
        if "`csmethod'"=="stdipw" local csmethod ipw
        local cscontrol `controlgroup'
        if "`cscontrol'"=="" local cscontrol never
        tempvar csw
        quietly generate double `csw'=1
        if "`weight'"!="" quietly replace `csw' `exp'
        gettoken csy csx : varlist
        capture findfile fastcsdid.ado
        if !_rc {
            local csfile "`r(fn)'"
            mata: st_local("cshelper",strofreal(findexternal("fcs_delete_support()")!=NULL))
            if !`cshelper' {
                capture program drop fastcsdid
                capture mata: mata drop fcs_*()
                quietly run "`csfile'"
            }
            capture mata: `csM'=`csD'=`csS'=J(0,0,.); fcs_delete_support(st_data(.,"`csy' `time' `gvar' `cluster' `csw' `csx'"),"`csmethod'","`cscontrol'",0,.,`csM',"changing",`csD',`csS')
            if !_rc {
                mata: st_matrix("`support'",`csD'); st_matrix("`supportlong'",`csS')
                mata: st_local("batch",strofreal(rows(`csD')==`G' & cols(`csD')==5 & all(`csD'[,3]:==0) & !hasmissing(`csD'[,2])))
                if `batch' {
                    mata: st_matrix("`dels'",`csD'[,2])
                    local batchterms=2
                }
                mata: mata drop `csM' `csD' `csS'
            }
        }
    }
    local i=0
    foreach c of local ids {
        local ++i
        quietly levelsof `gvar' if `gvar'>0 & `cluster'!=`c', local(leftcohorts)
        local removed : list fullcohorts - leftcohorts
        local nr : word count `removed'
        quietly count if `cluster'==`c' & `gvar'==0
        local controlremoved=(r(N)>0)
        local rc=0
        local remain=.
        if `batchterms'==1 local remain=`support'[`i',4]
        if `batchterms'==2 local remain=`support'[`i',5]
        if !`batch' {
            capture quietly _didsuite_eval `varlist' if `cluster'!=`c' `wopt', `opts' deletion
            local rc=_rc
            if !`rc' & missing(r(estimate)) local rc=498
            if !`rc' {
                matrix `dels'[`i',1]=r(estimate)
                local remain=r(cells_used)
            }
        }
        local changed=.
        if !missing(`fullterms',`remain') local changed=(`fullterms'!=`remain')
        if `nr'>0 local changed=1
        if `batchterms'==2 local changed=`support'[`i',4]
        if `batchterms'==1 local changed=`support'[`i',5]
        matrix `diag'[`i',1]=(`i',`dels'[`i',1],`rc',`nr',`fullterms',`remain',`changed',(`rc'==0),`controlremoved')
    }
    tempname se
    mata: st_numscalar("`se'",sqrt((rows(st_matrix("`dels'"))-1)/rows(st_matrix("`dels'"))*sum((st_matrix("`dels'"):-mean(st_matrix("`dels'"))):^2)))
    mata: st_numscalar("`scale'",max((1,abs(st_numscalar("`full'")),max(abs(st_matrix("`dels'"))))))
    mata: st_local("incomplete",strofreal(any(st_matrix("`dels'"):>=.)))
    if `incomplete' | missing(scalar(`se')) | scalar(`se')<=64*2.220446049250313e-16*scalar(`scale') scalar `se'=.
    return scalar se=scalar(`se')
    return scalar df=`G'-1
    return matrix deletions=`dels'
    return matrix deletion_diagnostics=`diag'
end
