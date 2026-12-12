*! _didsuite_ri_request 0.2.0, 12dec2026, Matthew D. Webb; MIT license
program define _didsuite_ri_request, rclass
    version 16
    syntax varlist(numeric min=1) [aw], TIME(varname numeric) CLuster(varname numeric) GVAR(varname numeric) ESTimator(string) ///
        ASSignments(name) OBServed(name) POINT(name) CHECKPOINT(string) PREPARED(string) [RESUME BETA NATIVE ///
        IVAR(varname) DATAMode(string) WINDOW(numlist integer min=2 max=2) METHOD(string) CONTROLGroup(string) ///
        COHORTFirst AGGWeights(string) ORIGINALCS CDHEffects(integer 0) ADOption(string) CDHCACHE(name) LPCACHE(name) STACKCACHE(name)]
    if "`originalcs'"!="" {
        di as error "RI jobs do not support the external original CSDID backend; use the default serial command."
        exit 198
    }
    tempvar w unit
    quietly generate double `w'=1
    if "`weight'"!="" quietly replace `w' `exp'
    quietly generate double `unit'=0
    if "`ivar'"!="" {
        drop `unit'
        quietly egen long `unit'=group(`ivar')
    }
    local canonical _ds_y
    gettoken y x : varlist
    local i=0
    foreach v of local x {
        local ++i
        local canonical `canonical' _ds_x`i'
    }
    local canonical `canonical' _ds_time _ds_cluster _ds_cohort _ds_unit _ds_weight
    local opts time(_ds_time) cluster(_ds_cluster) gvar(_ds_cohort) estimator(`estimator') datamode(`datamode')
    if "`ivar'"!="" local opts `opts' ivar(_ds_unit)
    if "`window'"!="" local opts `opts' window(`window')
    if "`method'"!="" local opts `opts' method(`method')
    if "`controlgroup'"!="" local opts `opts' controlgroup(`controlgroup')
    if "`aggweights'"!="" local opts `opts' aggweights(`aggweights')
    if "`adoption'"!="" local opts `opts' adoption(`adoption')
    if "`estimator'"=="cdh" local opts `opts' cdheffects(`cdheffects')
    local opts `opts' `cohortfirst'
    local files didsuite.ado _didsuite_single.ado _didsuite_eval.ado _didsuite_ri.ado _didsuite_ri_silo.ado _didsuite_ri_worker.ado _didsuite_ri_io.mata _didsuite_ri_request.ado _didsuite_ri_jobs.ado didsuite_ri_jobs.ps1
    if inlist("`estimator'","twfe","did2s","bjs","flex") local files `files' fast`estimator'.ado fast`estimator'.mata
    if inlist("`estimator'","undid","didint") local files `files' suite_`estimator'.ado
    if "`estimator'"=="csdid" local files `files' fastcsdid.ado _didsuite_csdid_comparison.ado
    if "`estimator'"=="cdh" local files `files' _didsuite_cdh.ado
    if "`estimator'"=="lpdid" local files `files' fastlpdid.ado _fastlpdid_prepare.ado _fastlpdid_cached.ado fastlpdid_prepared.mata
    if "`estimator'"=="stacked" local files `files' faststacked.ado _faststacked_prepare.ado _faststacked_cached.ado faststacked_prepared.mata
    local paths
    foreach f of local files {
        quietly findfile `f'
        local paths `"`paths'`r(fn)'|"'
    }
    capture mata: _dsj_io_version()
    if _rc {
        quietly findfile _didsuite_ri_io.mata
        quietly run "`r(fn)'"
    }
    local engine "`c(stata_version)' `c(flavor)' `c(os)' `c(machine_type)'"
    mata: _dsj_create(st_local("checkpoint"),st_local("varlist")+" "+st_local("time")+" "+st_local("cluster")+" "+st_local("gvar")+" `unit' `w'",st_local("canonical"),"`assignments'","`observed'","`point'",strtrim(st_local("opts")),strtrim("`beta' `native'"),st_local("files"),st_local("paths"),"`resume'"!="",st_local("engine"),st_local("prepared"))
end
