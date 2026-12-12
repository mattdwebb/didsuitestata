*! _didsuite_ri_worker 0.2.0, 12dec2026, Matthew D. Webb; MIT license
program define _didsuite_ri_worker
    version 16
    syntax, CHECKPOINT(string) WORKER(integer) WORKERS(integer)
    quietly findfile _didsuite_ri_io.mata
    quietly run "`r(fn)'"
    clear
    mata: _dsj_load(st_local("checkpoint"))
    // Call-owned primitives are rebuilt once in each worker; treatment-dependent
    // control sets, nuisance models, scores, and weights remain draw-specific.
    local jobwindow
    if regexm("`joboptions'","window\(([-0-9 ]+)\)") local jobwindow=regexs(1)
    if strpos("`joboptions'","estimator(cdh)") {
        capture quietly _didsuite_cdh `jobvars' [aw=_ds_weight], time(_ds_time) cluster(_ds_cluster) gvar(_ds_cohort) prepare(DSJ_CACHE)
        if !_rc local joboptions `joboptions' cdhcache(DSJ_CACHE)
    }
    if strpos("`joboptions'","estimator(lpdid)") & strpos("`joboptions'","datamode(panel)") & "`jobwindow'"!="" {
        capture quietly _fastlpdid_prepare `jobvars', unit(_ds_unit) time(_ds_time) cluster(_ds_cluster) window(`jobwindow') cache(DSJ_CACHE)
        if !_rc local joboptions `joboptions' lpcache(DSJ_CACHE)
    }
    if strpos("`joboptions'","estimator(stacked)") & strpos("`joboptions'","datamode(rcs)") {
        capture quietly _faststacked_prepare `jobvars' [aw=_ds_weight], time(_ds_time) cluster(_ds_cluster) cache(DSJ_CACHE)
        if !_rc local joboptions `joboptions' stackcache(DSJ_CACHE)
    }
    local chunks=ceil(`jobB'/`jobsize')
    tempname draws vals codes obs
    forvalues chunk=`worker'(`workers')`chunks' {
        local digits : display %06.0f `chunk'
        capture confirm file "`checkpoint'/chunk`digits'.bin"
        if !_rc continue
        local lo=(`chunk'-1)*`jobsize'+1
        local hi=min(`chunk'*`jobsize',`jobB')
        matrix `draws'=DSJ_ASSIGNMENTS[`lo'..`hi',1...]
        quietly _didsuite_ri `jobvars' [aw=_ds_weight], cluster(_ds_cluster) gvar(_ds_cohort) assignments(`draws') observed(DSJ_OBSERVED) point(DSJ_POINT) options(`joboptions') `jobmodes'
        matrix `vals'=r(statistics)
        matrix `codes'=r(return_codes)
        matrix `obs'=r(observed)
        local brc=r(beta_rc)
        local nrc=r(native_rc)
        mata: _dsj_chunk_write(st_local("checkpoint"),`chunk',`lo',`hi',"`draws'","`vals'","`codes'","`obs'",`brc',`nrc')
    }
end
