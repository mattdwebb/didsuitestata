*! _didsuite_ri_jobs 0.2.0, 12dec2026, Matthew D. Webb; MIT license
program define _didsuite_ri_jobs, rclass
    version 16
    syntax varlist(numeric min=1) [aw], CLuster(varname numeric) GVAR(varname numeric) ///
        ASSignments(name) OBServed(name) POINT(name) OPTions(string asis) CHECKPOINT(string) ///
        [WORKERS(integer 1) RESUME PROGRESS BETA NATIVE]
    if "`c(os)'"!="Windows" | !inrange(`workers',1,8) exit 198
    if strpos(`"`checkpoint'"',char(34)) | strpos(`"`checkpoint'"',char(10)) | strpos(`"`checkpoint'"',"|") exit 198
    local checkpoint=subinstr(`"`checkpoint'"',"\","/",.)
    if substr("`checkpoint'",2,1)!=":" local checkpoint "`c(pwd)'/`checkpoint'"
    capture mkdir "`checkpoint'"
    tempfile staging
    local stagebase "`staging'"
    local stageindex=0
    mata: st_local("stageexists",strofreal(direxists(st_local("staging"))))
    while `stageexists' {
        local ++stageindex
        local staging "`stagebase'_`stageindex'"
        mata: st_local("stageexists",strofreal(direxists(st_local("staging"))))
    }
    quietly mkdir "`staging'"
    quietly mkdir "`staging'/source"
    local wopt
    if "`weight'"!="" local wopt [aw`exp']
    quietly _didsuite_ri_request `varlist' `wopt', `options' assignments(`assignments') observed(`observed') point(`point') checkpoint("`checkpoint'") prepared("`staging'") `resume' `beta' `native'
    local edition
    if c(SE) local edition SE
    if c(MP) local edition MP
    local stataexe "`c(sysdir_stata)'Stata`edition'-64.exe"
    confirm file "`stataexe'"
    tempname f
    forvalues k=1/`workers' {
        file open `f' using "`staging'/worker`k'.do", write text replace
        file write `f' "version 16" _n "clear all" _n "set more off" _n "capture log close _all" _n
        file write `f' `"adopath ++ "`checkpoint'/source""' _n
        file write `f' `"log using "`checkpoint'/worker`k'_details.log", text replace"' _n
        file write `f' `"capture noisily _didsuite_ri_worker, checkpoint("`checkpoint'") worker(`k') workers(`workers')"' _n
        file write `f' "local worker_rc=" "_rc" _n
        file write `f' `"file open finish using "`checkpoint'/worker`k'.status", write text replace"' _n
        file write `f' "if " (char(96)) "worker_rc" (char(39)) "==0 file write finish " (char(34)) "SUCCESS" (char(34)) " _n" _n
        file write `f' "else file write finish " (char(34)) "FAILED " (char(96)) "worker_rc" (char(39)) (char(34)) " _n" _n
        file write `f' "file close finish" _n "log close" _n "exit, clear" _n
        file close `f'
    }
    tempfile status
    quietly findfile didsuite_ri_jobs.ps1
    local supervisor "`r(fn)'"
    local resumeopt
    if "`resume'"!="" local resumeopt -Resume
    winexec powershell.exe -NoProfile -WindowStyle Hidden -ExecutionPolicy Bypass -File "`supervisor'" -Checkpoint "`checkpoint'" -StataExe "`stataexe'" -Workers `workers' -StatusFile "`status'" -PreparedDirectory "`staging'" `resumeopt'
    local chunks=ceil(rowsof(`assignments')/25)
    local printed=-1
    capture noisily {
        capture confirm file "`status'"
        while _rc {
            if "`progress'"!="" {
                mata: st_local("completed",strofreal(_dsj_completed(st_local("checkpoint"),`chunks')))
                noisily if `completed'!=`printed' display as text "RI chunks completed: `completed'/`chunks' (`workers' workers)"
                local printed=`completed'
            }
            sleep 250
            capture confirm file "`status'"
        }
    }
    local waitingrc=_rc
    if `waitingrc' {
        file open `f' using "`checkpoint'/cancel.flag", write text replace
        file write `f' "CANCEL" _n
        file close `f'
        exit `waitingrc'
    }
    file open `f' using "`status'", read text
    file read `f' result
    file close `f'
    if strtrim("`result'")!="SUCCESS" {
        di as error `"RI workers failed; completed chunks are retained. `result'"'
        exit 603
    }
    tempname vals codes obs ps
    mata: _dsj_collect(st_local("checkpoint"),"`vals'","`codes'","`obs'","`ps'")
    noisily if "`progress'"!="" display as text "RI chunks completed: `chunks'/`chunks' (`workers' workers)"
    return scalar beta_rc=`jobbrc'
    return scalar native_rc=`jobnrc'
    return scalar beta_p=`ps'[1,1]
    return scalar native_p=`ps'[1,2]
    return matrix statistics=`vals'
    return matrix return_codes=`codes'
    return matrix observed=`obs'
end
