*! _didsuite_ri_silo 0.2.0, 12dec2026, Matthew D. Webb; MIT license
program define _didsuite_ri_silo, rclass
    version 16
    syntax varlist(numeric min=1) [aw], TIME(varname numeric) CLuster(varname numeric) GVAR(varname numeric) ESTimator(string) DATAMode(string) ASSignments(name) [IVAR(varname) COHORTFirst ADOption(string)]
    if !inlist("`estimator'","undid","didint") exit 198
    if "`weight'"!="" {
        tempvar w
        quietly generate double `w' `exp'
        quietly count if `w'!=1
        if r(N)>0 exit 198
    }
    local opt
    if "`ivar'"!="" local opt ivar(`ivar')
    if "`adoption'"!="" local opt `opt' adoption(`adoption')
    quietly suite_`estimator' `varlist', time(`time') cluster(`cluster') gvar(`gvar') datamode(`datamode') inference(ri_beta) assignments(`assignments') `opt' `cohortfirst'
    tempname statistics
    matrix `statistics'=e(ri_statistics)
    return matrix statistics=`statistics'
end
