*! didsuite 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define didsuite, eclass
    version 16
    syntax varlist(min=1 numeric) [if] [in] [aw], TIME(varname numeric) CLuster(varname) ///
        [GVAR(varname numeric) TREATment(varname numeric) SPECS(string asis) ///
        INference(string) ASSignments(name) SEED(integer 0) REPS(integer 999) ///
        SAVing(string) CSV(string) FULL DIAGnostics Level(cilevel) RICHECKpoint(string) RIPROGress *]
    if "`inference'"=="" local inference standard
    local hasri=("`inference'"=="full" | strpos("`inference'","ri")>0)
    if `reps'<1 | `seed'<0 exit 198
    marksample base, novarlist
    gettoken y basecov : varlist
    local timing time(`time') cluster(`cluster')
    if "`gvar'"!="" local timing `timing' gvar(`gvar')
    if "`treatment'"!="" local timing `timing' treatment(`treatment')
    local wopt
    tempvar weightvar
    quietly gen double `weightvar'=1
    if "`weight'"!="" {
        local wopt [aw`exp']
        quietly replace `weightvar' `exp' if `base'
    }
    local named=(strtrim(`"`specs'"')!="")
    local specs = subinstr(`"`specs'"',char(34),"",.)
    if !`named' local specs "single: all"
    local remaining `"`specs'"'
    local k=0
    local names
    local cachecount=0
    tempname combined allobs
    tempfile combineddata one
    tempvar union
    quietly gen byte `union'=0
    while strtrim(`"`remaining'"')!="" {
        gettoken spec remaining : remaining, parse("|")
        if strtrim(`"`spec'"')=="|" continue
        gettoken name tail : spec, parse(":")
        local name=strtrim("`name'")
        confirm name `name'
        if `: list name in names' exit 198
        local names `names' `name'
        gettoken colon tail : tail, parse(":")
        if "`colon'"!=":" exit 198
        quietly _didsuite_spec `tail'
        local id "`r(estimator)'"
        local cov "`r(covariates)'"
        if "`r(nocovariates)'"=="" & "`cov'"=="" local cov `basecov'
        local sample "`r(sample)'"
        local specopts `"`r(options)'"'
        local ++k
        tempvar mask`k'
        quietly gen byte `mask`k''=`base'
        if `named' {
            markout `mask`k'' `y' `cov' `time' `cluster' `gvar' `treatment' `weightvar', strok
            if "`sample'"!="" quietly replace `mask`k''=0 if `sample'!=1
        }
        quietly count if `mask`k''
        if r(N)==0 {
            di as error "No observations in specification `name'"
            exit 2000
        }
        quietly replace `union'=1 if `mask`k''
        local shared=0
        local group=0
        local riopt
        if `hasri' {
            if `cachecount'>0 {
                forvalues c=1/`cachecount' {
                    quietly count if `mask`k''!=`cachemask`c''
                    if r(N)==0 & "`id'"=="`cacheid`c''" local group=`c'
                }
            }
            if `group'>0 local shared=1
            else {
                if "`assignments'"!="" & `cachecount'>0 {
                    quietly count if `mask`k''!=`cachemask1'
                    if r(N)>0 {
                        di as error "Supplied RI draws cannot be shared across different analysis samples; use seed()/reps()."
                        exit 198
                    }
                }
                local ++cachecount
                local group=`cachecount'
                local cachemask`group' `mask`k''
                local cacheid`group' `id'
                tempname draws`group'
                if "`assignments'"!="" matrix `draws`group''=`assignments'
                else {
                    quietly _didsuite_assign if `mask`k'', `timing' seed(`=`seed'+`group'-1') reps(`reps')
                    matrix `draws`group''=r(assignments)
                }
            }
            local riopt assignments(`draws`group'')
        }
        local select
        if `named' local select estimators(`id')
        quietly levelsof `time' if `mask`k'', local(periods`k')
        local nperiods`k' : word count `periods`k''
        local checkpointopt
        if "`richeckpoint'"!="" {
            capture mkdir "`richeckpoint'"
            local checkpointopt richeckpoint("`richeckpoint'/`name'")
        }
        local runquiet quietly
        if "`riprogress'"!="" local runquiet noisily
        `runquiet' _didsuite_single `y' `cov' if `mask`k'' `wopt', `timing' `select' ///
            inference(`inference') `riopt' `checkpointopt' `riprogress' `options' `specopts' saving("`one'")
        tempname res`k' del`k' observed`k' diag`k'
        matrix `res`k''=e(results)
        matrix `observed`k''=e(observed_assignment)
        matrix `diag`k''=e(deletion_diagnostics)
        mata: st_local("ntreated",strofreal(sum(st_matrix("`observed`k''"):>0)))
        local ncontrol=colsof(`observed`k'')-`ntreated'
        local cluster_order`k' `"`e(cluster_order)'"'
        capture matrix `del`k''=e(deletions)
        local hasdel`k'=(_rc==0)
        if `named' {
            if rowsof(`res`k'')!=1 exit 198
            matrix rownames `res`k''=`name'
        }
        if `k'==1 matrix `combined'=`res`k''
        else matrix `combined'=`combined' \ `res`k''
        local rigroup`k'=`group'
        preserve
        quietly use "`one'", clear
        gen str32 model=cond(`named',"`name'",estimator)
        quietly replace n_treated_clusters=`ntreated'
        gen double n_control_clusters=`ncontrol'
        gen double n_periods=`nperiods`k''
        gen str244 analysis_periods="`periods`k''"
        gen double ri_group=`group'
        gen byte ri_shared=`shared'
        gen str90 ri_share_reason=cond(!`hasri',"not requested",cond(`shared',"identical analysis sample and cluster/cohort structure","separate deterministic stream for this analysis sample"))
        if `k'>1 quietly append using "`combineddata'"
        quietly save "`combineddata'", replace
        restore
    }
    tempname overlap
    matrix `overlap'=J(`k',`k',.)
    forvalues i=1/`k' {
        forvalues j=1/`k' {
            quietly count if `mask`i'' & `mask`j''
            matrix `overlap'[`i',`j']=r(N)
        }
    }
    matrix rownames `overlap'=`names'
    matrix colnames `overlap'=`names'
    preserve
    quietly use "`combineddata'", clear
    gen long model_order=.
    local i=0
    foreach name of local names {
        local ++i
        if `named' quietly replace model_order=`i' if model=="`name'"
        else quietly replace model_order=_n
    }
    sort model_order
    gen double confidence_level=`level'/100
    gen double native_critical=cond(missing(native_df),invnormal(1-(1-`level'/100)/2),invttail(native_df,(1-`level'/100)/2))
    gen double native_ci_lower=estimate-native_critical*native_se
    gen double native_ci_upper=estimate+native_critical*native_se
    gen double jackknife_ci_lower=estimate-invttail(jackknife_df,(1-`level'/100)/2)*jackknife_se
    gen double jackknife_ci_upper=estimate+invttail(jackknife_df,(1-`level'/100)/2)*jackknife_se
    tempname cis
    quietly mkmat native_ci_lower native_ci_upper jackknife_ci_lower jackknife_ci_upper, matrix(`cis')
    matrix `combined'=`combined',`cis'
    tempname sampleinfo methodstatus
    quietly mkmat point_code native_code jackknife_code ri_beta_code ri_t_native_code, matrix(`methodstatus')
    quietly mkmat nobs nclusters n_treated_clusters n_control_clusters n_periods, matrix(`sampleinfo')
    if "`saving'"!="" quietly save "`saving'", replace
    if "`csv'"!="" quietly export delimited using "`csv'", replace
    di as text _n "DiD Suite: estimates and clustered uncertainty"
    di as text %24s "Model" " " %10s "ATT" " " %10s "Native SE" " " %10s "JK SE" " " %12s "Status"
    forvalues i=1/`=_N' {
        local compact_status=cond(status[`i']=="IDENTIFICATION_FAILURE","FAIL-ID",cond(status[`i']=="NUMERICAL_FAILURE","FAIL-NUM",status[`i']))
        di as text %24s substr(model[`i'],1,24) " " as result %10.4f estimate[`i'] " " %10.4f native_se[`i'] " " %10.4f jackknife_se[`i'] " " as text %12s "`compact_status'"
    }
    if "`full'"!="" {
        list model estimator_variant target_label, noobs abbreviate(24)
        list model native_p jackknife_p ri_beta_p ri_t_native_p, noobs
        list model native_ci_lower native_ci_upper, noobs
        list model jackknife_ci_lower jackknife_ci_upper, noobs
        di as text "`level'% pointwise intervals: native backend reference; jackknife Student t(G-1)."
    }
    if `named' & "`diagnostics'"!="" {
        di as text "Declared analysis samples (backend comparison support can differ):"
        list model nobs nclusters n_treated_clusters n_control_clusters analysis_periods cohorts_used ri_group, noobs abbreviate(20)
    }
    if `named' & `k'>1 {
        local any_difference=0
        forvalues i=2/`k' {
            if `overlap'[1,1]!=`overlap'[1,`i'] | `overlap'[`i',`i']!=`overlap'[1,`i'] {
                di as text "Sample differs for specification `i'; see e(sample_overlap). RI draws use a separate stream."
                local any_difference=1
            }
        }
        if `any_difference' {
            di as text "Analysis samples: N, clusters, treated, controls, periods"
            forvalues i=1/`k' {
                di as text %24s substr(model[`i'],1,24) ": " as result ///
                    %8.0g nobs[`i'] " " %5.0g nclusters[`i'] " " ///
                    %5.0g n_treated_clusters[`i'] " " %5.0g n_control_clusters[`i'] " " %5.0g n_periods[`i']
                di as text "  Cohorts: " cohorts_used[`i'] "; periods: " analysis_periods[`i']
            }
        }
    }
    local rows=_N
    forvalues i=1/`rows' {
        local label`i'=model[`i']
        local family`i'=estimator[`i']
        local variant`i'=estimator_variant[`i']
        local target`i'=target_label[`i']
        local status`i'=status[`i']
        local reason`i'=failure_reason[`i']
        local cohorts`i'=cohorts_used[`i']
        local periodsrow`i'=analysis_periods[`i']
    }
    restore
    ereturn clear
    ereturn post, esample(`union')
    ereturn matrix results=`combined', copy
    ereturn matrix sample_overlap=`overlap', copy
    ereturn matrix analysis_diagnostics=`sampleinfo', copy
    ereturn matrix method_status=`methodstatus', copy
    forvalues i=1/`k' {
        ereturn matrix observed`i'=`observed`i'', copy
        ereturn matrix deletion_diagnostics`i'=`diag`i'', copy
        if `hasdel`i'' ereturn matrix deletions`i'=`del`i'', copy
        if `rigroup`i''>0 ereturn matrix assignments`i'=`draws`rigroup`i''', copy
        ereturn local cluster_order`i' `"`cluster_order`i''"'
        ereturn scalar ri_group`i'=`rigroup`i''
    }
    if `k'==1 {
        ereturn matrix observed_assignment=`observed1', copy
        if `hasdel1' ereturn matrix deletions=`del1', copy
        ereturn local cluster_order `"`cluster_order1'"'
    }
    local families
    forvalues i=1/`rows' {
        ereturn local model`i' "`label`i''"
        ereturn local target`i' `"`target`i''"'
        ereturn local variant`i' `"`variant`i''"'
        ereturn local status`i' "`status`i''"
        ereturn local cohorts`i' "`cohorts`i''"
        ereturn local periods`i' "`periodsrow`i''"
        ereturn local failure`i' `"`reason`i''"'
        local families `families' `family`i''
    }
    ereturn local estimators `families'
    ereturn local models `names'
    ereturn scalar n_models=`rows'
    ereturn scalar level=`level'
    ereturn local cmd "didsuite"
    ereturn local status_codes "0=PASS 1=NOT_REQUESTED 2=NATIVE_UNAVAILABLE 3=UNSUPPORTED 4=IDENTIFICATION_FAILURE 5=NUMERICAL_FAILURE"
    ereturn local support_diagnostics "Cohort loss and backend-reported term counts. Missing support_changed means term support unavailable; weights are recomputed for every valid deletion."
    if "`diagnostics'"!="" didsuite_diagnostics
    ereturn local sample_definition "e(sample) is the union of declared analysis samples; backend comparison support may differ"
end

program define _didsuite_spec, rclass
    version 16
    syntax name(name=estimator) [, COVariates(varlist numeric) NOCOVariates SAMPLE(varname numeric) *]
    if "`covariates'"!="" & "`nocovariates'"!="" exit 198
    return local estimator "`estimator'"
    return local covariates "`covariates'"
    return local nocovariates "`nocovariates'"
    return local sample "`sample'"
    return local options `"`options'"'
end
