*! didsuite_diagnostics 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define didsuite_diagnostics
    version 16
    if "`e(cmd)'"!="didsuite" error 301
    di as text "Analysis samples: N, clusters, treated clusters, controls, periods"
    matrix list e(analysis_diagnostics), noheader format(%12.0g)
    di as text "Method codes: `e(status_codes)'"
    matrix list e(method_status), noheader format(%4.0f)
    forvalues i=1/`=e(n_models)' {
        di as text "`e(model`i')': `e(variant`i')'; `e(target`i')'"
        di as text "Declared treatment cohorts: `e(cohorts`i')'; analysis periods: `e(periods`i')'"
    }
    local k : word count `e(models)'
    forvalues i=1/`k' {
        di as text "Deletion diagnostics for analysis sample `i' (cluster indices follow: `e(cluster_order`i')')"
        matrix list e(deletion_diagnostics`i'), noheader format(%10.4g)
    }
    di as text "`e(support_diagnostics)'"
end
