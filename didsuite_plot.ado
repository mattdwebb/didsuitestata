*! didsuite_plot 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define didsuite_plot
    version 16
    syntax [, NAME(name) SAVing(string) EXPORT(string) REPLACE]
    if "`e(cmd)'"!="didsuite_event" {
        di as error "Run didsuite_event before didsuite_plot"
        exit 301
    }
    tempname events
    matrix `events'=e(event_study)
    local citype "`e(ci_method)'"
    local estimator "`e(estimator)'"
    local level=e(level)
    if "`name'"=="" local name didsuite_event
    preserve
    clear
    quietly svmat double `events', names(col)
    local low native_ll
    local high native_ul
    if "`citype'"=="jackknife" {
        local low jackknife_ll
        local high jackknife_ul
    }
    generate str20 contributors="n="+strtrim(string(n_treated_clusters,"%9.0f")) if !missing(n_treated_clusters)
    quietly replace contributors="ref." if status==3
    generate double annotation=cond(missing(`high'),estimate,`high')
    quietly levelsof event_time, local(horizons)
    twoway (rcap `low' `high' event_time, lcolor(navy)) ///
        (connected estimate event_time, mcolor(navy) lcolor(navy) msymbol(O) cmissing(n)) ///
        (scatter annotation event_time, msymbol(none) mlabel(contributors) mlabposition(12) mlabcolor(black) mlabsize(small)), ///
        yline(0,lcolor(gs8) lpattern(dash)) xlabel(`horizons') ///
        xtitle("Periods relative to adoption") ytitle("Estimated treatment effect") ///
        title("`estimator': event-study estimates") ///
        legend(order(2 "Estimate" 1 "`level'% `citype' CI") rows(1) position(6)) ///
        note("Pointwise intervals; n = contributing treated clusters. Reference period is normalized." ///
             "Unavailable intervals are omitted; unsupported horizons remain gaps.",size(small)) ///
        graphregion(color(white)) plotregion(margin(t+8)) name(`name',replace)
    if "`saving'"!="" graph save "`saving'", `replace'
    if "`export'"!="" graph export "`export'", `replace'
    restore
end
