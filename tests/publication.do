version 16
set more off
* Exercise real single- and multi-specification output before the escaping fixture.
import delimited using "../examples/school_policy.csv", clear varnames(1) asdouble
tempfile single actual_multi
quietly didsuite test_score baseline_score, time(year) cluster(school) gvar(first_treat) estimators(cdh) cdheffects(2)
assert colsof(e(results))==17
didsuite_export using "`single'", format(markdown)
quietly didsuite test_score baseline_score, time(year) cluster(school) gvar(first_treat) ///
    specs("adjusted: cdh, cdheffects(2) | bare: cdh, nocovariates cdheffects(2)")
assert rowsof(e(results))==2 & "`e(model1)'"=="adjusted" & "`e(model2)'"=="bare"
didsuite_export using "`actual_multi'", format(latex)
capture program drop _didsuite_publication_fixture
program define _didsuite_publication_fixture, eclass
    version 16
    tempname result
    matrix `result'=(1.25,.2,6.25,.,.001,.3,4.1666667,7,.004,.05,.1,100,8,.858,1.642,.5406,1.9594 \ 2.5,.,.,.,.,.4,6.25,7,.0004,.,.,90,7,.,.,1.554,3.446)
    matrix colnames `result'=estimate native_se native_stat native_df native_p jackknife_se jackknife_t jackknife_df jackknife_p ri_beta_p ri_t_native_p N N_clust native_ci_lower native_ci_upper jackknife_ci_lower jackknife_ci_upper
    matrix rownames `result'=csdid didint
    ereturn clear
    ereturn matrix results=`result'
    ereturn scalar level=95
    ereturn local cmd didsuite
    ereturn local model1 "RA model"
    ereturn local variant1 "CSDID-RA"
    ereturn local target1 "Overall ATT"
    ereturn local status1 "PASS"
    ereturn local model2 "Adjusted"
    ereturn local variant2 "DID-INT"
    ereturn local target2 "Surviving aggregate"
    ereturn local status2 "native_inference_unavailable"
end
_didsuite_publication_fixture
mata: st_global("e(model1)","RA & B_50% {x} # "+char(36)+" "+char(92)+" ~ ^ | <tag> * [q] "+char(96))
mata: st_global("e(target1)","ATT("+char(34)+"cohort"+char(34)+") & weighted_aggregate")
tempfile tex md
didsuite_export using "`tex'", format(latex)
didsuite_export using "`md'", format(markdown)
assert "`e(cmd)'"=="didsuite" & e(results)[1,1]==1.25
capture didsuite_export using "`tex'", format(latex)
assert _rc==602
didsuite_export using "`tex'", format(latex) replace
capture didsuite_export using "`tex'", format(html) replace
assert _rc==198
mata:
string scalar _didsuite_publication_read(string scalar filename)
{
    real scalar fh
    string scalar line,out
    fh=fopen(filename,"r"); out=""
    while((line=fget(fh))!=J(0,0,"")) out=out+line+char(10)
    fclose(fh)
    return(out)
}
bs=char(92)
tex=_didsuite_publication_read(st_local("tex"))
md=_didsuite_publication_read(st_local("md"))
assert(strpos(tex,bs+"toprule")>0)
assert(strpos(tex,bs+"&")>0 & strpos(tex,bs+"_")>0 & strpos(tex,bs+"%")>0)
assert(strpos(tex,bs+"{")>0 & strpos(tex,bs+"#")>0 & strpos(tex,bs+char(36))>0)
assert(strpos(tex,bs+"textbackslash{}")>0 & strpos(tex,bs+"textasciitilde{}")>0 & strpos(tex,bs+"textasciicircum{}")>0)
assert(strpos(md,"&lt;tag&gt;")>0 & strpos(md,bs+"|")>0 & strpos(md,bs+"*")>0)
assert(strpos(md,"CSDID-RA")>0 & strpos(md,"DID-INT")>0)
assert(strpos(tex,"native"+bs+"_inference"+bs+"_unavailable")>0)
assert(strpos(tex,"1.25")>0 & strpos(md,"2.5")>0)
assert(strpos(tex,"0.5406")>0 & strpos(md,"1.9594")>0)
assert(strpos(tex,"N/A")>0 & strpos(md,"N/A")>0)
assert(strpos(tex,"Normal")>0 & strpos(md,"t(7)")>0)
end
display "PASS publication: full stored fields, method/target/variant labels, missing values, escaping, overwrite protection, preserved e()"
