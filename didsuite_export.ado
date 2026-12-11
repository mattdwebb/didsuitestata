*! didsuite_export 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define didsuite_export
    version 16
    syntax using/, FORMAT(string) [REPLACE]
    if "`e(cmd)'"!="didsuite" exit 301
    if !inlist("`format'","latex","markdown") exit 198
    confirm matrix e(results)
    if "`replace'"=="" confirm new file `"`using'"'
    mata: _didsuite_export_write(st_local("using"),st_local("format"))
    di as text "DiD Suite results exported as `format': " `"`using'"'
end

mata:
string scalar _didsuite_export_escape(string scalar value, string scalar kind)
{
    real scalar i
    string scalar out, c, bs
    out=""; bs=char(92)
    for(i=1;i<=strlen(value);i++) {
        c=substr(value,i,1)
        if(c==char(10) | c==char(13)) {
            out=out+" "
            continue
        }
        if(kind=="latex") {
            if(c==bs) out=out+bs+"textbackslash{}"
            else if(strpos("&%$#_{}",c)) out=out+bs+c
            else if(c=="~") out=out+bs+"textasciitilde{}"
            else if(c=="^") out=out+bs+"textasciicircum{}"
            else out=out+c
        }
        else {
            if(c=="&") out=out+"&amp;"
            else if(c=="<") out=out+"&lt;"
            else if(c==">") out=out+"&gt;"
            else if(strpos(bs+"|*_`[]",c)) out=out+bs+c
            else out=out+c
        }
    }
    return(out)
}

real scalar _didsuite_export_col(string matrix names, string scalar name)
{
    real colvector found
    found=selectindex(names[,2]:==name)
    return(rows(found) ? found[1] : .)
}

string scalar _didsuite_export_num(real scalar value)
{
    string scalar out
    if(missing(value)) return("N/A")
    out=strtrim(strofreal(value,"%16.9g"))
    if(substr(out,1,1)==".") out="0"+out
    if(substr(out,1,2)=="-.") out="-0"+substr(out,2,.)
    return(out)
}

string scalar _didsuite_export_value(real matrix x, string matrix names, real scalar row, string scalar col)
{
    real scalar j
    j=_didsuite_export_col(names,col)
    return(missing(j) ? "N/A" : _didsuite_export_num(x[row,j]))
}

string scalar _didsuite_export_meta(real scalar i, string scalar key, string scalar fallback)
{
    string scalar value
    value=st_global("e("+key+strofreal(i)+")")
    return(strlen(value) ? value : fallback)
}

void _didsuite_export_write(string scalar filename, string scalar format)
{
    real scalar fh,i,j,k,dfcol,secol,level
    real matrix x
    string matrix names,rownames, table
    string scalar model,target,variant,status,att,bs,sep,row,reference,label,leveltext
    bs=char(92); x=st_matrix("e(results)"); names=st_matrixcolstripe("e(results)")
    rownames=st_matrixrowstripe("e(results)")
    if(st_local("replace")=="replace") unlink(filename)
    fh=fopen(filename,"w")
    level=st_numscalar("e(level)")
    leveltext=missing(level) ? "Confidence intervals as stored" : _didsuite_export_num(level)+"% confidence intervals"
    if(format=="latex") {
        fput(fh,"% Requires the booktabs package. Pointwise confidence intervals.")
        fput(fh,"% Numeric values and interval endpoints are exported without recomputation.")
    }
    else {
        fput(fh,"# DiD Suite results")
        fput(fh,"")
    }
    for(i=1;i<=rows(x);i++) {
        model=_didsuite_export_meta(i,"model",rownames[i,2])
        variant=_didsuite_export_meta(i,"variant",rownames[i,2])
        target=_didsuite_export_meta(i,"target","Not recorded")
        status=_didsuite_export_meta(i,"status","Not recorded")
        att=_didsuite_export_value(x,names,i,"estimate")
        table=J(4,6,"N/A")
        table[1,1]="Native clustered"; table[2,1]="Cluster jackknife"
        table[3,1]="Coefficient RI"; table[4,1]="Native-studentized RI"
        table[1,2]=_didsuite_export_value(x,names,i,"native_se")
        table[1,3]=_didsuite_export_value(x,names,i,"native_ci_lower")
        table[1,4]=_didsuite_export_value(x,names,i,"native_ci_upper")
        table[1,5]=_didsuite_export_value(x,names,i,"native_p")
        table[2,2]=_didsuite_export_value(x,names,i,"jackknife_se")
        table[2,3]=_didsuite_export_value(x,names,i,"jackknife_ci_lower")
        table[2,4]=_didsuite_export_value(x,names,i,"jackknife_ci_upper")
        table[2,5]=_didsuite_export_value(x,names,i,"jackknife_p")
        table[3,5]=_didsuite_export_value(x,names,i,"ri_beta_p")
        table[4,5]=_didsuite_export_value(x,names,i,"ri_t_native_p")
        dfcol=_didsuite_export_col(names,"native_df")
        secol=_didsuite_export_col(names,"native_se")
        if(!missing(secol) & !missing(x[i,secol])) {
            if(missing(dfcol)) table[1,6]="Not recorded"
            else table[1,6]=missing(x[i,dfcol]) ? "Normal" : "t("+_didsuite_export_num(x[i,dfcol])+")"
        }
        dfcol=_didsuite_export_col(names,"jackknife_df")
        secol=_didsuite_export_col(names,"jackknife_se")
        if(!missing(dfcol) & !missing(secol) & !missing(x[i,secol]) & !missing(x[i,dfcol])) table[2,6]="t("+_didsuite_export_num(x[i,dfcol])+")"
        if(table[3,5]!="N/A") table[3,6]="Reassignment"
        if(table[4,5]!="N/A") table[4,6]="Reassignment"
        label="Model: "+model+"; variant: "+variant+"; ATT = "+att
        if(format=="latex") {
            fput(fh,bs+"noindent")
            fput(fh,bs+"begin{tabular}{lrrrrl}")
            fput(fh,bs+"toprule")
            fput(fh,bs+"multicolumn{6}{l}{"+bs+"parbox{0.95"+bs+"linewidth}{"+bs+"textbf{"+_didsuite_export_escape(label,format)+"}}} "+bs+bs)
            fput(fh,bs+"multicolumn{6}{l}{"+bs+"parbox{0.95"+bs+"linewidth}{Target: "+_didsuite_export_escape(target,format)+"}} "+bs+bs)
            fput(fh,bs+"multicolumn{6}{l}{"+bs+"parbox{0.95"+bs+"linewidth}{Status: "+_didsuite_export_escape(status,format)+"; "+_didsuite_export_escape(leveltext,format)+"}} "+bs+bs)
            fput(fh,bs+"midrule")
            fput(fh,"Method & SE & CI lower & CI upper & p-value & Reference "+bs+bs)
            fput(fh,bs+"midrule")
            for(j=1;j<=rows(table);j++) {
                row=""
                for(k=1;k<=cols(table);k++) row=row+(k==1 ? "" : " & ")+_didsuite_export_escape(table[j,k],format)
                fput(fh,row+" "+bs+bs)
            }
            fput(fh,bs+"bottomrule")
            fput(fh,bs+"end{tabular}")
            fput(fh,bs+"par"+bs+"smallskip")
            fput(fh,"Observations: "+_didsuite_export_value(x,names,i,"N")+"; inference clusters: "+_didsuite_export_value(x,names,i,"N_clust")+". "+bs+"par"+bs+"medskip")
        }
        else {
            fput(fh,"## "+_didsuite_export_escape(model,format))
            fput(fh,"")
            fput(fh,"Variant: "+_didsuite_export_escape(variant,format)+". ATT: **"+att+"**.")
            fput(fh,"")
            fput(fh,"Target: "+_didsuite_export_escape(target,format)+".")
            fput(fh,"")
            fput(fh,"Status: "+_didsuite_export_escape(status,format)+". "+_didsuite_export_escape(leveltext,format)+".")
            fput(fh,"")
            fput(fh,"| Method | SE | CI lower | CI upper | p-value | Reference |")
            fput(fh,"|---|---:|---:|---:|---:|---|")
            for(j=1;j<=rows(table);j++) {
                row="|"
                for(k=1;k<=cols(table);k++) row=row+" "+_didsuite_export_escape(table[j,k],format)+" |"
                fput(fh,row)
            }
            fput(fh,"")
            fput(fh,"Observations: "+_didsuite_export_value(x,names,i,"N")+"; inference clusters: "+_didsuite_export_value(x,names,i,"N_clust")+".")
        }
        fput(fh,"")
    }
    label="N/A means unavailable or not requested. Intervals are pointwise. Estimator targets may differ; compare the target labels."
    fput(fh,_didsuite_export_escape(label,format))
    fclose(fh)
}
end
