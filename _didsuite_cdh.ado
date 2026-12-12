*! _didsuite_cdh 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define _didsuite_cdh, rclass sortpreserve
    version 16
    syntax varlist(numeric min=1) [if] [in] [aw], TIME(varname numeric) ///
        CLuster(varname numeric) GVAR(varname numeric) [EFFECTS(integer 1) CONTROLGroup(string) POINT PREPARE(name) CDHCACHE(name)]
    if `effects'<1 exit 198
    if "`controlgroup'"=="" local controlgroup not_yet
    if !inlist("`controlgroup'","never","not_yet") exit 198
    marksample use
    tempvar w
    quietly gen double `w'=1 if `use'
    if "`weight'"!="" quietly replace `w' `exp' if `use'
    if "`prepare'"!="" {
        if "`cdhcache'"!="" exit 198
        mata: _ds_cdh_prepare("`varlist'","`time'","`cluster'","`w'","`use'","`prepare'")
        return scalar prepared_cells=rowsof(`prepare')
        exit
    }
    tempname answer events
    if "`cdhcache'"=="" {
        mata: _ds_cdh_run("`varlist'","`time'","`cluster'","`gvar'","`w'","`use'",`effects',("`controlgroup'"=="never"),("`point'"==""),"`answer'","`events'")
    }
    else {
        confirm matrix `cdhcache'
        mata: _ds_cdh_cached("`varlist'","`time'","`cluster'","`gvar'","`w'","`use'",`effects',("`controlgroup'"=="never"),("`point'"==""),"`cdhcache'","`answer'","`events'")
    }
    return scalar estimate=`answer'[1,1]
    return scalar native_se=`answer'[1,2]
    return scalar native_df=.
    return matrix events=`events'
    return local native_method "CDH dynamic group-level analytic normal"
    return local target_label "CDH average total effect (binary absorbing treatment)"
end

mata:
void _ds_cdh_run(string scalar vars, string scalar tv, string scalar gv, string scalar av,
    string scalar wv, string scalar use, real scalar H, real scalar never, real scalar native,
    string scalar out, string scalar evout)
{
    real matrix dat, Y, W, X, XX, inv, centered, theta_score, z, dx, AA, C, DOF, DY, DLX, ev, scores
    real colvector gr, tm, a, wt, groups, times, F, ix, si, ci, pool, xy, theta, dy, adj, res, ww, score, m, masses, ag
    real scalar G,T,K,i,t,h,j,n,ns,nc,mass,sw,cw,factor,est,se,total,step
    dat=st_data(.,tokens(vars),use); gr=st_data(.,gv,use); tm=st_data(.,tv,use)
    a=st_data(.,av,use); wt=st_data(.,wv,use)
    groups=uniqrows(sort(gr,1)); times=uniqrows(sort(tm,1))
    G=rows(groups); T=rows(times); K=cols(dat)-1
    if (T<2) _error(198)
    step=times[2]-times[1]
    if (max(abs(times[2..T]-times[1..T-1]:-step))>1e-10) _error(198)
    Y=W=J(G,T,0); X=J(G*T,K,0); F=J(G,1,T+1)
    for(i=1;i<=G;i++) {
        ix=selectindex(gr:==groups[i])
        if(a[ix[1]]>0) {
            ci=selectindex(times:==a[ix[1]])
            F[i]=ci[1]
        }
        for(t=1;t<=T;t++) {
            ix=selectindex((gr:==groups[i]):&(tm:==times[t]))
            if(!rows(ix)) _error(198)
            W[i,t]=sum(wt[ix]); Y[i,t]=sum(wt[ix]:*dat[ix,1])/W[i,t]
            if(K) X[i+(t-1)*G,.]=colsum(wt[ix]:*dat[ix,2..K+1])/W[i,t]
        }
    }
    _ds_cdh_core(Y,W,X,F,H,never,native,out,evout)
}

void _ds_cdh_core(real matrix Y, real matrix W, real matrix X, real colvector F,
    real scalar H, real scalar never, real scalar native, string scalar out, string scalar evout)
{
    real matrix XX, inv, centered, theta_score, z, dx, AA, C, DOF, DY, DLX, ev, scores
    real colvector ix, si, ci, pool, xy, theta, dy, adj, res, ww, score, m, masses, ag
    real scalar G,T,K,i,t,h,j,n,ns,nc,mass,sw,cw,factor,est,se,total
    G=rows(Y); T=cols(Y); K=cols(X)
    theta=J(K,1,0); theta_score=J(G,K,0)
    if(K) {
        XX=J(K,K,0); xy=J(K,1,0); centered=J(native*G*(T-1),K,0)
        for(t=2;t<=T;t++) {
            ci=selectindex(F:>t); n=rows(ci)
            if(!n) continue
            dx=X[ci:+(t-1)*G,.]-X[ci:+(t-2)*G,.]
            ww=W[ci,t]; z=dx:-colsum(ww:*dx)/sum(ww)
            if(native) centered[ci:+(t-2)*G,.]=z
            XX=XX+quadcross(z,ww,z); xy=xy+quadcross(z,ww,Y[ci,t]-Y[ci,t-1])
        }
        if(rank(XX)!=K) _error(498)
        inv=invsym(XX); theta=inv*xy
        if(native) for(t=2;t<=T;t++) {
            ci=selectindex(F:>t); n=rows(ci)
            if(!n) continue
            ww=W[ci,t]; dy=Y[ci,t]-Y[ci,t-1]
            dx=X[ci:+(t-1)*G,.]-X[ci:+(t-2)*G,.]
            adj=dy-dx*theta
            res=n>=2 ? adj:-sum(ww:*adj)/sum(ww) : dy
            factor=n>=2 ? sqrt(n/(n-1)) : 1
            theta_score[ci,.]=theta_score[ci,.]+(ww:*res:*factor):*centered[ci:+(t-2)*G,.]
        }
        if(native) {
            theta_score=theta_score*inv
            ci=selectindex(F:<3)
            if(rows(ci)) theta_score[ci,.]=J(rows(ci),K,0)
            theta_score=theta_score:-theta'/G
        }
    }
    ev=J(0,4,.); scores=J(G,0,.)
    for(h=1;h<=H;h++) {
        AA=C=DY=J(G,T,0); DOF=J(G,T,1); DLX=J(G*T,K,0); mass=0
        for(t=h+1;t<=T;t++) {
            si=selectindex(F:==t-h+1); ci=selectindex((F:>t):&(!never:|(F:>T)))
            ns=rows(si); nc=rows(ci)
            if(!ns | !nc) continue
            sw=sum(W[si,t]); cw=sum(W[ci,t]); mass=mass+sw
            AA[si,t]=W[si,t]; AA[ci,t]=-sw:*W[ci,t]/cw
            DY[,t]=Y[,t]-Y[,t-h]
            if(K) {
                dx=X[(1::G):+(t-1)*G,.]-X[(1::G):+(t-h-1)*G,.]
                if(native) DLX[(1::G):+(t-1)*G,.]=dx
                DY[,t]=DY[,t]-dx*theta
            }
            if(native) for(j=1;j<=2;j++) {
                ix=j==1 ? si : ci
                pool=rows(ix)>=2 ? ix : (si\ci)
                C[ix,t]=J(rows(ix),1,sum(W[pool,t]:*DY[pool,t])/sum(W[pool,t]))
                DOF[ix,t]=J(rows(ix),1,sqrt(rows(pool)/(rows(pool)-1)))
            }
        }
        if(!mass) continue
        AA=AA/mass; est=sum(AA:*DY); se=.
        if(native) {
            score=rowsum(AA:*DOF:*(DY-C))
            if(K) {
                m=quadcross(vec(AA),DLX)'
                score=score-theta_score*m
            }
            se=sqrt(sum(score:^2)); scores=scores,score
        }
        ev=ev\(h-1,est,mass,se)
    }
    if(!rows(ev)) _error(498)
    masses=ev[,3]; ag=masses/sum(masses)
    est=sum(ag:*ev[,2]); se=.
    if(native) {
        score=scores*ag; se=sqrt(sum(score:^2))
    }
    st_matrix(out,(est,se)); st_matrix(evout,ev)
}

// One call-owned matrix; no global cache or cross-specification reuse.
// Rows are period-major, then dense inference-cluster code. The last columns
// retain an original cluster-row index and cell count for context validation.
void _ds_cdh_prepare(string scalar vars, string scalar tv, string scalar gv,
    string scalar wv, string scalar use, string scalar out)
{
    real matrix dat,cells,ranges
    real colvector gr,tm,wt,groups,times,tc,key,ord,ix,first
    real scalar G,T,K,i,t,j,h,at,step
    string colvector labels
    dat=st_data(.,tokens(vars),use); gr=st_data(.,gv,use)
    tm=st_data(.,tv,use); wt=st_data(.,wv,use)
    groups=uniqrows(sort(gr,1)); times=uniqrows(sort(tm,1))
    G=rows(groups); T=rows(times); K=cols(dat)-1
    // Prepared use is internal to the validated inference sample. Raw calls
    // retain the transparent path for non-dense IDs or arbitrary row subsets.
    if(rows(dat)!=st_nobs() | any(groups:!=(1::G)) | T<2) _error(198)
    step=times[2]-times[1]
    if(max(abs(times[2..T]-times[1..T-1]:-step))>1e-10) _error(198)
    tc=J(rows(tm),1,.)
    for(t=1;t<=T;t++) tc[selectindex(tm:==times[t])]=J(sum(tm:==times[t]),1,t)
    key=(gr:-1)*T+tc
    ord=order((key,(1::rows(key))),(1,2)); ranges=panelsetup(key[ord],1)
    cells=J(G*T,K+6,.); first=J(G,1,.)
    for(h=1;h<=rows(ranges);h++) {
        ix=ord[|ranges[h,1]\ranges[h,2]|]
        i=gr[ix[1]]; t=tc[ix[1]]; at=i+(t-1)*G
        cells[at,1..3]=(i,times[t],sum(wt[ix]))
        cells[at,4..K+4]=colsum(wt[ix]:*dat[ix,.])/cells[at,3]
        cells[at,K+6]=rows(ix); first[i]=min((first[i],min(ix)))
    }
    if(hasmissing(cells[,1..K+4])) _error(198)
    for(t=1;t<=T;t++) cells[(1::G):+(t-1)*G,K+5]=first
    st_matrix(out,cells)
    labels=(gv\tv\"weight_sum"\tokens(vars)'\"source_row"\"cell_count")
    st_matrixcolstripe(out,(J(rows(labels),1,""),labels))
}

void _ds_cdh_cached(string scalar vars, string scalar tv, string scalar gv, string scalar av,
    string scalar wv, string scalar use, real scalar H, real scalar never, real scalar native,
    string scalar cache, string scalar out, string scalar evout)
{
    real matrix cells,Y,W,X
    real colvector mask,gr,a,groups,times,first,active,F,ix,selected,cohort,groupmask
    real scalar G0,G,T,K,i,t,n,valid,step
    string colvector labels
    cells=st_matrix(cache); K=cols(cells)-6
    labels=st_matrixcolstripe(cache)[,2]
    if(K!=cols(tokens(vars))-1 | labels[1]!=gv | labels[2]!=tv |
       any(labels[4..K+4]:!=tokens(vars)')) _error(198)
    groups=uniqrows(sort(cells[,1],1)); G0=rows(groups)
    T=rows(cells)/G0; first=cells[1..G0,K+5]
    mask=st_data(.,use); gr=st_data(.,gv); valid=0
    if(st_nobs()==sum(cells[,K+6]) & max(first)<=st_nobs()) {
        if(all(gr[first]:==groups) & min(gr)>=1 & max(gr)<=G0 & all(gr:==floor(gr))) {
            groupmask=mask[first]
            if(all(mask:==groupmask[gr]) & sum(groupmask)>0) {
                active=selectindex(mask[first]); cohort=st_data(first[active],av)
                valid=1
            }
        }
    }
    if(!valid) {
        // Event-study deletion helpers may physically omit entire clusters.
        // Accept that case only when each retained group keeps its full count.
        selected=selectindex(mask); active=uniqrows(sort(gr[selected],1))
        valid=rows(active)>0 & min(active)>=1 & max(active)<=G0 & all(active:==floor(active))
        if(valid) {
            cohort=J(rows(active),1,.)
            for(i=1;i<=rows(active);i++) {
                ix=selectindex(mask:&(gr:==active[i]))
                if(rows(ix)!=sum(cells[selectindex(cells[,1]:==active[i]),K+6])) valid=0
                if(rows(ix)) cohort[i]=st_data(ix[1],av)
            }
        }
    }
    if(!valid) {
        _ds_cdh_run(vars,tv,gv,av,wv,use,H,never,native,out,evout)
        return
    }
    G=rows(active); times=cells[(1::T):*G0:-G0:+1,2]
    Y=W=J(G,T,0); X=J(G*T,K,0); F=J(G,1,T+1)
    for(t=1;t<=T;t++) {
        ix=active:+(t-1)*G0
        Y[,t]=cells[ix,4]; W[,t]=cells[ix,3]
        if(K) X[(1::G):+(t-1)*G,.]=cells[ix,5..K+4]
    }
    for(i=1;i<=G;i++) if(cohort[i]>0) {
        ix=selectindex(times:==cohort[i]); if(!rows(ix)) _error(198)
        F[i]=ix[1]
    }
    _ds_cdh_core(Y,W,X,F,H,never,native,out,evout)
}
end
