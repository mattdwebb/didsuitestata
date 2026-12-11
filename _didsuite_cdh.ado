*! _didsuite_cdh 0.2.0, 11dec2026, Matthew D. Webb; MIT license
program define _didsuite_cdh, rclass sortpreserve
    version 16
    syntax varlist(numeric min=1) [if] [in] [aw], TIME(varname numeric) ///
        CLuster(varname numeric) GVAR(varname numeric) [EFFECTS(integer 1) CONTROLGroup(string)]
    if `effects'<1 exit 198
    if "`controlgroup'"=="" local controlgroup not_yet
    if !inlist("`controlgroup'","never","not_yet") exit 198
    marksample use
    tempvar w
    quietly gen double `w'=1 if `use'
    if "`weight'"!="" quietly replace `w' `exp' if `use'
    tempname answer events
    mata: _ds_cdh_run("`varlist'","`time'","`cluster'","`gvar'","`w'","`use'",`effects',("`controlgroup'"=="never"),"`answer'","`events'")
    return scalar estimate=`answer'[1,1]
    return scalar native_se=`answer'[1,2]
    return scalar native_df=.
    return matrix events=`events'
    return local native_method "CDH dynamic group-level analytic normal"
    return local target_label "CDH average total effect (binary absorbing treatment)"
end

mata:
void _ds_cdh_run(string scalar vars, string scalar tv, string scalar gv, string scalar av,
    string scalar wv, string scalar use, real scalar H, real scalar never,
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
    theta=J(K,1,0); theta_score=J(G,K,0)
    if(K) {
        XX=J(K,K,0); xy=J(K,1,0); centered=J(G*(T-1),K,0)
        for(t=2;t<=T;t++) {
            ci=selectindex(F:>t); n=rows(ci)
            if(!n) continue
            dx=X[ci:+(t-1)*G,.]-X[ci:+(t-2)*G,.]
            ww=W[ci,t]; z=dx:-colsum(ww:*dx)/sum(ww)
            centered[ci:+(t-2)*G,.]=z
            XX=XX+quadcross(z,ww,z); xy=xy+quadcross(z,ww,Y[ci,t]-Y[ci,t-1])
        }
        if(rank(XX)!=K) _error(498)
        inv=invsym(XX); theta=inv*xy
        for(t=2;t<=T;t++) {
            ci=selectindex(F:>t); n=rows(ci)
            if(!n) continue
            ww=W[ci,t]; dy=Y[ci,t]-Y[ci,t-1]
            dx=X[ci:+(t-1)*G,.]-X[ci:+(t-2)*G,.]
            adj=dy-dx*theta
            res=n>=2 ? adj:-sum(ww:*adj)/sum(ww) : dy
            factor=n>=2 ? sqrt(n/(n-1)) : 1
            theta_score[ci,.]=theta_score[ci,.]+(ww:*res:*factor):*centered[ci:+(t-2)*G,.]
        }
        theta_score=theta_score*inv
        ci=selectindex(F:<3)
        if(rows(ci)) theta_score[ci,.]=J(rows(ci),K,0)
        theta_score=theta_score:-theta'/G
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
                DLX[(1::G):+(t-1)*G,.]=dx; DY[,t]=DY[,t]-dx*theta
            }
            for(j=1;j<=2;j++) {
                ix=j==1 ? si : ci
                pool=rows(ix)>=2 ? ix : (si\ci)
                C[ix,t]=J(rows(ix),1,sum(W[pool,t]:*DY[pool,t])/sum(W[pool,t]))
                DOF[ix,t]=J(rows(ix),1,sqrt(rows(pool)/(rows(pool)-1)))
            }
        }
        if(!mass) continue
        AA=AA/mass; est=sum(AA:*DY); score=rowsum(AA:*DOF:*(DY-C))
        if(K) {
            m=quadcross(vec(AA),DLX)'
            score=score-theta_score*m
        }
        se=sqrt(sum(score:^2)); ev=ev\(h-1,est,mass,se); scores=scores,score
    }
    if(!rows(ev)) _error(498)
    masses=ev[,3]; ag=masses/sum(masses)
    est=sum(ag:*ev[,2]); score=scores*ag; se=sqrt(sum(score:^2))
    st_matrix(out,(est,se)); st_matrix(evout,ev)
}
end
