version 16
mata:
struct _dsj_request {
    real matrix data, assignments, observed
    real scalar point
    string rowvector names, meta
    string matrix source
}
string scalar _dsj_bytes(string scalar fn)
{
    real scalar f
    string scalar out
    string matrix piece
    f=fopen(fn,"r"); out=""
    do {
        piece=fread(f,1048576)
        if(length(piece)) out=out+piece
    } while(length(piece))
    fclose(f); return(out)
}
void _dsj_write_request(string scalar fn,struct _dsj_request scalar R)
{
    real scalar f
    f=fopen(fn,"w")
    fputmatrix(f,R.data); fputmatrix(f,R.assignments); fputmatrix(f,R.observed)
    fputmatrix(f,R.point); fputmatrix(f,R.names); fputmatrix(f,R.meta); fputmatrix(f,R.source)
    fclose(f)
}
struct _dsj_request scalar _dsj_read_request(string scalar fn)
{
    struct _dsj_request scalar R
    real scalar f
    f=fopen(fn,"r")
    R.data=fgetmatrix(f); R.assignments=fgetmatrix(f); R.observed=fgetmatrix(f)
    R.point=fgetmatrix(f); R.names=fgetmatrix(f); R.meta=fgetmatrix(f); R.source=fgetmatrix(f)
    fclose(f); return(R)
}
real scalar _dsj_equal(transmorphic matrix a,transmorphic matrix b)
{
    if(rows(a)!=rows(b) | cols(a)!=cols(b)) return(0)
    return(all(a:==b))
}
void _dsj_create(string scalar directory,string scalar datavars,string scalar canonical,
    string scalar assignments,string scalar observed,string scalar point,string scalar opts,
    string scalar modes,string scalar sourcefiles,string scalar sourcepaths,real scalar resume,
    string scalar engine,string scalar prepared)
{
    struct _dsj_request scalar R,Q
    real scalar i,f
    string rowvector files,paths
    R.data=st_data(.,tokens(datavars)); R.names=tokens(canonical)
    R.assignments=st_matrix(assignments); R.observed=st_matrix(observed); R.point=st_numscalar(point)
    R.meta=("DIDSUITE_RI_JOB_1",opts,modes,engine,"25")
    files=tokens(sourcefiles); paths=tokens(sourcepaths,"|")
    paths=select(paths,paths:!="|")
    if(cols(files)!=cols(paths)) _error(3498)
    R.source=J(cols(files),2,"")
    for(i=1;i<=cols(files);i++) R.source[i,]=(files[i],_dsj_bytes(paths[i]))
    if(fileexists(directory+"/request.bin")) {
        if(!resume) {
            errprintf("RI checkpoint exists; riresume is required.\n"); _error(602)
        }
        Q=_dsj_read_request(directory+"/request.bin")
        if(!_dsj_equal(R.data,Q.data) | !_dsj_equal(R.names,Q.names) |
            !_dsj_equal(R.assignments,Q.assignments) | !_dsj_equal(R.observed,Q.observed) |
            !_dsj_equal(R.point,Q.point) | !_dsj_equal(R.meta,Q.meta) |
            !_dsj_equal(R.source,Q.source)) {
            errprintf("RI checkpoint identity differs: data, draws, options, engine, or source.\n")
            if(!_dsj_equal(R.data,Q.data)) errprintf("Changed: analysis data or row order.\n")
            if(!_dsj_equal(R.names,Q.names)) errprintf("Changed: analysis variable layout.\n")
            if(!_dsj_equal(R.assignments,Q.assignments) | !_dsj_equal(R.observed,Q.observed)) errprintf("Changed: treatment assignments.\n")
            if(!_dsj_equal(R.point,Q.point)) errprintf("Changed: observed point estimate.\n")
            if(!_dsj_equal(R.meta,Q.meta)) errprintf("Changed: estimation options, requested statistics, or engine.\n")
            if(!_dsj_equal(R.source,Q.source)) errprintf("Changed: estimator or inference source.\n")
            _error(459)
        }
    }
    else {
        if(resume) {
            errprintf("No existing RI checkpoint to resume.\n"); _error(601)
        }
    }
    _dsj_write_request(prepared+"/request.bin",R)
    for(i=1;i<=rows(R.source);i++) {
        f=fopen(prepared+"/source/"+R.source[i,1],"w")
        fwrite(f,R.source[i,2]); fclose(f)
    }
}
void _dsj_load(string scalar directory)
{
    struct _dsj_request scalar R
    R=_dsj_read_request(directory+"/request.bin")
    st_addobs(rows(R.data)); st_addvar(J(1,cols(R.data),"double"),R.names)
    st_store(.,R.names,R.data)
    st_matrix("DSJ_ASSIGNMENTS",R.assignments); st_matrix("DSJ_OBSERVED",R.observed)
    st_numscalar("DSJ_POINT",R.point)
    st_local("joboptions",R.meta[2]); st_local("jobmodes",R.meta[3])
    st_local("jobB",strofreal(rows(R.assignments))); st_local("jobsize",R.meta[5])
    st_local("jobvars",invtokens(select(R.names,(substr(R.names,1,5):=="_ds_y") :| (substr(R.names,1,5):=="_ds_x"))))
}
void _dsj_chunk_write(string scalar directory,real scalar chunk,real scalar lo,real scalar hi,
    string scalar assignments,string scalar statistics,string scalar codes,string scalar observed,
    real scalar brc,real scalar nrc)
{
    real scalar f
    string scalar stem,digest
    stem=directory+"/chunk"+sprintf("%06.0f",chunk)
    digest=strtrim(subinstr(subinstr(_dsj_bytes(directory+"/request.sha256"),char(13),""),char(10),""))
    f=fopen(stem+".tmp","w")
    fputmatrix(f,digest); fputmatrix(f,(lo,hi)); fputmatrix(f,st_matrix(assignments))
    fputmatrix(f,st_matrix(statistics)); fputmatrix(f,st_matrix(codes)); fputmatrix(f,st_matrix(observed))
    fputmatrix(f,(brc,nrc)); fclose(f)
    f=fopen(stem+".ready","w"); fput(f,digest); fput(f,strofreal(chunk)); fclose(f)
}
real scalar _dsj_completed(string scalar directory,real scalar chunks)
{
    real scalar i,n
    n=0
    for(i=1;i<=chunks;i++) n=n+fileexists(directory+"/chunk"+sprintf("%06.0f",i)+".bin")
    return(n)
}
void _dsj_collect(string scalar directory,string scalar valname,string scalar codename,
    string scalar obsname,string scalar psname)
{
    struct _dsj_request scalar R
    real scalar B,i,lo,hi,f,brc,nrc,hits,j,k
    real matrix vals,codes,obs,v,c,o,range,a,rc,ps
    string scalar digest,got,stem
    R=_dsj_read_request(directory+"/request.bin"); B=rows(R.assignments)
    digest=strtrim(subinstr(subinstr(_dsj_bytes(directory+"/request.sha256"),char(13),""),char(10),""))
    vals=codes=J(B,2,.); obs=J(1,2,.); brc=nrc=0
    for(i=1;i<=ceil(B/25);i++) {
        lo=(i-1)*25+1; hi=min((i*25,B)); stem=directory+"/chunk"+sprintf("%06.0f",i)+".bin"
        f=fopen(stem,"r"); got=fgetmatrix(f); range=fgetmatrix(f); a=fgetmatrix(f)
        v=fgetmatrix(f); c=fgetmatrix(f); o=fgetmatrix(f); rc=fgetmatrix(f); fclose(f)
        if(got!=digest | !_dsj_equal(range,(lo,hi)) | !_dsj_equal(a,R.assignments[lo..hi,]) |
            rows(v)!=hi-lo+1 | cols(v)!=2 | rows(c)!=hi-lo+1 | cols(c)!=2 |
            rows(o)!=1 | cols(o)!=2 | rows(rc)!=1 | cols(rc)!=2) _error(459)
        for(j=1;j<=2;j++) {
            if(strpos(" "+R.meta[3]+" ",j==1 ? " beta " : " native ")) {
                if(any((c[,j]:==0):&(v[,j]:>=.))) _error(459)
                if(!rc[j] & (any(c[,j]:!=0) | o[j]>=.)) _error(459)
                if(any(select(c[,j],c[,j]:<.):<0) | any(select(c[,j],c[,j]:<.):!=floor(select(c[,j],c[,j]:<.)))) _error(459)
            }
        }
        if(i==1) obs=o
        else if(!_dsj_equal(obs,o)) _error(459)
        vals[lo..hi,]=v; codes[lo..hi,]=c
        if(rc[1]) brc=rc[1]
        if(rc[2]) nrc=rc[2]
    }
    ps=J(1,2,.)
    for(j=1;j<=2;j++) {
        k=j==1 ? brc : nrc
        if(strpos(" "+R.meta[3]+" ",j==1 ? " beta " : " native ") & !k) {
            hits=sum(abs(vals[,j]):>=abs(obs[j]):-64*epsilon(1)*rowmax((J(B,1,1),abs(vals[,j]),J(B,1,abs(obs[j])))))
            ps[j]=(1+hits)/(B+1)
        }
    }
    st_matrix(valname,vals); st_matrix(codename,codes); st_matrix(obsname,obs); st_matrix(psname,ps)
    st_local("jobbrc",strofreal(brc)); st_local("jobnrc",strofreal(nrc))
}
real scalar _dsj_io_version() return(1)
end
