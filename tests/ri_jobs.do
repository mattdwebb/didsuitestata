version 16
clear all
set more off
if "`c(os)'"!="Windows" {
    display "Checkpoint workers are an explicit Windows-only option; serial RI is portable."
    exit
}
set obs 640
generate state=ceil(_n/80)
generate time=mod(ceil(_n/10)-1,8)+1
generate id=(state-1)*10+mod(_n-1,10)+1
generate g=cond(state<=2,4,cond(state<=4,6,0))
generate double x=sin(id*.31+time*.7)
generate double y=state*.1+time*.2+x+cos(id*time*.17)
matrix A=(0,4,4,6,6,0,0,0 \ 0,0,4,4,6,6,0,0 \ 0,0,0,4,4,6,6,0)
tempfile checkpoint
tempfile quietlog progresslog
log using "`quietlog'", text replace name(quiet_capture)
didsuite y x, time(time) cluster(state) gvar(g) estimators(twfe) inference(full) assignments(A)
matrix SERIAL=e(results)
log close quiet_capture
log using "`progresslog'", text replace name(progress_capture)
didsuite y x, time(time) cluster(state) gvar(g) estimators(twfe) inference(full) assignments(A) riworkers(2) richeckpoint("`checkpoint'") riprogress
matrix JOB=e(results)
log close progress_capture
tempname reader
foreach which in quiet progress {
    local messages=0
    file open `reader' using "``which'log'", read text
    file read `reader' line
    while r(eof)==0 {
        if strpos(`"`line'"',"RI chunks completed:")==1 local ++messages
        file read `reader' line
    }
    file close `reader'
    if "`which'"=="quiet" assert `messages'==0
    else assert `messages'>=2
}
mata: assert(mreldif(st_matrix("SERIAL"),st_matrix("JOB"))<1e-12)
didsuite y x, time(time) cluster(state) gvar(g) estimators(twfe) inference(full) assignments(A) riworkers(1) richeckpoint("`checkpoint'") riresume
matrix JOB=e(results)
mata: assert(mreldif(st_matrix("SERIAL"),st_matrix("JOB"))<1e-12)
replace y=y+1
capture didsuite y x, time(time) cluster(state) gvar(g) estimators(twfe) inference(full) assignments(A) richeckpoint("`checkpoint'") riresume
assert _rc==459
replace y=y-1
capture didsuite y x, time(time) cluster(state) gvar(g) estimators(twfe) inference(full) assignments(A) riworkers(9)
assert _rc==198
capture didsuite y x, time(time) cluster(state) gvar(g) estimators(twfe) inference(full) assignments(A) riworkers(2)
assert _rc==198
display "DETERMINISTIC_RI_JOBS_PASS"
