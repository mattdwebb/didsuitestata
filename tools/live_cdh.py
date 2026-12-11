"""Execute an isolated official CDH checkout in licensed Stata; report drift."""
import argparse,csv,json,math,os,subprocess,tempfile
from pathlib import Path
from upstream_compatibility import run_stata,expected_rows,write_json,now

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument('--upstream',type=Path,required=True)
    p.add_argument('--stata',type=Path,required=True)
    p.add_argument('--plus',type=Path,required=True,help='Isolated Stata PLUS containing gtools')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--mode',choices=['pinned','latest'],default='pinned')
    a=p.parse_args(); a.repo=a.repo.resolve(); a.upstream=a.upstream.resolve(); a.output=a.output.resolve(); a.output.mkdir(parents=True,exist_ok=True)
    commit=subprocess.check_output(['git','-C',str(a.upstream),'rev-parse','HEAD'],text=True).strip()
    pin=json.loads((a.repo/'tools/upstream-pins.json').read_text())['upstreams'][0]['commit']
    if a.mode=='pinned' and commit!=pin: raise ValueError('Pinned checkout SHA does not match manifest')
    if subprocess.check_output(['git','-C',str(a.upstream),'diff','HEAD','--name-only'],text=True).strip(): raise ValueError('Upstream checkout has modified tracked files')
    with tempfile.TemporaryDirectory(prefix='didsuite-live-') as td:
        scratch=Path(td); status=scratch/'status.txt'; script=scratch/'run.do'; raw=a.output/'official.csv'
        driver=(a.repo/'tests/generate_cdh_oracle.do').read_text()
        driver=driver.replace('local root "."','local root "."')
        copy=scratch/'oracle.do'; copy.write_text(driver,encoding='utf-8')
        # The official portable driver expects its tests/fixtures cwd. Outputs
        # are redirected into the isolated scratch directory, not the checkout.
        driver=driver.replace('"cdh_generated.dta"',f'"{(scratch/"official.dta").as_posix()}"').replace('"cdh_generated.csv"',f'"{raw.as_posix()}"')
        copy.write_text(driver,encoding='utf-8')
        script.write_text(f'''clear all
set more off
capture set processors 1
sysdir set PLUS "{a.plus.resolve().as_posix()}"
cd "{(a.repo/'tests').as_posix()}"
log using "{(a.output/'official.log').as_posix()}", text replace
capture noisily do "{copy.as_posix()}" "{(a.upstream/'Stata').as_posix()}"
local rc=_rc
capture log close _all
tempname f
file open `f' using "{status.as_posix()}", write replace
file write `f' "`rc'" _n
file close `f'
exit, clear
''',encoding='utf-8')
        run_stata(a.stata,script,scratch,dict(os.environ,STATATMP=str(scratch)))
        rc=status.read_text().strip() if status.exists() else 'NO_COMPLETION_RECORD'
        if rc!='0':
            write_json(a.output/'summary.json',{'status':'EXECUTION_FAILED','stata_rc':rc,'upstream_sha':commit}); return 2
    rows=list(csv.DictReader(raw.open())); expected=expected_rows(a.repo); actual={}; groups={}
    for r in rows:
        group=(r['design'],int(r['adjusted']),int(r['effects'])); deletion=int(r['deletion'])
        for metric in ('estimate','native_se'): actual[('cdh',*group,deletion,metric)]=float(r[metric])
        if deletion: groups.setdefault(group,[]).append(float(r['estimate']))
    for group,values in groups.items():
        if len(values)!=8: raise ValueError('Incomplete upstream deletion group')
        mean=sum(values)/8
        actual[('cdh',*group,0,'jackknife_se')]=math.sqrt(7/8*sum((x-mean)**2 for x in values))
    exp={k:v for k,v in expected.items() if k[0]=='cdh'}
    if actual.keys()!=exp.keys(): raise ValueError('Missing/duplicate official outputs')
    diff=[]
    for k in sorted(exp):
        tolerance=2e-10 if k[-1]=='native_se' else 2e-11
        gap=abs(actual[k]-exp[k]); diff.append({'case':'/'.join(map(str,k)),'pinned_reference':exp[k],'actual_upstream':actual[k],'gap':gap,'tolerance':tolerance,'status':'PASS' if math.isfinite(gap) and gap<=tolerance else 'DRIFT'})
    with (a.output/'numerical_diff.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(diff[0])); w.writeheader(); w.writerows(diff)
    drift=sum(r['status']=='DRIFT' for r in diff)
    write_json(a.output/'summary.json',{'checked_at_utc':now(),'mode':a.mode,'upstream_sha':commit,'pinned_sha':pin,'values':len(diff),'numerical_drift_count':drift,'status':'DRIFT' if drift else 'PASS','maximum_absolute_gap':max(r['gap'] for r in diff)})
    return int(bool(drift))

if __name__=='__main__': raise SystemExit(main())
