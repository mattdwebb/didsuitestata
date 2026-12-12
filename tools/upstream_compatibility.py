"""Licensed local compatibility runs and an honest, source-bound hosted gate.

Uses Python's standard library only. Run --help for modes. No license, token,
upstream update, or user-wide Stata package installation is created.
"""
from __future__ import annotations
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import urllib.request


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2)+"\n", encoding="utf-8", newline="\n")


def now():
    return datetime.now(timezone.utc).isoformat()


def sanitize_transcript(text, paths):
    # Stata wraps long paths at the display width, including inside words.
    # Join its continuation lines before replacing complete path prefixes.
    text=re.sub(r"\n> ?", "", text)
    for path,token in sorted(paths,key=lambda item:len(str(item[0])),reverse=True):
        for spelling in {str(path),Path(path).as_posix()}:
            text=re.sub(re.escape(spelling),lambda match:token,text,flags=re.I)
    return text


def source_hashes(root):
    files = set(root.glob("*.ado")) | set(root.glob("*.mata")) | set(root.glob("*.pkg")) | set(root.glob("*.ps1"))
    files |= {root/"estimator-lock.json", root/"tools/upstream-pins.json", root/"tools/upstream_compatibility.py"}
    files |= set((root/"tests").glob("*.do")) | set((root/"tests").glob("*.py")) | set((root/"tests").glob("*.json"))
    files |= set((root/"tests/fixtures").rglob("*.csv")) | set((root/"tests/fixtures").rglob("PROVENANCE.json"))
    files |= {p for p in (root/"tests").glob("*.csv")
              if p.name != "results.csv" and not p.name.endswith("_results.csv")}
    return {p.relative_to(root).as_posix(): sha(p) for p in sorted(files)}


def verify_fixture_hashes(root):
    for path in (root/"tests/fixtures").rglob("PROVENANCE.json"):
        for file, expected in json.loads(path.read_text())["sha256"].items():
            if sha(path.parent/file) != expected:
                raise ValueError(f"Fixture hash mismatch: {path.parent.name}/{file}")


def key(row):
    return (row["family"], row["design"], int(row["adjusted"]), int(row["effects"]), int(row["deletion"]), row["metric"])


def expected_rows(root):
    out = {}
    with (root/"tests/fixtures/cdh/reference.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            for metric in ("estimate", "native_se", "jackknife_se"):
                if metric == "jackknife_se" and int(row["deletion"]) != 0:
                    continue
                k = ("cdh",row["design"],int(row["adjusted"]),int(row["effects"]),int(row["deletion"]),metric)
                out[k] = float(row[metric])
    with (root/"tests/fixtures/didint_common/internal_jackknife.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            if row["ccc"] != "int":
                continue
            for metric in ("estimate", "jackknife_se"):
                if metric == "jackknife_se" and int(row["deletion"]) != 0:
                    continue
                k = ("didint",row["design"],int(row["adjusted"].lower()=="true"),0,int(row["deletion"]),metric)
                out[k] = float(row[metric])
    if len(out) != 422:
        raise ValueError(f"Unexpected oracle schema: {len(out)} values, expected 422")
    return out


def compare(root, result_csv, diff_csv):
    expected = expected_rows(root)
    actual = {}
    with Path(result_csv).open(newline="") as f:
        for row in csv.DictReader(f):
            k = key(row)
            if k in actual:
                raise ValueError(f"Duplicate numerical row: {k}")
            actual[k] = float(row["actual"])
    if set(actual) != set(expected):
        raise ValueError(f"Missing/extra numerical rows: missing={sorted(set(expected)-set(actual))}; extra={sorted(set(actual)-set(expected))}")
    tolerances = json.loads((root/"tools/upstream-pins.json").read_text())["tolerances"]
    rows = []
    for k in sorted(expected):
        gap = abs(actual[k]-expected[k])
        tolerance = tolerances[k[-1]]
        rows.append(dict(zip(("family","design","adjusted","effects","deletion","metric"),k),
                         actual=actual[k],expected=expected[k],absolute_gap=gap,tolerance=tolerance,
                         status="PASS" if math.isfinite(gap) and gap<=tolerance else "MISMATCH"))
    with Path(diff_csv).open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n"); writer.writeheader(); writer.writerows(rows)
    failures=[r for r in rows if r["status"]!="PASS"]
    if failures:
        raise ValueError(f"{len(failures)} numerical mismatches; inspect {diff_csv}: {failures[:3]}")
    return {"values":len(rows),"maximum_absolute_gap":max(r["absolute_gap"] for r in rows),"status":"PASS"}


def validate_backends(root, directory):
    records=[]
    for entry in json.loads((root/"estimator-lock.json").read_text())["estimators"]:
        name=entry["repository"].split("/")[-1]
        checkout=directory/name
        head=subprocess.check_output(["git","-C",str(checkout),"rev-parse","HEAD"],text=True).strip()
        if head!=entry["commit"]:
            raise ValueError(f"Wrong backend commit: {name}: expected {entry['commit']}, got {head}")
        source=checkout/entry.get("subdirectory","")
        files=sorted([*source.glob("*.ado"),*source.glob("*.mata"),*source.glob("*.mlib")])
        tracked=subprocess.check_output(["git","-C",str(checkout),"diff","HEAD","--name-only"],text=True).strip()
        if tracked:
            raise ValueError(f"Modified pinned backend {name}: {tracked}")
        records.append({"repository":entry["repository"],"commit":head,"source_hashes":{p.relative_to(checkout).as_posix():sha(p) for p in files}})
    return records


def run_stata(stata, script, cwd, env):
    if os.name=="nt":
        info=subprocess.STARTUPINFO(); info.dwFlags|=subprocess.STARTF_USESHOWWINDOW; info.wShowWindow=0
        command=[str(stata),"/e","do",str(script)]
        kwargs={"startupinfo":info,"creationflags":subprocess.CREATE_NO_WINDOW}
    else:
        command=[str(stata),"-b","do",str(script)]; kwargs={}
    subprocess.run(command,cwd=cwd,env=env,check=True,timeout=3600,**kwargs)


def licensed_record(args):
    root=args.repo.resolve(); evidence=args.evidence.resolve(); evidence.mkdir(parents=True,exist_ok=True)
    if not args.stata or not args.stata.is_file():
        raise ValueError("LICENSED_EXECUTION_REQUIRED: pass --stata with a licensed executable")
    verify_fixture_hashes(root)
    sources_at_start=source_hashes(root)
    backends=validate_backends(root,args.backends.resolve())
    config=json.loads((root/"tests/release_checks.json").read_text())
    scripts=list(config["tests"])
    if len(scripts)!=len(set(scripts)) or not {"oracle.do","csdid_weighting.do","cdh.do","didint_common.do"}.issubset(scripts):
        raise ValueError("Release suite omits required upstream/regression coverage")
    env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    records=[]
    with tempfile.TemporaryDirectory(prefix="didsuite-compat-") as temp:
        scratch=Path(temp); env["STATATMP"]=str(scratch)
        paths=[root]+[args.backends.resolve()/e["repository"].split("/")[-1]/e.get("subdirectory","") for e in json.loads((root/"estimator-lock.json").read_text())["estimators"]]
        setup="\n".join('adopath ++ "'+p.as_posix()+'"' for p in paths)
        for case in scripts+["UPSTREAM_NUMERICAL_PROBE"]:
            label=re.sub(r"[^A-Za-z0-9_]","_",case)
            status=scratch/(label+".status"); log=scratch/(label+".log")
            if case=="UPSTREAM_NUMERICAL_PROBE":
                body=f'do "{(root/"tests/upstream_probe.do").as_posix()}" "{root.as_posix()}" "{(evidence/"actual.csv").as_posix()}"'
            else:
                original=(root/"tests"/case).read_text(encoding="utf-8-sig")
                original=re.sub(r"(?im)^\s*exit,\s*clear\s*$","",original)
                copy=scratch/(label+".do"); copy.write_text(original,encoding="utf-8",newline="\n")
                body=f'do "{copy.as_posix()}"'
            launch=scratch/"launch.do"
            launch.write_text(f'''version 16
clear all
set more off
set linesize 255
capture set processors 1
{setup}
cd "{(root/"tests").as_posix()}"
log using "{log.as_posix()}", text replace name(compatibility_evidence)
display "LICENSED_STATA_VERSION=" c(stata_version)
capture noisily {body}
local rc=_rc
capture log close _all
tempname f
file open `f' using "{status.as_posix()}", write replace
file write `f' "`rc'" _n
file close `f'
exit, clear
''',encoding="utf-8",newline="\n")
            run_stata(args.stata,launch,scratch,env)
            rc=status.read_text().strip() if status.exists() else "NO_COMPLETION_RECORD"
            text=log.read_text(errors="replace") if log.exists() else "No transcript was produced."
            paths=[(root,"$REPO"),(args.backends.resolve(),"$BACKENDS"),
                   (scratch,"$SCRATCH"),(evidence,"$EVIDENCE"),
                   (args.stata.resolve().parent,"$STATA_HOME"),(Path.home(),"$USER_HOME")]
            if os.name=="nt":
                paths.append((Path(os.environ.get("SYSTEMDRIVE","C:")+"/ado"),"$USER_ADO"))
            text=sanitize_transcript(text,paths)
            output=evidence/"logs"/(label+".log"); output.parent.mkdir(exist_ok=True)
            output.write_text(text,encoding="utf-8",newline="\n")
            records.append({"test":case,"stata_rc":rc,"log":output.relative_to(evidence).as_posix(),"log_sha256":sha(output)})
            print(case,rc,flush=True)
            if rc!="0":
                write_json(evidence/"failed-run.json",{"tests":records,"status":"FAIL"})
                raise ValueError(f"Stata test failed: {case}; rc={rc}")
    # Match the repository's LF policy before hashing Stata's Windows export.
    actual_path=evidence/"actual.csv"
    actual_path.write_bytes(actual_path.read_bytes().replace(b"\r\n",b"\n"))
    numerical=compare(root,actual_path,evidence/"numerical_diff.csv")
    sources_at_end=source_hashes(root)
    if sources_at_end!=sources_at_start:
        changed=sorted(k for k in set(sources_at_start)|set(sources_at_end)
                       if sources_at_start.get(k)!=sources_at_end.get(k))
        raise ValueError("Source changed during licensed execution; rerun record on a stable checkout: "+", ".join(changed))
    record={"schema_version":1,"recorded_at_utc":now(),"status":"PASS","engine":"licensed Stata local execution",
            "source_hashes":sources_at_start,"backends":backends,"tests":records,"numerical":numerical,
            "actual_sha256":sha(evidence/"actual.csv"),"coverage":json.loads((root/"tools/upstream-pins.json").read_text())}
    write_json(evidence/"record.json",record)
    verify(root,evidence)


def verify(root,evidence):
    verify_fixture_hashes(root)
    record=json.loads((evidence/"record.json").read_text())
    current=source_hashes(root)
    if current!=record["source_hashes"]:
        changed=sorted(k for k in set(current)|set(record["source_hashes"]) if current.get(k)!=record["source_hashes"].get(k))
        raise ValueError("STALE_LICENSED_EVIDENCE: rerun record after changes to: "+", ".join(changed))
    locked={e["repository"]:e["commit"] for e in json.loads((root/"estimator-lock.json").read_text())["estimators"]}
    if {e["repository"]:e["commit"] for e in record["backends"]}!=locked:
        raise ValueError("Backend evidence does not match current lock")
    required=set(json.loads((root/"tests/release_checks.json").read_text())["tests"]+["UPSTREAM_NUMERICAL_PROBE"])
    if len(record["tests"])!=len(required) or {x["test"] for x in record["tests"]}!=required:
        raise ValueError("Incomplete licensed test evidence")
    for test in record["tests"]:
        if test["stata_rc"]!="0" or sha(evidence/test["log"])!=test["log_sha256"]:
            raise ValueError("Failed or changed transcript: "+test["test"])
    if sha(evidence/"actual.csv")!=record["actual_sha256"]:
        raise ValueError("Changed licensed numerical results")
    with tempfile.TemporaryDirectory(prefix="didsuite-diff-") as scratch:
        result=compare(root,evidence/"actual.csv",Path(scratch)/"diff.csv")
    print(json.dumps({"status":"PASS","check":"source-bound licensed evidence and pinned numerical reference gate","numeric":result,"tests":len(required),"live_stata_in_this_gate":False}))


def latest(args):
    pins=json.loads((args.repo/"tools/upstream-pins.json").read_text())
    results=[]
    for pin in pins["upstreams"]:
        url=f'https://api.github.com/repos/{pin["repository"]}/commits/{pin["branch"]}'
        headers={"Accept":"application/vnd.github+json","User-Agent":"didsuitestata-compatibility"}
        token=os.environ.get("GITHUB_TOKEN")
        if token: headers["Authorization"]="Bearer "+token
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers=headers),timeout=30) as response:
                commit=json.load(response)["sha"]
            results.append({"family":pin["family"],"repository":pin["repository"],"pinned":pin["commit"],"latest":commit,
                            "source_status":"UNCHANGED" if commit==pin["commit"] else "UPSTREAM_CHANGED",
                            "numerical_status":"NOT_EXECUTED_LICENSED_OR_UPSTREAM_RUNTIME_REQUIRED",
                            "next_step":"Freeze this exact SHA in an isolated checkout; run live-cdh for CDH or the pinned Julia oracle driver for DID-INT; review numeric diff before changing pins."})
        except Exception as exc:
            results.append({"family":pin["family"],"source_status":"FETCH_FAILED","error":str(exc),"numerical_status":"NOT_EXECUTED"})
    write_json(args.output,{"checked_at_utc":now(),"mode":"nonblocking_latest_source_monitor","numerical_validation_passed":False,"upstreams":results})
    print(json.dumps(results,indent=2))
    return int(any(x["source_status"]=="FETCH_FAILED" for x in results))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["record","verify","latest"])
    parser.add_argument("--repo",type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument("--evidence",type=Path)
    parser.add_argument("--stata",type=Path,default=Path(os.environ["STATA_EXE"]) if os.environ.get("STATA_EXE") else None)
    parser.add_argument("--backends",type=Path)
    parser.add_argument("--output",type=Path,default=Path("latest-upstream.json"))
    args=parser.parse_args(); args.repo=args.repo.resolve()
    args.evidence=args.evidence or args.repo/"validation/upstream"
    if args.mode=="record":
        if args.backends is None: parser.error("record requires --backends containing the pinned sibling checkouts")
        licensed_record(args)
    elif args.mode=="verify": verify(args.repo,args.evidence)
    else: return latest(args)
    return 0


if __name__=="__main__":
    try: sys.exit(main())
    except Exception as exc:
        print(f"COMPATIBILITY_FAILED: {exc}",file=sys.stderr); sys.exit(1)
