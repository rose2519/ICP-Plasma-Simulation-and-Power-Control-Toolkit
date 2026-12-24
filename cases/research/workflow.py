"""Background tools for ICP run registration, capture, and numerical checks."""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import os
import time
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
MONITOR_COLUMNS = ("step","P_rf_W","P_aux_W","P_tot_app_W","Tmax_K","I_act_A",
                   "qmax_Wm3","xq_mm","rq_mm","inlet_kg_s","mass_gap_kg_s")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def relative(path):
    return path.resolve().relative_to(ROOT).as_posix()


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def safe_component(value):
    if not re.fullmatch(r"[A-Za-z0-9_-]+", value):
        raise ValueError(f"Invalid ASCII identifier: {value}")
    return value


def git(*args):
    return subprocess.check_output(["git","--no-optional-locks",*args],cwd=ROOT,
                                   text=True,encoding="utf8",errors="replace").strip()


def new_run(args):
    study, number = map(safe_component, (args.study,args.number))
    folder = ROOT/"v2"/"experiments"/study/number
    relative(folder)
    if not str(folder).isascii() or folder.exists():
        raise ValueError("Expected a new ASCII run folder")
    record = read_json(HERE/"manifest.template.json")
    record.update(run_id=f"V2-{study}-{number}",study=study,title=args.title,
                  parent_run=args.parent,parent_checkpoint=args.parent_checkpoint,
                  folder=relative(folder))
    record["code"]["base_commit"] = git("rev-parse","HEAD")
    folder.mkdir(parents=True)
    (folder/"manifest.json").write_text(json.dumps(record,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    return record


def inspect_run(args):
    folder = (ROOT/args.folder).resolve()
    relative(folder)
    if not str(folder).isascii():
        raise ValueError("Run folder contains non-ASCII characters")
    stem = safe_component(args.stem)
    case, data = (folder/f"{stem}.{suffix}.h5" for suffix in ("cas","dat"))
    files = [case,data]
    for name in ("main_udf.c","air_property_0_1atm.c","readback.json","commits.csv","balances.jsonl","data/profile-index.json"):
        path=folder/name
        if path.is_file():
            files.append(path)
    datasets=[]
    local_index=folder/"data/profile-index.json"
    if local_index.is_file():
        for descriptor in read_json(local_index):
            if not isinstance(descriptor,dict):
                raise ValueError("Expected profile descriptors in data/profile-index.json")
            path=(folder/descriptor["path"]).resolve()
            if not path.is_relative_to(folder):
                raise ValueError("Profile data must stay in its own run")
            if path.suffix.lower()!=".csv":
                raise ValueError("Profile dataset must be CSV")
            with path.open(encoding="utf-8-sig",newline="") as stream:
                rows=csv.DictReader(stream)
                for row in rows:
                    if not all(math.isfinite(float(row[descriptor[k]])) for k in ("x","y")):
                        raise ValueError(f"Bad profile sample: {path.name}")
                if rows.line_num<2:
                    raise ValueError(f"No profile sample: {path.name}")
            datasets.append({**descriptor,"path":relative(path)})
            files.append(path)
    fingerprints={relative(p):digest(p) for p in files}
    record={"folder":relative(folder),"stem":stem,"sha256":fingerprints,
            "readback":read_json(folder/"readback.json") if (folder/"readback.json").is_file() else None,
            "native":None,"checkpoint_monitor":None,"last_monitor":None,"datasets":datasets}
    balance=folder/"balances.jsonl"
    if balance.is_file():
        with balance.open(encoding="utf-8-sig") as stream:
            rows=[json.loads(line) for line in stream if line.strip()]
        matches=[row for row in rows if row.get("stem")==stem]
        if args.balance_timestamp:
            matches=[row for row in matches if row.get("timestamp")==args.balance_timestamp]
            if len(matches)!=1:
                raise ValueError("Native balance timestamp did not uniquely resolve the checkpoint report")
        comparable=[{k:v for k,v in row.items() if k!="timestamp"} for row in matches]
        if comparable and any(row!=comparable[0] for row in comparable[1:]):
            raise ValueError("Conflicting native reports; supply an independently verified --balance-timestamp")
        if matches:
            record["native"]=matches[-1]
    monitor=folder/"commits.csv"
    step=args.step if args.step is not None else int(stem[4:]) if re.fullmatch(r"step\d+",stem) else None
    if step is not None:
        record["step"]=step
    if monitor.is_file():
        with monitor.open(encoding="utf-8-sig",newline="") as stream:
            for row in csv.DictReader(stream):
                sample={k:float(row[k]) for k in MONITOR_COLUMNS if row.get(k)}
                if not all(map(math.isfinite,sample.values())):
                    raise ValueError("Non-finite monitor sample")
                if step is not None and sample.get("step")==step:
                    if record["checkpoint_monitor"] is not None:
                        raise ValueError("Ambiguous checkpoint step in monitor log")
                    record["checkpoint_monitor"]=sample
                record["last_monitor"]=sample
    return record


def capture(args):
    record=inspect_run(args)
    folder=ROOT/record["folder"]
    if not folder.is_relative_to(ROOT/"v2"/"experiments"):
        raise ValueError("Archive writes are limited to v2 run folders; use inspect on historical runs")
    path=folder/"manifest.json"
    manifest=read_json(path)
    if manifest["folder"]!=record["folder"]:
        raise ValueError("Run manifest and folder disagree")
    state=args.state
    receipt=folder/f"capture-{record['stem']}.json"
    payload=json.dumps(record,ensure_ascii=False,indent=2)+"\n"
    if receipt.exists():
        if receipt.read_text(encoding="utf8")!=payload:
            raise ValueError("Capture exists for different files or step")
    else:
        with receipt.open("x",encoding="utf8") as stream:
            stream.write(payload)
    manifest.update(checkpoint={"label":record["stem"],"sha256":record["sha256"]},
                    execution=state,evidence=relative(receipt))
    if (folder/"data/profile-index.json").is_file():
        manifest["datasets"]=record["datasets"]
    manifest["code"]["captured_sha256"]={k:v for k,v in record["sha256"].items() if k.endswith(".c")}
    readback=record.get("readback") or {}
    inlets=readback.get("inlet_mass_flow_kg_s")
    conditions=manifest["conditions"]
    if isinstance(inlets,dict) and inlets:
        conditions["inlet_mass_flow_kg_s"]=inlets
    if readback.get("operating_pressure_Pa") is not None:
        conditions["operating_pressure_Pa"]=readback["operating_pressure_Pa"]
    if readback.get("outlet_gauge_pressure_Pa") is not None:
        conditions["outlet_gauge_pressure_Pa"]=readback["outlet_gauge_pressure_Pa"]
    pending=path.with_suffix(".tmp")
    with pending.open("w",encoding="utf8") as stream:
        json.dump(manifest,stream,ensure_ascii=False,indent=2)
        stream.write("\n")
    pending.replace(path)
    return manifest


def validate(args):
    record=inspect_run(args)
    native, check=record["native"] or {},record["checkpoint_monitor"] or {}
    values={"heat_gap_W":native.get("native_heat_gap_W"),
            "mass_gap_kg_s":native.get("native_mass_gap_kg_s"),
            "power_delta_W":None if native.get("user_energy_source_W") is None else
                            native["user_energy_source_W"]-args.power,
            "flow_delta_kg_s":None if check.get("inlet_kg_s") is None else
                              check["inlet_kg_s"]-args.flow}
    limits={"heat_gap_W":args.heat_tol,"mass_gap_kg_s":args.mass_tol,
            "power_delta_W":args.power_tol,"flow_delta_kg_s":args.flow_tol}
    if not all(math.isfinite(v) and v>=0 for v in limits.values()):
        raise ValueError("Tolerance must be finite and nonnegative")
    checks={k:{"value":v,"tolerance":limits[k],"result":
                "missing" if v is None else "pass" if math.isfinite(v) and abs(v)<=limits[k] else "fail"}
            for k,v in values.items()}
    passed=all(c["result"]=="pass" for c in checks.values())
    return {"checkpoint":record["stem"],"scope":"checkpoint mass, energy, power and flow",
            "checks":checks,"passed":passed,"monitor_fields":check}


def preflight(args):
    key=safe_component(args.run)
    release=read_json(HERE/"legacy"/f"{key}.json")
    files=release["checkpoint"].get("sha256",{})
    cases=[name for name in files if name.endswith(".cas.h5")]
    data=[name for name in files if name.endswith(".dat.h5")]
    if len(cases)!=1 or data!=[cases[0].replace(".cas.h5",".dat.h5")]:
        raise ValueError("Expected one matching approved Case/Data pair")
    errors=[]
    for name,expected in files.items():
        path=ROOT/name
        relative(path)
        if not path.is_file() or digest(path)!=expected:
            errors.append({"file":name,"required_sha256":expected})
    version=Path(os.environ.get("AWP_ROOT242","__missing__"))
    executable=version/"fluent"/"ntbin"/"win64"/"fluent.exe"
    return {"run_id":key,"inputs_match":not errors,"file_errors":errors,
            "fluent_2024_r2_executable_found":executable.is_file(),
            "required_mode":"2ddp, one solver process; use approved project recipe",
            "conditions":release["conditions"],"live_session_checked":False}


def monitor_run(args):
    folder=(ROOT/args.folder).resolve()
    relative(folder)
    monitor=folder/"commits.csv"
    suspect=[]
    for path in [*folder.glob("*.trn"),*folder.glob("logs/*.log")]:
        if not path.is_file():
            continue
        with path.open("rb") as stream:
            stream.seek(max(0,path.stat().st_size-131072))
            tail=stream.read().decode("utf8",errors="replace")
        if "[C90] STOP" in tail:
            suspect.append(relative(path))
    age=time.time()-monitor.stat().st_mtime if monitor.exists() else None
    return {"folder":relative(folder),"stop_marker_files":suspect,"monitor_age_s":age,
            "stale":age is None or age>args.max_age,
            "scope":"Read-only check; distinguish live runs from archived runs."}



def compare_profile(args):
    from bisect import bisect_right
    sys.path.insert(0,str(ROOT/"dashboard-local"))
    from research import catalogue
    records=catalogue()
    run=next(r for r in records["runs"] if r["run_id"]==args.run)
    profiles=[d for d in run["datasets"] if d["section_mm"]==662 and
              d["quantity"]=="温度" and d["units"]==["mm","K"] and d["x"]=="r_mm"]
    if len(profiles)!=1:
        raise ValueError("Expected a single compatible 662 mm temperature profile")
    profile=profiles[0]
    ref=records["reference"]
    if args.reference=="F08":
        path="agent-kb/params/data/fujita2008_fig11_air_temperature.csv"
        with (ROOT/path).open(encoding="utf-8-sig",newline="") as stream:
            points=[[float(row[k]) for k in ("r_mm","temperature_K","bar_low_K","bar_high_K")]
                    for row in csv.DictReader(stream)]
        ref={"id":"LIT-F08 图 11","path":path,"points":points,
             "conditions":"空气，2.0 g/s，10 kPa，90 kW 面板功率；轴向位置以文献测量截面口径记录"}
    x,y=zip(*profile["points"])
    if any(a>=b for a,b in zip(x,x[1:])):
        raise ValueError("Profile coordinate must strictly increase")
    result=[]
    for radius,T,low,high in ref["points"]:
        if radius<x[0] and radius!=0:
            raise ValueError("Reference point lies inside the first cell center")
        if radius>x[-1]:
            raise ValueError("Reference point lies beyond available profile")
        j=bisect_right(x,radius)
        sample=y[0] if j==0 else y[-1] if j==len(x) else y[j-1]+(y[j]-y[j-1])*(radius-x[j-1])/(x[j]-x[j-1])
        result.append(dict(radius_mm=radius,case_K=sample,reference_K=T,residual_K=sample-T,
                           bar_low_K=low,bar_high_K=high,inside=low<=sample<=high))
    return {"run_id":args.run,"section_mm":662,"case_conditions":run["conditions"],
            "case_data":profile["path"],"reference_data":ref["path"],"reference_id":ref["id"],
            "reference_conditions":ref["conditions"],"axis_rule":"Nearest available cell center",
            "rmse_K":math.sqrt(sum(r["residual_K"]**2 for r in result)/len(result)),
            "points_in_bars":sum(r["inside"] for r in result),"points":result}



def main():
    parser=argparse.ArgumentParser(description=__doc__)
    subs=parser.add_subparsers(dest="action",required=True)
    create=subs.add_parser("init")
    create.add_argument("study")
    create.add_argument("number")
    create.add_argument("--title",required=True)
    create.add_argument("--parent")
    create.add_argument("--parent-checkpoint")
    for mode in ("inspect","capture","validate"):
        cmd=subs.add_parser(mode)
        cmd.add_argument("folder")
        cmd.add_argument("stem")
        cmd.add_argument("--step",type=int)
        cmd.add_argument("--balance-timestamp")
        if mode=="capture":
            cmd.add_argument("--state",choices=["已结束","异常停止","中止"],required=True)
        if mode=="validate":
            for name in ("power","flow","heat-tol","mass-tol","power-tol","flow-tol"):
                cmd.add_argument("--"+name,type=float,required=True)
    cmd=subs.add_parser("preflight")
    cmd.add_argument("run")
    cmd=subs.add_parser("monitor")
    cmd.add_argument("folder")
    cmd.add_argument("--max-age",type=float,default=120)
    cmd=subs.add_parser("compare")
    cmd.add_argument("run")
    cmd.add_argument("--reference",choices=("Y14","F08"),required=True)
    args=parser.parse_args()
    try:
        result={"init":new_run,"inspect":inspect_run,"capture":capture,"validate":validate,"preflight":preflight,"monitor":monitor_run,"compare":compare_profile}[args.action](args)
    except (OSError,ValueError,KeyError,StopIteration,subprocess.CalledProcessError) as exc:
        parser.exit(2,f"{exc}\n")
    print(json.dumps(result,ensure_ascii=False,indent=2))
    if args.action=="validate":
        return int(not result["passed"])
    if args.action=="preflight":
        return int(not result["inputs_match"] or not result["fluent_2024_r2_executable_found"])
    if args.action=="monitor":
        return int(bool(result["stop_marker_files"]) or result["stale"])
    return 0


if __name__=="__main__":
    raise SystemExit(main())
