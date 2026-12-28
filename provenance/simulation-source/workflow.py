import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MASTER = 202612170309
MODELS = (0, 50, 200)
F_PAIR = (100, 300)
SHARED_T = tuple(range(0, 991, 10))
MAP_T = (*range(0, 981, 20), 990)
MAP_F = tuple(range(0, 951, 25))
SCALE_N = (10000, 20000, 40000, 80000)
SCALING_GRAPHS = 100
CFG = ("network", "N", "f", "T", "alpha", "radius", "degree_stats")
FIELDS = ("id", "network", "N", "graph_seed", "graph_index", "f", "T", "alpha",
          "radius", "trials", "trial_seed", "degree_stats", "offset")

def derived(*parts):
    encoded = str((MASTER,*parts)).encode()
    return int.from_bytes(hashlib.blake2b(encoded,digest_size=8).digest(),"big") & ((1<<62)-1)

def choice(net, n, f, t, a, radius=1, degrees=0):
    return (net,n,f,t,a,radius,degrees)

def plan(figure, mode, map_nodes):
    n = 100000 if mode == "full" else 600
    er_t = SHARED_T if mode == "full" else (0, 300, 315, 468, 500, 700, 950)
    if figure == 3:
        return [choice("ER",n,f,t,a) for f,t,a in itertools.product(F_PAIR,er_t,MODELS)]
    if figure == 4:
        cells = set()
        for f, tc in ((100,315),(300,468)):
            values = set(range(tc-15,tc+16)) if mode == "full" else {tc-10,tc,tc+10}
            for t in values:
                cells.add(choice("ER",n,f,t,200))
            sizes = SCALE_N if mode == "full" else (240, 360, 480, 600)
            for size in sizes:
                cells.add(choice("ER",size,f,tc,200))
        return sorted(cells)
    if figure == 5:
        return [choice("ER",map_nodes if mode=="full" else n,f,t,a)
                for f,t,a in itertools.product(MAP_F if mode=="full" else (0,100,300,600),
                                               MAP_T if mode=="full" else er_t,MODELS)]
    if figure == 6:
        fs = range(0,701,20) if mode=="full" else (0,100,300,600)
        ts = (*range(0,976,25),990) if mode=="full" else er_t
        return [choice(net,n,f,t,a) for net,f,t,a in itertools.product(("ER","SF"),fs,ts,MODELS)]
    if figure == 7:
        return [choice("SF",n,f,500,a,degrees=1) for f,a in itertools.product(F_PAIR,MODELS)]
    if figure == 8:
        return [choice(net,100002 if mode=="full" else n,f,t,a)
                for net,f,t,a in itertools.product(("Gleeson","Valdez"),F_PAIR,er_t,MODELS)]
    if figure == 9:
        return [choice("ER",n,f,t,a,r) for f,t,a,r in itertools.product(F_PAIR,er_t,(50,200),(1,2))]
    raise ValueError(figure)

def size_gate_plan():
    points=((0,250),(100,300),(100,600),(300,470),(300,750),(500,850))
    return [choice("ER",n,f,t,a) for n,(f,t),a in itertools.product((10000,100000),points,MODELS)]

def identifier(params, graph, offset):
    return "-".join(map(str,(*params,graph,offset)))

def graph_count(name, params, mode, default):
    if mode == "full" and name == "Fig4" and params[1] in SCALE_N:
        return SCALING_GRAPHS
    return default


def make_phase(root, name, cells, graphs, runs, per_chunk, stream):
    plan_file=root/f"{name}.csv"
    with plan_file.open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=FIELDS)
        writer.writeheader()
        for params in cells:
            net,n,f,t,a,r,stats=params
            for offset in range(0,runs,per_chunk):
                for g in range(graph_count(name, params, stream, graphs)):
                    writer.writerow(dict(id=identifier(params,g,offset),network=net,N=n,
                        graph_seed=derived(stream,"graph",net,n,g), graph_index=g,f=f,T=t,alpha=a,
                        radius=r,trials=min(per_chunk,runs-offset),trial_seed=derived(stream,"trial",net,n,g),
                        degree_stats=stats,offset=offset))
    return plan_file

def verify_chunk(file, trials, n, stats):
    blob=gzip.decompress(file.read_bytes())
    if len(blob)<12: raise ValueError(file)
    magic,length=np.frombuffer(blob[:8],dtype=">i4")
    if magic!=0x50464731 or length!=trials: raise ValueError(file)
    end=8+4*trials
    values=np.frombuffer(blob[8:end],dtype=">i4").astype(np.int64)
    if np.any(values<1) or np.any(values>n): raise ValueError(file)
    size=int.from_bytes(blob[end:end+4],"big")
    if len(blob)!=end+4+40*size or bool(size)!=bool(stats): raise ValueError(file)
    counts=np.frombuffer(blob[end+4:],dtype=">i8").reshape(-1,5).astype(np.int64)
    if stats and (counts[:,0].sum()!=values.sum() or counts[:,1].sum()!=values.sum()-trials
                  or np.any(counts[:,3]>counts[:,2]) or np.any(counts[:,2]>counts[:,0])):
        raise ValueError(f"Invalid audit counts in {file}")
    return values, counts

def summaries(root, phase, results):
    grouped={}
    measured={}
    for row in csv.DictReader(phase.open()):
        params=tuple(row[k] if i==0 else int(row[k]) for i,k in enumerate(CFG))
        net,n,f,t,a,r,stats=params
        size,counts=verify_chunk(root/"raw"/(row["id"]+".gz"),int(row["trials"]),n,stats)
        if t==0 and not np.all(size==1): raise ValueError("T=0 did not preserve single seed")
        entry=grouped.setdefault(params,dict(m=0,total=0,squares=0,large=0,
            conditional=0,large_squares=0,hist=None,counts=None))
        positive=size[size>=math.isqrt(n)+1]
        entry["m"]+=len(size)
        entry["total"]+=int(size.sum())
        entry["squares"]+=int(size@size)
        entry["large"]+=len(positive)
        entry["conditional"]+=int(positive.sum())
        entry["large_squares"]+=int(positive@positive)
        if "hist" in results:
            if entry["hist"] is None: entry["hist"]=np.zeros(n+1,dtype=np.int64)
            entry["hist"]+=np.bincount(size,minlength=n+1)
        if stats:
            prior=entry["counts"]
            if prior is None: entry["counts"]=counts.copy()
            elif len(prior)<len(counts):
                counts[:len(prior)]+=prior
                entry["counts"]=counts
            else: prior[:len(counts)]+=counts
    rows=[]
    saved={}
    for params,entry in grouped.items():
        net,n,f,t,a,r,stats=params
        m,large,conditional=(entry[k] for k in ("m","large","conditional"))
        r_avg=entry["total"]/m/n
        delta=math.sqrt(max(0,entry["squares"]/m/n**2-r_avg**2))/r_avg
        rows.append(dict(zip(CFG,params)) | dict(trials=m,large_count=large,
             large_total=conditional,p_L=large/m,r_L=conditional/(n*large) if large else math.nan,
             r_av=r_avg,delta=delta))
        if any(x in results for x in ("hist","degree")):
            prefix="-".join(map(str,params))
            if "hist" in results: saved["h-"+prefix]=entry["hist"]
            if entry["counts"] is not None: saved["d-"+prefix]=entry["counts"]
        variance=entry["large_squares"]/large/n**2-(conditional/(n*large))**2 if large else math.nan
        measured[params]=(large,m,conditional/(n*large) if large else math.nan,variance)
    with phase.with_suffix(".summary.csv").open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    if saved: np.savez_compressed(phase.with_suffix(".arrays.npz"),**saved)
    return rows,measured

def decide_size(measured):
    # A conservative screening gate; the outcome is never represented as a production curve.
    # Away from the threshold, also require close conditional sizes when both groups have events.
    checks=[]
    for params,(count,m,mean,var) in measured.items():
        net,n,f,t,a,r,stats=params
        if n!=10000: continue
        c2,m2,mean2,var2=measured[(net,100000,f,t,a,r,stats)]
        p,q=count/m,c2/m2
        bound=abs(p-q)+2.64*math.sqrt((p*(1-p)+1/m)/m+(q*(1-q)+1/m2)/m2)
        upper=math.nan
        okay=bound<=.035
        if max(p,q)>.025:
            upper=abs(mean-mean2)+2.64*math.sqrt(max(0,var)/max(1,count)+max(0,var2)/max(1,c2))
            okay=okay and min(count,c2)>=30 and upper<=.04
        checks.append(dict(f=f,T=t,alpha=a,large_10k=count,large_100k=c2,
                           probability_bound=bound,conditional_size_bound=upper if math.isfinite(upper) else None,
                           passed=bool(okay)))
    return dict(N=10000 if all(x["passed"] for x in checks) else 100000,checks=checks,
                note="Screening only. Pilot results are excluded from publication figures.")

def run(args):
    root=Path(args.output).resolve()
    root.mkdir(parents=True,exist_ok=True)
    lock=(root/"workflow.lock").open("a")
    try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError as error: raise SystemExit("A workflow is already running") from error
    if (root/"STOP").exists() and not args.render_only:
        raise SystemExit(f"STOP exists: remove with the resume command before proceeding")
    fingerprint={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                 for name in ("build.py","driver.java.inc","workflow.py")}
    manifest=dict(mode=args.mode,simulation_fingerprint=fingerprint,reference="90ef590b14061966c0ba8cadfc220d5bb8451e61b858a7b6058feceba62edf61",
                  master=MASTER, figures=list(range(3,10)), full_runs=100000, fig4_scaling_runs=1000000,
                  measures="R>sqrt(N), p_L=large/trials, r_L=mean(R/N|large)",
                  model="independent Bernoulli observers, terminal Q, simultaneous observer detections",
                  predictions=["T=0: all R=1", "F(k) in [0,1]", "D(k)>=0",
                               "Distance 2 is expected to suppress large outbreaks; conditional size need not be monotonic",
                               "a=1/2 crossings and data collapse are empirical checks, not guaranteed"])
    target=root/"MANIFEST.json"
    if target.exists() and json.loads(target.read_text())!=manifest:
        raise SystemExit("Output directory has a different frozen manifest")
    target.write_text(json.dumps(manifest,indent=2)+"\n")
    if args.render_only:
        import plot
        for figure in args.figures:
            source=root/f"Fig{figure}.summary.csv"
            rows=[{key:(value if key=="network" else int(value) if key in CFG or key in
                    {"trials","large_count","large_total"} else float(value))
                   for key,value in row.items()} for row in csv.DictReader(source.open())]
            plot.render(figure,rows,root,args.mode)
        return
    if args.mode=="full" and shutil.disk_usage(root).free<5*1024**3:
        raise SystemExit("At least 5 GiB of free space is required before full production")
    build=root/"build"
    subprocess.run([sys.executable,str(HERE/"build.py"),str(build)],check=True)
    subprocess.run(["javac","-d",str(build),str(build/"PaperFigures.java"),str(build/"Spir.java")],check=True)
    java=["java","-Xms256m","-Xmx"+args.heap,"-cp",str(build),"spir.PaperFigures"]
    subprocess.run([*java,"test"],check=True)
    def execute(phase, result_types=(), dataset=root):
        print(f"Running {phase.stem}",flush=True)
        subprocess.run([*java,str(phase),str(dataset),str(args.workers),str(root/"STOP")],check=True)
        return summaries(dataset,phase,result_types)
    map_n=100000
    # The smoke campaign stays small. Every full campaign first executes an isolated validation run.
    if args.mode=="full":
        probe=root/"validation"
        probe.mkdir(exist_ok=True)
        tiny=[choice(net,600,100,t,a,r,stats) for net,t,a,r,stats in
              [("ER",0,0,1,0),("ER",500,200,2,0),("SF",500,200,1,1),
               ("Gleeson",500,50,1,0),("Valdez",500,0,1,0)]]
        execute(make_phase(probe,"model-check",tiny,2,40,40,"validation"),dataset=probe)
        gate=root/"size-check"
        gate.mkdir(exist_ok=True)
        size_report=root/"FIG5_SIZE_DECISION.json"
        if not size_report.exists():
            lookup=make_phase(gate,"fig5-size",size_gate_plan(),5,1000,500,"size-check")
            _,values=execute(lookup,dataset=gate)
            decision=decide_size(values)
            size_report.write_text(json.dumps(decision,indent=2)+"\n")
        map_n=json.loads(size_report.read_text())["N"]
        print(f"Fig. 5 production N={map_n}",flush=True)
    (root/"figures").mkdir(exist_ok=True)
    import plot
    for figure in args.figures:
        cells=plan(figure,args.mode,map_n)
        phase=make_phase(root,f"Fig{figure}",cells,10 if args.mode=="full" else 2,
                         10000 if args.mode=="full" else 40,
                         2500 if args.mode=="full" else 40,args.mode)
        rows,_=execute(phase,("hist",) if figure==4 else ("degree",) if figure==7 else ())
        if not all(row["trials"] == (1000000 if figure == 4 and row["N"] in SCALE_N
                else 100000) if args.mode == "full" else row["trials"] == 80 for row in rows):
            raise RuntimeError("Unexpected final trial allocation")
        plot.render(figure,rows,root,args.mode)
    for figure in args.figures:
        if (root/"figures"/(plot.NAMES[figure]+".pdf")).read_bytes()[:5]!=b"%PDF-":
            raise RuntimeError("A figure is missing or invalid")
    scope = "_".join(map(str, args.figures))
    marker = "COMPLETE" if args.figures == list(range(3,10)) else f"COMPLETE_FIG{scope}"
    (root/marker).write_text(f"Completed figures: {', '.join(map(str, args.figures))}.\n")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("mode",choices=("smoke","full"))
    parser.add_argument("--output",required=True)
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--heap",default="4g")
    parser.add_argument("--render-only",action="store_true")
    parser.add_argument("--figures",type=int,choices=range(3,10),nargs="+",default=list(range(3,10)))
    args=parser.parse_args()
    if args.workers<1: parser.error("workers must be positive")
    run(args)
