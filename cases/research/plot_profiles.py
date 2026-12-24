"""Render compatible archived profiles and write portable figure provenance."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(Path(__file__).resolve().parent),str(ROOT/"dashboard-local")]
from research import catalogue, local_path
from workflow import digest


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output",help="New project-relative output directory")
    cli.add_argument("runs",nargs="+")
    cli.add_argument("--section",type=float,default=662)
    cli.add_argument("--reference",action="store_true")
    cli.add_argument("--radius",type=float)
    args=cli.parse_args()
    output=local_path(args.output)
    if output.exists():
        cli.error("Output folder exists")
    records=catalogue()
    index={r["run_id"]:r for r in records["runs"]}
    series=[]
    for code in args.runs:
        run=index.get(code)
        matching=[d for d in (run or {}).get("datasets",[]) if d["section_mm"]==args.section]
        if len(matching)!=1:
            cli.error(f"{code}: expected one registered profile at x={args.section} mm")
        series.append((run,matching[0]))
    fields=("quantity","coordinate","section_mm","units")
    signature=lambda d:tuple(d[k] for k in fields)
    first=series[0][1]
    if any(signature(d)!=signature(first) for _,d in series):
        cli.error("Mixed variables, coordinates, sections, or units")
    ref=records["reference"] if args.reference else None
    if ref and signature(ref)!=signature(first):
        cli.error("Reference does not match the selected profile")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    colors=("#0072B2","#D55E00","#009E73","#CC79A7","#E69F00")
    styles=("-","--","-.",":")
    plt.rcParams.update({"font.family":"DejaVu Sans","pdf.fonttype":42,"font.size":9,
                         "axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(figsize=(6.7,4),layout="constrained")
    for i,(run,d) in enumerate(series):
        x,y=zip(*d["points"])
        power=run["conditions"].get("deposited_power_W")
        name=f"{run['run_id']} ({power/1000:g} kW deposited)" if power is not None else run["run_id"]
        ax.plot(x,y,color=colors[i%len(colors)],ls=styles[i%len(styles)],lw=1.6,label=name)
    if ref:
        r,t,lower,upper=map(list,zip(*ref["points"]))
        ax.errorbar(r,t,yerr=[[v-low for v,low in zip(t,lower)],[high-v for v,high in zip(t,upper)]],
                    marker="s",ls="none",color="#252525",capsize=3,ms=3,label="Yu et al. (2014), Fig. 12")
    ax.set_xlabel(f"Radial coordinate ({first['units'][0]})")
    ax.set_ylabel(f"{'Temperature' if first['quantity']=='温度' else first['y']} ({first['units'][1]})")
    ax.yaxis.set_major_locator(MaxNLocator(6))
    if args.radius is not None:
        if args.radius<=0:
            cli.error("Radius must be positive")
        shown=[y for _,d in series for x,y in d["points"] if x<=args.radius]
        for _,d in series:
            next_y=next((y for x,y in d["points"] if x>args.radius),None)
            if next_y is not None:
                shown.append(next_y)
        if ref:
            shown.extend(v for r,_,lo,hi in ref["points"] if r<=args.radius for v in (lo,hi))
        if shown:
            lo,hi=min(shown),max(shown)
            pad=max(1,(hi-lo)*.06)
            ax.set_ylim(lo-pad,hi+pad)
        ax.set_xlim(-args.radius*.025 if ref else 0,args.radius)
    ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.19),ncols=2)
    output.mkdir(parents=True)
    files=[output/"profile.pdf",output/"profile.png"]
    for file in files:
        fig.savefig(file,dpi=450)
    plt.close(fig)
    descriptors=[]
    for run,d in series:
        descriptors.append({"run_id":run["run_id"],"conditions":run["conditions"],
                            "checkpoint":run["checkpoint"],
                            "dataset":{k:v for k,v in d.items() if k!="points"}})
    inputs=[d["path"] for _,d in series]+([ref["path"]] if ref else [])
    report={"selection":descriptors,"reference":None if not ref else {k:v for k,v in ref.items() if k!="points"},
            "radius_max_mm":args.radius,"script":Path(__file__).relative_to(ROOT).as_posix(),
            "script_sha256":digest(Path(__file__)),"input_sha256":{n:digest(local_path(n)) for n in inputs},
            "output_sha256":{p.name:digest(p) for p in files}}
    (output/"provenance.json").write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    (output/"CAPTION.md").write_text(
        f"# x = {args.section:g} mm 径向剖面\n\n算例 {'、'.join(args.runs)}。各算例沉积功率见图例。"
        +("实验点和误差棒来自 Yu 等（2014）图 12 图读数据。" if ref else "")
        +"坐标、场文件指纹和提取数据见 provenance.json。\n",encoding="utf8")
    print(output)


if __name__=="__main__":
    main()
