"""Postprocess Yu14 runs exclusively from saved HDF5 fields."""
import csv
import json
import re
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize

HERE=Path(__file__).resolve().parent
V1=HERE.parents[1]
sys.path.insert(0,str(HERE.parent/"C90/deps"))
import h5py

RESULT=V1/"RESULTS/Yu14Match"
RESULT.mkdir(exist_ok=True)
ORIG=V1/"RESULTS/fujita2008_fig11_air_temperature.csv"
DREF=np.genfromtxt(ORIG,delimiter=",",names=True,encoding="utf-8-sig")
CALC_PATH=RESULT/"yu2014_fig12_computed.csv"
STATIONS=(68,75,84,110,249,460,662,811)


def geometry(path):
    with h5py.File(path) as h:
        m=h["meshes/1"]
        c=m["cells/zoneTopology"]
        active=list(c["id"][:]).index(12)
        a,b=int(c["minId"][active]),int(c["maxId"][active])
        nodes=m["faces/nodes/1/nodes"][:].reshape(-1,2).astype(int)-1
        positions=np.concatenate([d[:] for d in sorted(m["nodes/coords"].values(),key=lambda d:d.attrs["minId"][0])])
        cell_nodes=[set() for _ in range(b-a+1)]
        for side in ("c0","c1"):
            for d in m["faces/"+side].values():
                i=int(d.attrs["minId"][0])-1
                for face,owner in enumerate(d[:],i):
                    if a<=owner<=b:
                        cell_nodes[int(owner)-a].update(nodes[face])
        polygons=[]
        for ids in cell_nodes:
            p=positions[list(ids)]
            q=p-p.mean(axis=0)
            assert len(q)>=3
            polygons.append(p[np.argsort(np.arctan2(q[:,1],q[:,0]))])
        dv=[];centers=[]
        for p in polygons:
            v=np.roll(p,-1,axis=0)
            w=p[:,0]*v[:,1]-v[:,0]*p[:,1]
            assert w.sum()>0
            center=((p+v)*w[:,None]).sum(axis=0)/(3*w.sum())
            dv.append(np.pi*w.sum()*center[1])
            centers.append(center)
        z=m["faces/zoneTopology"]
        ids={int(k):slice(int(lo)-1,int(hi)) for k,lo,hi in zip(z["id"][:],z["minId"][:],z["maxId"][:])}
        face_ends={k:positions[nodes[rg]] for k,rg in ids.items()}
        return a,b,np.array(centers)*1000,np.array(dv),[p*1000 for p in polygons],ids,face_ends


def measure(stem):
    a,b,xy,dv,polygons,zones,face_ends=geometry(Path(str(stem)+".cas.h5"))
    with h5py.File(str(stem)+".dat.h5") as h:
        g=h["results/1/phase-1"]
        def cells(key):
            values=[]
            for d in sorted(g["cells/SV_"+key].values(),key=lambda d:d.attrs["minId"][0]):
                start,end=int(d.attrs["minId"][0]),int(d.attrs["maxId"][0])
                lo,hi=max(a,start),min(b,end)
                if lo<=hi:
                    values.append(d[lo-start:hi-start+1])
            result=np.concatenate(values,axis=0)
            assert len(result)==b-a+1,(key,len(result),a,b)
            return result
        T,U,V,P,H=(cells(k) for k in ("T","U","V","P","H"))
        udm=cells("UDM_I")
        flux={}
        for var in ("FLUX","HEAT_FLUX"):
            group=g["faces/SV_"+var]
            arr=np.zeros(max(sl.stop for sl in zones.values()))
            for d in group.values():
                lo,hi=int(d.attrs["minId"][0])-1,int(d.attrs["maxId"][0])
                arr[lo:hi]=d[:]*2*np.pi
            flux[var]=arr
    cfg_path=stem.parent/"manifest.json"
    cfg=json.loads(cfg_path.read_text(encoding="utf8")).get("vars",{}) if cfg_path.is_file() else {}
    if stem.parent.name=="Q01":
        cfg={"inlet":"full","flow":.0018,"power":90.}
    inlet_ids=(15,16) if cfg.get("inlet")=="full" else (15,)
    inlet=-float(sum(flux["FLUX"][zones[z]].sum() for z in inlet_ids))
    out=flux["FLUX"][zones[14]]
    heat=float(sum(flux["HEAT_FLUX"][zones[z]].sum() for z in (14,15,16,18,19)))
    source=float(dv@udm[:,20])
    loss={z:-float(flux["HEAT_FLUX"][zones[z]].sum()) for z in (14,15,16,18,19)}
    native=Path(str(stem)+".txt")
    if native.is_file():
        log=native.read_text(encoding="utf8")
        source_native=float(re.search(r"User Energy Source\s+(\S+)",log)[1])
        heat_native,mass_native=map(float,re.findall(r"^\s*Net\s+(\S+)",log,re.M))
        assert abs(source-source_native)<.07 and abs(source+heat-heat_native)<.07
        assert abs(inlet-out.sum()-mass_native)<1.e-8
    near={}
    for station in STATIONS:
        result=[]
        for j,p in enumerate(polygons):
            end=np.roll(p,-1,axis=0)
            candidates=(p[:,0]>station)!=(end[:,0]>station)
            if candidates.sum()!=2:
                continue
            origin=p[candidates]; direction=end[candidates]-origin
            r=origin[:,1]+(station-origin[:,0])*direction[:,1]/direction[:,0]
            result.append((r.mean(),j))
        near[station]=np.array(sorted(result))
    r,ids=near[662].T
    model=np.interp(DREF["r_mm"],r,T[ids.astype(int)])
    bias=model-DREF["temperature_K"]
    rp,tp=np.loadtxt(CALC_PATH,delimiter=",",skiprows=1).T
    sim=np.interp(rp,r,T[ids.astype(int)])
    j=T.argmax()
    area=float(sum(np.pi*np.abs(np.diff(face_ends[z][:,:,1]**2,axis=1)).sum() for z in inlet_ids))
    info=dict(case=str(stem.parent.name),checkpoint=stem.name, cells=len(dv),inlet_area_m2=area,
        panel_kW=float(cfg.get("power",90)),flow_target_g_s=1000*float(cfg.get("flow",.0018)),
        inlet_g_s=inlet*1000,outlet_g_s=out.sum()*1000,back_g_s=-out[out<0].sum()*1000,heat_gap_W=source+heat,
        wall_loss_W=loss[18]+loss[19]+(0 if 16 in inlet_ids else loss[16]),
        outlet_heat_W=loss[14],inlet_heat_W=sum(loss[i] for i in inlet_ids),
        heat_W=source,raw_W=dv@udm[:,7],Tpeak_K=T[j],xpeak_mm=xy[j,0],rpeak_mm=xy[j,1],
        Taxis84_K=T[int(near[84][0,1])],Taxis662_K=model[0],Tdrop_K=model[0]-model[-1],
        mean_bias_K=float(bias.mean()),RMSE_K=float(np.sqrt(np.mean(bias**2))),
        RMSE_Yu_computed_0_84_K=np.sqrt(np.mean((sim-tp)**2)),
        T662_at_r0_from_cell_r_mm=float(r[0]),
        within=int(np.sum((model>=DREF["bar_low_K"])&(model<=DREF["bar_high_K"]))),
        Umin_ms=U.min(),Umax_ms=U.max(),Pmin_Pa=P.min(),Pmax_Pa=P.max())
    if info["panel_kW"]==70:
        for key in ("mean_bias_K","RMSE_K","RMSE_Yu_computed_0_84_K","within"):
            info[key]=np.nan
        rp70,tp70=np.loadtxt(RESULT/"yu2014_fig13_70_computed.csv",delimiter=",",skiprows=1).T
        r70,j70=near[110].T
        info["RMSE_Yu_fig13_70_K"]=np.sqrt(np.mean((np.interp(rp70,r70,T[j70.astype(int)])-tp70)**2))
    else:
        info["RMSE_Yu_fig13_70_K"]=np.nan
    return info,near,polygons,(T,U,V,P,H,udm[:,20]),model


def draw(all_data, max_maps=None):
    secondary=[v for v in all_data if v[0]["panel_kW"]==70]
    all_data=[v for v in all_data if v[0]["panel_kW"]==90 and v[0]["flow_target_g_s"]==1.8]
    if secondary:
        draw_70(secondary)
    if not all_data:
        return
    fig,axs=plt.subplots(1,2,figsize=(11,4.7),layout="constrained")
    rr = DREF["r_mm"]
    tt = DREF["temperature_K"]
    axs[0].errorbar(rr,tt,yerr=[tt-DREF["bar_low_K"],DREF["bar_high_K"]-tt],color="#213b54",
                    marker="o",ls="none",capsize=4,label="Fujita (2008), Fig. 11")
    ref_r,ref_t=np.loadtxt(CALC_PATH,delimiter=",",skiprows=1).T
    axs[0].plot(ref_r,ref_t,lw=1.5,ls="--",color="#52697b",label="Yu (2014) calculated curve")
    for info,near,_,fields,sample in all_data:
        label=info["case"]+" / "+info["checkpoint"]
        r,ids=near[662].T
        axs[0].plot(r,fields[0][ids.astype(int)],marker=".",label=label)
        axs[1].plot(rr,sample-tt,marker="o",label=label)
    axs[0].set(xlim=(0,85), xlabel="r (mm)",ylabel="Temperature (K)",title="662 mm radial section")
    axs[1].set(xlim=(-1,34), xlabel="r (mm)",ylabel="CFD minus experiment (K)",title="Measured radii, signed residuals")
    axs[1].axhline(0,color=".4",lw=.7)
    axs[1].errorbar(rr,np.zeros(len(rr)),yerr=[tt-DREF["bar_low_K"],DREF["bar_high_K"]-tt],ls="none",capsize=4,color="#213b54")
    for ax in axs:
        ax.grid(alpha=.25)
        ax.legend(frameon=False,fontsize=8)
    fig.savefig(RESULT/"01_radial.png",dpi=180)
    plt.close(fig)
    fig,axs=plt.subplots(2,2,figsize=(11,7.2),layout="constrained")
    for info,near,_,fields,_ in all_data:
        label=info["case"]+" / "+info["checkpoint"]
        ids=[int(near[x][0,1]) for x in STATIONS]
        for ax,values,ylabel in zip(axs.ravel(),(fields[0],fields[1],fields[3],fields[4]),
                ("T (K)","Ux (m/s)","P (Pa)","h (J/kg)")):
            ax.plot(STATIONS,values[ids],marker=".",label=label)
            ax.set(xlabel="x (mm)",ylabel=ylabel)
            ax.grid(alpha=.22)
    axs[0,0].scatter([84],[12133],marker="x",color="#152b43",label="Yu 2014 Fig.15 (computed)")
    axs[0,0].scatter([662],[5600],marker="x",color="#1e744f",label="Fujita 2008 (measured)")
    for ax in axs.ravel():
        ax.legend(frameon=False,fontsize=7.5)
    fig.suptitle("Near-axis sampled stations | verify the definition of each measurement")
    fig.savefig(RESULT/"02_near_axis.png",dpi=180)
    plt.close(fig)
    kernels=sorted(all_data,key=lambda data:data[0]["RMSE_K"])
    if max_maps is not None:
        kernels=kernels[:max_maps]
    for info,near,poly,fields,_ in kernels:
        fig,axs=plt.subplots(3,2,figsize=(13.4,8.2),layout="constrained")
        for ax,data,name,limits,cmap in zip(axs.ravel(),fields,
                ["T (K)","Ux (m/s)","Ur (m/s)","P (Pa)","Fluent enthalpy (J/kg)","Prescribed volume heat source (W/m³)"],
                [(280,13000),None,None,None,None,None],["inferno","turbo","turbo","turbo","viridis","inferno"]):
            pc=PolyCollection(poly,array=data,cmap=cmap,norm=Normalize(*limits) if limits else None,edgecolors="none")
            ax.add_collection(pc)
            ax.set(xlim=(0,816),ylim=(0,150),xlabel="x (mm)",ylabel="r (mm)",title=name)
            ax.axvline(662,ls="--",color="#91c1c7",lw=.8)
            fig.colorbar(pc,ax=ax)
        fig.suptitle(info["case"]+" | "+info["checkpoint"]+" | zoomed view, chamber radius 375 mm")
        fig.savefig(RESULT/(info["case"]+"_"+info["checkpoint"]+"_fields.png"),dpi=170)
        plt.close(fig)
    return {(data[0]["case"],data[0]["checkpoint"]) for data in kernels}


def draw_70(secondary):
    fig,ax=plt.subplots(figsize=(8.4,4.9),layout="constrained")
    r,t=np.loadtxt(RESULT/"yu2014_fig13_70_computed.csv",delimiter=",",skiprows=1).T
    ax.plot(r,t,ls="--",lw=2,color="#354b7c",label="Yu 2014 translational calculation")
    ref=np.genfromtxt(V1/"RESULTS/yu2014_experimental_temperature.csv",delimiter=",",names=True,encoding="utf-8-sig",
                      dtype=None)
    exp=ref[(ref["panel_power_kW"]==70)&(ref["x_mm"]==110)&(ref["figure"]=="Fig13")]
    T=exp["temperature_K"]
    ax.errorbar(exp["r_mm"],T,yerr=[T-exp["bar_low_K"],exp["bar_high_K"]-T],
                fmt="^",capsize=4,color="#217467",label="Yu 2014 reproduced vibration-temperature measurements")
    for data,sections,_,fields,_ in secondary:
        r,j=sections[110].T
        ax.plot(r,fields[0][j.astype(int)],label=data["case"]+" | "+data["checkpoint"])
    ax.set(xlim=(0,37.5),xlabel="Radius (mm)",ylabel="Temperature (K)",
           title="70 kW panel, 2.0 g/s, 10 kPa | x = 110 mm")
    ax.grid(alpha=.22)
    ax.legend(frameon=False,fontsize=8.5)
    fig.savefig(RESULT/"03_holdout_70.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    stems=[Path(s).resolve() for s in sys.argv[1:]]
    result=[measure(s) for s in stems]
    with (RESULT/"metrics.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=result[0][0].keys())
        w.writeheader()
        w.writerows(d[0] for d in result)
    with (RESULT/"sections.csv").open("w",newline="",encoding="utf8") as f:
        w=csv.writer(f)
        w.writerow(["case","checkpoint","x_mm","r_mm","T_K","Ux_ms","Ur_ms","P_Pa","h_Jkg","q_used_Wm3"])
        for info,near,_,fields,_ in result:
            for x,section in near.items():
                r,j=section.T
                w.writerows([info["case"],info["checkpoint"],x,ri,*(v[int(ji)] for v in fields)] for ri,ji in zip(r,j))
    draw(result)
    for info,*_ in result:
        print(json.dumps(info,default=float))
