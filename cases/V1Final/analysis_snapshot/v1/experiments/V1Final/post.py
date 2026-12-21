"""Saved-field audit and publication figures; never infer fields from monitor tails."""
from pathlib import Path
import csv,hashlib,json,re,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection,LineCollection
from matplotlib.colors import Normalize,SymLogNorm,LogNorm
from scipy.interpolate import LinearNDInterpolator
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[2]
sys.path[:0]=[str(ROOT.parent/'C90/deps'),str(ROOT.parent/'Yu14Match')]
from analyze import geometry as raw_geometry
import h5py
OUT=REPO/'v1/RESULTS/V1Final';OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':165})
COLORS=['#126782','#d46b35','#4b9563','#7851a9','#d09a22','#53697b']
_geometry_cache={}
_section_cache={}
def geometry(path):
    fingerprint=hashlib.sha256()
    with h5py.File(path) as h:
        def include(name,obj):
            if isinstance(obj,h5py.Dataset) and obj.dtype.kind in 'iufb':
                fingerprint.update(name.encode());fingerprint.update(np.asarray(obj.shape,dtype=np.int64).tobytes());fingerprint.update(obj[:].tobytes() if obj.shape else np.asarray(obj[()]).tobytes())
        h['meshes/1'].visititems(include)
    key=fingerprint.hexdigest()
    if key not in _geometry_cache:_geometry_cache[key]=raw_geometry(path)
    return _geometry_cache[key]
def writecsv(path,rows):
    if not rows:return
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def scalar(g,key,a,b):
    result=[]
    for d in sorted(g['cells/SV_'+key].values(),key=lambda x:x.attrs['minId'][0]):
        start,end=map(int,(d.attrs['minId'][0],d.attrs['maxId'][0]));lo,hi=max(a,start),min(b,end)
        if lo<=hi:result.append(d[lo-start:hi-start+1])
    result=np.concatenate(result);assert len(result)==b-a+1
    return result
def load(stem,label=None):
    stem=Path(stem);a,b,xy,dv,poly,zones,faces=geometry(Path(str(stem)+'.cas.h5'))
    with h5py.File(str(stem)+'.dat.h5') as h:
        g=h['results/1/phase-1'];field={k:scalar(g,k,a,b) for k in ['T','U','V','P','H','UDM_I']}
        for k in ['DENSITY','MU_LAM','K_L','CP','UDS_0','UDS_1']:
            if 'SV_'+k in g['cells']:field[k]=scalar(g,k,a,b)
        flux={}
        for var in ['FLUX','HEAT_FLUX']:
            arr=np.zeros(max(sl.stop for sl in zones.values()))
            for d in g['faces/SV_'+var].values():arr[int(d.attrs['minId'][0])-1:int(d.attrs['maxId'][0])]=d[:]*2*np.pi
            flux[var]=arr
    f=field;udm=f['UDM_I'];T=f['T'];U=f['U'];V=f['V'];P=f['P'];H=f['H']
    for key in ('T','U','V','P','H'):assert np.isfinite(f[key]).all(),(stem,key,'nonfinite physical field')
    assert np.isfinite(udm[:,[0,7,8,9,20]]).all() and T.min()>0 and P.min()>0
    name=label or stem.parent.name;cfgp=stem.parent/'manifest.json'
    cfg=json.loads(cfgp.read_text(encoding='utf8')) if cfgp.exists() else {}
    params=cfg.get('vars',{})
    raw=stem.parent/'run_manifest.json'
    if raw.exists():params=json.loads(raw.read_text(encoding='utf8')).get('parameters',{})
    baseline=REPO/'v1/1.3/C90_18/C90_18'
    if stem.resolve()==baseline.resolve():
        fingerprints={name:sha for sha,name in (line.split() for line in (baseline.parent/'SHA256SUMS.txt').read_text().splitlines())}
        for ext in ('.cas.h5','.dat.h5'):
            p=Path(str(stem)+ext);assert hashlib.sha256(p.read_bytes()).hexdigest()==fingerprints[p.name]
        params=dict(inlet='annular',model='em',power=30000.,flow=.0018,viscous='original',thermo='original')
    power=float(params.get('power',90));power=power*300 if power<1000 else power
    model=params.get('model',params.get('source','prescribed'))
    inlet_ids=(15,16) if params.get('inlet','full')=='full' else (15,)
    inlet=-sum(flux['FLUX'][zones[z]].sum() for z in inlet_ids);out=flux['FLUX'][zones[14]]
    out_faces=faces[14];out_areas=2*np.pi*out_faces[:,:,1].mean(axis=1)*np.linalg.norm(out_faces[:,1]-out_faces[:,0],axis=1)
    source=float(dv@udm[:,20]);raw_power=float(dv@udm[:,7]);heat=float(sum(flux['HEAT_FLUX'][zones[z]].sum() for z in (14,15,16,18,19)))
    j=int(T.argmax());k=int(udm[:,20].argmax())
    metric=dict(case=name,checkpoint=stem.name,model=model,fluid_cells=len(T),target_W=power,
        inlet_kg_s=float(inlet),outlet_net_kg_s=float(out.sum()),backflow_kg_s=float(-out[out<0].sum()),outlet_gross_positive_kg_s=float(out[out>0].sum()),
        backflow_area_pct=float(100*out_areas[out<0].sum()/out_areas.sum()),backflow_faces=int((out<0).sum()),outlet_faces=len(out),
        mass_gap_kg_s=float(inlet-out.sum()),P7_W=raw_power,P20_W=source,heat_gap_W=source+heat,
        wall_loss_W=-float(sum(flux['HEAT_FLUX'][zones[z]].sum() for z in (18,19))),
        outlet_net_heat_W=-float(flux['HEAT_FLUX'][zones[14]].sum()),
        Tmin_K=float(T.min()),Tmax_K=float(T[j]),Tpeak_x_mm=float(xy[j,0]),Tpeak_r_mm=float(xy[j,1]),
        qmax_W_m3=float(udm[k,20]),qpeak_x_mm=float(xy[k,0]),qpeak_r_mm=float(xy[k,1]),
        qcentroid_x_mm=float((dv*udm[:,20])@xy[:,0]/source),qcentroid_r_mm=float((dv*udm[:,20])@xy[:,1]/source),
        Umin_m_s=float(U.min()),Umax_m_s=float(U.max()),Pmin_Pa=float(P.min()),Pmax_Pa=float(P.max()),
        current_peak_A=float(udm[:,5].max()),Fr_min_N_m3=float(udm[:,8].min()),Fr_max_N_m3=float(udm[:,8].max()),Fx_min_N_m3=float(udm[:,9].min()),Fx_max_N_m3=float(udm[:,9].max()),
        integrated_Fx_N=float(dv@udm[:,9]),Fx_positive_integral_N=float(dv@np.maximum(udm[:,9],0)),Fx_negative_integral_N=float(dv@np.minimum(udm[:,9],0)),radial_scalar_integral_N=float(dv@udm[:,8]),Fr_positive_scalar_N=float(dv@np.maximum(udm[:,8],0)))
    metric['Lorentz_work_diagnostic_W']=float(dv@(udm[:,9]*U+udm[:,8]*V))
    metric['Fr_to_abs_Fx_peak_ratio']=float(abs(udm[:,8].min())/max(abs(udm[:,9]).max(),1e-30))
    native=Path(str(stem)+'.txt')
    if native.exists():
        text=native.read_text(encoding='utf8');net=re.findall(r'^\s*Net\s+(\S+)',text,re.M)
        if len(net)>=2:
            metric['native_heat_gap_W']=float(net[0]);metric['native_mass_gap_kg_s']=float(net[1])
            s=re.search(r'User Energy Source\s+(\S+)',text)
            assert abs(source-float(s[1]))<.15
            assert abs(source+heat-float(net[0]))<.15
            assert abs(metric['mass_gap_kg_s']-float(net[1]))<1e-8
    data=dict(stem=stem,name=name,metric=metric,xy=xy,dv=dv,poly=poly,zones=zones,faces=faces,field=field,flux=flux,params=params)
    for x in (68,75,84,110,249,460,662,811):
        sec=section(data,x);metric[f'Tnear_x{x}_K']=float(sec['T'][0]);metric[f'first_radius_x{x}_mm']=float(sec['r'][0])
    ref=np.genfromtxt(REPO/'v1/experiments/Paper14/fujita2008_fig11_air_temperature.csv',delimiter=',',names=True,encoding='utf-8-sig')
    sec=section(data,662);sample=np.interp(ref['r_mm'],sec['r'],sec['T']);bias=sample-ref['temperature_K']
    metric.update(T662_RMSE5_K=float(np.sqrt(np.mean(bias**2))),T662_bias5_K=float(bias.mean()),T662_in_bar=int(((sample>=ref['bar_low_K'])&(sample<=ref['bar_high_K'])).sum()))
    r,t=np.loadtxt(REPO/'v1/RESULTS/Yu14Match/yu2014_fig12_computed.csv',delimiter=',',skiprows=1).T
    metric['T662_paper_curve_RMSE_K']=float(np.sqrt(np.mean((np.interp(r,sec['r'],sec['T'])-t)**2)))
    hist=stem.parent/'c90.csv'
    if hist.exists():
        h=np.atleast_1d(np.genfromtxt(hist,delimiter=',',names=True));metric['monitor_total_rows_in_file']=len(h)
        match=re.fullmatch(r'(?:step|checkpoint)(\d+)',stem.name)
        if match:h=h[h['step']<=int(match[1])]
        elif re.fullmatch(r'm\d+_p\d+',stem.name):h=h[h['step']<=int(params.get('steps',5000))]
        elif stem.name=='fixed400':h=h[h['step']<=int(params.get('steps',5000))+400]
        elif stem.name=='resumed400':h=h[h['step']<=int(params.get('steps',5000))+800]
        data['history']=h
        for k in ('Tmax_K','Umax_ms','P7_W','P20_W','I_A','back_kg_s'):
            y=np.atleast_1d(h[k])[-1000:];metric['last1000_'+k+'_span_pct']=float(100*np.ptp(y)/max(abs(y.mean()),1e-12))
        metric['monitor_rows']=len(np.atleast_1d(h));metric['monitor_last_iter']=int(np.atleast_1d(h['iter'])[-1])
    return data
def section(data,x):
    key=(id(data['poly']),float(x))
    if key not in _section_cache:
        rows=[]
        for j,p in enumerate(data['poly']):
            end=np.roll(p,-1,axis=0);mask=(p[:,0]>x)!=(end[:,0]>x)
            if mask.sum()!=2:continue
            origin=p[mask];delta=end[mask]-origin;r=origin[:,1]+(x-origin[:,0])*delta[:,1]/delta[:,0]
            rows.append((r.mean(),j,float(r.min()),float(r.max())))
        _section_cache[key]=np.array(sorted(rows))
    arr=_section_cache[key];ids=arr[:,1].astype(int)
    return dict(r=arr[:,0],lo=arr[:,2],hi=arr[:,3],ids=ids,**{k:v[ids] for k,v in data['field'].items()})
def savefig(fig,name):
    engine=fig.get_layout_engine()
    if engine is not None:engine.set(rect=(0,.035,1,.965))
    fig.text(.01,.008,'Project simulation / analysis; literature and experimental data are identified in the legend.',fontsize=7,color='#506775')
    p=OUT/(name+'.png');fig.savefig(p,dpi=165);plt.close(fig);return p.name
def maps(d,variables=None):
    f=d['field'];u=f['UDM_I'];name=d['name'];result=[]
    fields={'Temperature':(f['T'],'K','inferno',None),'Pressure':(f['P'],'Pa absolute','viridis',None),
        'Pressure_excess':(f['P']-10000,'Pa above 10 kPa','coolwarm',None),
        'Axial_velocity':(f['U'],'m/s','coolwarm',None),'Radial_velocity':(f['V'],'m/s','coolwarm',None),
        'Speed':(np.hypot(f['U'],f['V']),'m/s','viridis',None),'Enthalpy':(f['H']/1e6,'MJ/kg, Fluent reference','plasma',None),
        'Applied_heat':(u[:,20]/1e9,'GW/m3','inferno',None),'Conductivity':(np.maximum(u[:,0],1e-4),'S/m; display floor 1e-4','viridis',LogNorm(1e-4,max(1,float(u[:,0].max())))),
        'Lorentz_radial':(u[:,8],'N/m3','coolwarm',None),'Lorentz_axial':(u[:,9],'N/m3','coolwarm',None)}
    if 'DENSITY' in f:fields['Density']=(f['DENSITY'],'kg/m3','viridis',None)
    if 'MU_LAM' in f:fields['Viscosity']=(f['MU_LAM'],'Pa s','viridis',None)
    if d['metric']['model']=='em':
        fields.update(Etheta_peak=(np.hypot(u[:,12],u[:,13]),'V/m peak','magma',None),
            Jtheta_peak=(np.hypot(u[:,14],u[:,15]),'A/m2 peak','magma',None),
            B_peak=(np.sqrt(np.sum(u[:,16:20]**2,axis=1)),'T, sqrt(sum complex components squared)','viridis',None),
            Bx_peak=(np.hypot(u[:,16],u[:,17]),'T peak','viridis',None),Br_peak=(np.hypot(u[:,18],u[:,19]),'T peak','viridis',None),
            Raw_heat=(u[:,7]/1e9,'GW/m3','inferno',None))
        if 'UDS_0' in f and 'UDS_1' in f:
            fields.update(A_real=(f['UDS_0'],'T m peak phasor real','coolwarm',None),A_imag=(f['UDS_1'],'T m peak phasor imaginary','coolwarm',None),A_magnitude=(np.hypot(f['UDS_0'],f['UDS_1']),'T m peak amplitude','viridis',None))
    for key,(values,unit,cmap,norm) in fields.items():
        if variables and key not in variables:continue
        if key.startswith('Lorentz') and d['metric']['model']!='em':continue
        fig,axs=plt.subplots(2,1,figsize=(11.5,7.1),layout='constrained')
        if norm is None:
            vmin,vmax=float(values.min()),float(values.max())
            if cmap=='coolwarm':vmax=max(abs(vmin),abs(vmax),1e-12);vmin=-vmax
            norm=Normalize(vmin,vmax if vmax>vmin else vmin+1)
        for ax,lim in zip(axs,[(0,816,0,375),(0,260,0,45)]):
            pc=PolyCollection(d['poly'],array=values,cmap=cmap,norm=norm,edgecolors='none',linewidths=0,antialiaseds=False,rasterized=True)
            ax.add_collection(pc);ax.set(xlim=lim[:2],ylim=lim[2:],xlabel='x (mm)',ylabel='r (mm)')
            ax.axvline(662,ls='--',color='#7a9bac',lw=.6)
            for z in (14,15,16,18,19):ax.add_collection(LineCollection(d['faces'][z]*1000,colors='#43606b',linewidths=.45))
            fig.colorbar(pc,ax=ax,label=unit,shrink=.9)
        fig.suptitle(f'{name} / {d["stem"].name} | {key.replace("_"," ")} | full chamber and torch',fontsize=13)
        result.append((savefig(fig,name+'_'+key),name,key,unit))
    return result
def profiles(data):
    result=[];rows=[]
    for x in (68,75,84,110,249,460,662,811):
        for fields,title,units in [(('T','P','U','H'),'thermal_flow',('K','Pa','m/s','MJ/kg')),(('Q','SIG','FR','FX'),'source_force',('GW/m3','S/m','N/m3','N/m3'))]:
            fig,axs=plt.subplots(2,2,figsize=(11.3,7),layout='constrained')
            for d,color in zip(data,COLORS):
                s=section(d,x);u=s['UDM_I'];values={'Q':u[:,20]/1e9,'SIG':u[:,0],'FR':u[:,8],'FX':u[:,9]}
                values.update({k:s[k]/(1e6 if k=='H' else 1) for k in ('T','P','U','H')})
                for ax,key,unit in zip(axs.ravel(),fields,units):ax.plot(s['r'],values[key],label=d['name'],lw=1.5,color=color);ax.set(xlabel='r (mm)',ylabel=key+' ('+unit+')',xlim=(0,84 if x>=460 else 37.5));ax.grid(alpha=.2)
                if title=='thermal_flow':
                    for i,r in enumerate(s['r']):rows.append(dict(case=d['name'],x_mm=x,r_mm=r,T_K=s['T'][i],P_Pa=s['P'][i],U_m_s=s['U'][i],V_m_s=s['V'][i],H_J_kg=s['H'][i]))
            axs[0,0].legend(frameon=False,fontsize=8);fig.suptitle(f'x = {x} mm | {title.replace("_"," ")} | cell intersection samples')
            result.append((savefig(fig,f'profiles_{x}_{title}'),'compare',f'{x} mm profiles',''))
    writecsv(OUT/'profiles.csv',rows);return result
def histories(data):
    result=[]
    for d in data:
        if 'history' not in d:continue
        h=d['history'];fig,axs=plt.subplots(3,2,figsize=(11.6,9),layout='constrained')
        for ax,key in zip(axs.ravel(),('Tmax_K','Umax_ms','P7_W','P20_W','I_A','back_kg_s')):
            ax.plot(h['step'],h[key],color=COLORS[0],lw=.9);ax.set(xlabel='Local adjust callback step',ylabel=key);ax.grid(alpha=.2)
            ax.axvspan(max(0,len(h)-1000),len(h),color='#c8dce1',alpha=.4)
            y=h[key];mean=float(np.mean(y));minimum_span=max(abs(mean)*.004,1 if key=='I_A' else 1e-9)
            if np.ptp(y)<minimum_span:ax.set_ylim(mean-minimum_span/2,mean+minimum_span/2)
            ax.ticklabel_format(axis='y',useOffset=False)
        fig.suptitle(d['name']+' | full monitor history; shaded = last 1000 callbacks')
        result.append((savefig(fig,d['name']+'_history'),d['name'],'history',''))
    return result
def meshes(data):
    result=[]
    for d in data:
        fig,axs=plt.subplots(2,1,figsize=(11.5,7),layout='constrained')
        for ax,lim in zip(axs,[(0,816,0,375),(45,95,0,40)]):
            p=[p for p in d['poly'] if p[:,0].min()<lim[1] and p[:,0].max()>lim[0] and p[:,1].min()<lim[3]]
            ax.add_collection(PolyCollection(p,facecolors='#edf4f7',edgecolors='#33586b',linewidths=.18));ax.set(xlim=lim[:2],ylim=lim[2:],xlabel='x (mm)',ylabel='r (mm)')
        fig.suptitle(f'{d["name"]}: {len(d["poly"]):,} fluid cells; full domain and heating zone')
        result.append((savefig(fig,d['name']+'_mesh'),d['name'],'mesh',''))
    return result
if __name__=='__main__':
    ds=[load(Path(v)) for v in sys.argv[1:]]
    rows=[d['metric'] for d in ds];keys=list(dict.fromkeys(k for r in rows for k in r));writecsv(OUT/'metrics.csv',[{k:r.get(k,'') for k in keys} for r in rows])
    figs=histories(ds)+meshes(ds)+profiles(ds)
    for d in ds:figs+=maps(d)
    (OUT/'figures.json').write_text(json.dumps(figs,indent=2),encoding='utf8')
    print('DONE',len(figs),'figures',flush=True)
