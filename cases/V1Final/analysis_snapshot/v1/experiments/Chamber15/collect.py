"""Read-only audit of Chamber15; distinguish 5000-step fields from CSV tails."""
from pathlib import Path
import csv, hashlib, json, re, sys
import numpy as np

root = Path(__file__).resolve().parent
repo = root.parents[2]
sys.path[:0] = [str(root.parent/'C90/deps'), str(repo/'cases/C90')]
import audit, h5py
out = repo/'v1/RESULTS/Chamber15'
out.mkdir(exist_ok=True)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def write(name, rows):
    if rows:
        with (out/name).open('w', encoding='utf-8-sig', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def cut(polys, xx):
    rows=[]
    for i,p in enumerate(polys):
        b=np.roll(p,-1,axis=0); m=(p[:,0]>xx)!=(b[:,0]>xx)
        if m.sum()!=2: continue
        l=p[m]; d=b[m]-l
        rr=l[:,1]+(xx-l[:,0])*d[:,1]/d[:,0]
        rows.append((rr.mean(),i))
    rr,ix=np.array(sorted(rows)).T
    return rr,ix.astype(int)

def collect():
    summaries=[]; sections=[]; fingerprints={}; states={}; traces={}; pending=[]
    geometry=audit.geom(repo/'v1/1.3/C90_18/C90_18.cas.h5')
    xy,dv,polys,zones=geometry; dv=dv[-8461:]; polys=polys[-8461:]; xy=xy[-8461:]*1000
    cuts={xx:cut(polys,xx) for xx in (51,68,75,84,110,250,460,662)}
    for folder in sorted(root.iterdir()):
        f=folder/'c90.csv'
        if not f.is_file(): continue
        z=np.atleast_1d(np.genfromtxt(f,delimiter=',',names=True)); traces[folder.name]=z
        checkpoint=list(folder.glob('m*_p*.dat.h5'))
        if not checkpoint:
            pending.append(dict(case=folder.name,rows=len(z),last_step=int(z['step'][-1]),status='no final checkpoint'))
            continue
        for data in checkpoint:
            stem=Path(str(data)[:-7]); case=Path(str(stem)+'.cas.h5')
            if not case.exists(): continue
            m,p=map(int,re.findall(r'\d+',stem.name)); a,faces=audit.field(stem)
            with h5py.File(data) as h:
                a['H']=h['results/1/phase-1/cells/SV_H/1'][:][-8461:]
            u=a['UDM_I']; fixed=np.flatnonzero(z['fixed']==1)
            end=int(fixed[0]) if len(fixed) else len(z)
            window=z[max(0,end-1000):end]
            hold=z[end:min(end+400,len(z))]
            hold=hold[hold['fixed']==1]
            def drift(key):
                v=window[key]; return float(np.ptp(v)/max(abs(np.mean(v)),1e-20)*100)
            manifest=json.loads((folder/'run_manifest.json').read_text(encoding='utf8')) if (folder/'run_manifest.json').exists() else {}
            inlet=-faces['FLUX'][zones[15]].sum()
            if manifest.get('parameters',{}).get('inlet')=='full':inlet-=faces['FLUX'][zones[16]].sum()
            outlet=faces['FLUX'][zones[14]]
            losses={str(b):float(-faces['HEAT_FLUX'][zones[b]].sum()) for b in (14,15,16,18,19)}
            p7=float(dv@u[:,7]); p20=float(dv@u[:,20]); gap=p20-sum(losses.values())
            imax=int(a['T'].argmax()); iq=int(u[:,20].argmax())
            prescribed=(manifest.get('parameters',{}).get('source')=='paper' if manifest else folder.name[:1] in ('R','L'))
            hold_error=float(np.max(np.abs(hold['P20_W']-p))/p*100) if len(hold) else None
            mass_error=float(abs(inlet-outlet.sum())/inlet*100)
            numerical=(end>=5000 and len(window)==1000 and drift('Tmax_K')<.1 and drift('Umax_ms')<.1
                       and (prescribed or drift('I_A')<.1) and mass_error<.1 and abs(gap)/p<.005)
            row=dict(case=folder.name,checkpoint=stem.relative_to(repo).as_posix(),checkpoint_step=end,csv_tail_step=int(z['step'][-1]),
                     diagnostic_steps=len(z)-end,fixed_steps=len(hold),resumed_steps=max(0,len(z)-end-len(hold)),prescribed=prescribed,inlet_model=manifest.get('parameters',{}).get('inlet','annular'),target_W=p,inlet_kg_s=float(inlet),net_mass_error_pct=mass_error,
                     P7_W=p7,P20_W=p20,native_boundary_loss_W=sum(losses.values()),energy_gap_W=gap,
                     wall_loss_W=losses['18']+losses['19'],back_gs=float(-outlet[outlet<0].sum()*1000),
                     Ipeak_A=float(u[0,5]),Tmax_K=float(a['T'][imax]),xT_mm=float(xy[imax,0]),rT_mm=float(xy[imax,1]),
                     xq_mm=float(xy[iq,0]),rq_mm=float(xy[iq,1]),Ispan_pct=drift('I_A'),Tspan_pct=drift('Tmax_K'),
                     Uspan_pct=drift('Umax_ms'),backspan_pct=drift('back_kg_s'),fixed400_max_pct=hold_error,
                     numerical_screen=bool(numerical),section_history_verified=False)
            for xx,(rr,ix) in cuts.items():
                row[f'T{xx}_K']=float(a['T'][ix[0]])
                for radius,i in zip(rr,ix):
                    sections.append(dict(case=folder.name,checkpoint_step=end,x_mm=xx,r_mm=radius,T_K=a['T'][i],
                                         P_Pa=a['P'][i],Ux_ms=a['U'][i],Ur_ms=a['V'][i],H_Jkg=a['H'][i],
                                         q7_Wm3=u[i,7],q20_Wm3=u[i,20],sigma_Sm=u[i,0]))
            # A final CSV row is an ADJUST sample before its solve; tolerate that timing explicitly.
            assert abs(float(z['Tmax_K'][end-1])-row['Tmax_K'])<max(2.,row['Tmax_K']*.001), folder
            assert abs(inlet-m/10000)<1e-8 and abs(p7-p)<1., folder
            for q in (case,data,folder/'main_udf.c',folder/'air_property_0_1atm.c'):
                fingerprints[q.relative_to(repo).as_posix()]=sha(q)
            history=folder/'section_history.csv'
            if history.exists():
                h=np.atleast_1d(np.genfromtxt(history,delimiter=',',names=True)); hw=h[(h['step']>end-1000)&(h['step']<=end)]
                spans=[]; uspans=[]
                for xx in (75,110,460,662):
                    hx=hw[hw['x_mm']==xx]
                    if not len(hx):continue
                    for radius in (np.min(hx['r_mm']),hx['r_mm'][np.argmin(abs(hx['r_mm']-15))]):
                        local=hx[hx['r_mm']==radius]
                        if len(local)>=5:
                            spans.append(float(np.ptp(local['T_K'])/np.mean(local['T_K'])*100))
                            uspans.append(float(np.ptp(local['Ux_ms'])/max(abs(np.mean(local['Ux_ms'])),1.)*100))
                row['section_history_verified']=bool(len(spans)==8 and max(spans)<.1 and max(uspans)<.1)
            summaries.append(row); states[folder.name]=a
    write('summary.csv',summaries); write('sections.csv',sections); write('pending.csv',pending)
    (out/'SHA256.json').write_text(json.dumps(fingerprints,indent=2),encoding='ascii')
    (out/'audit.json').write_text(json.dumps(dict(summary=summaries,pending=pending),indent=2),encoding='utf-8')
    return geometry,summaries,sections,traces,states

if __name__=='__main__':
    for r in collect()[1]:
        print(r['case'], 'steps',r['checkpoint_step'], 'tail',r['csv_tail_step'],
              *[f'{k}={r[k]:.5g}' for k in ('Tmax_K','T460_K','T662_K','energy_gap_W','Tspan_pct','Uspan_pct')],
              'screen',r['numerical_screen'])
