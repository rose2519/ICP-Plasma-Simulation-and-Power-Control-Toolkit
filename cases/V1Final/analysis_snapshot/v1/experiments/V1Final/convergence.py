"""Convergence and mesh sensitivity: common-radius comparisons, no spurious GCI."""
from post import *
def compare_saved(a,b):
    rows=[]
    for x in (75,84,110,249,460,662,811):
        aa,bb=section(a,x),section(b,x);end=min(aa['r'].max(),bb['r'].max(),84 if x>249 else 37.4)
        start=max(aa['r'][0],bb['r'][0]);r=np.linspace(start,end,400)
        row=dict(parent=a['name']+'/'+a['stem'].name,child=b['name']+'/'+b['stem'].name,x_mm=x,r_start_mm=start,r_end_mm=end)
        for key in ('T','U','V','P','H'):
            va=np.interp(r,aa['r'],aa[key]);vb=np.interp(r,bb['r'],bb[key]);delta=vb-va
            row[key+'_max_abs']=float(abs(delta).max());row[key+'_rms']=float(np.sqrt(np.mean(delta**2)));row[key+'_rms_relative_pct']=float(100*np.linalg.norm(delta)/max(np.linalg.norm(vb),1e-20))
        rows.append(row)
    return rows
def mesh_study(data):
    lookup={d['name']:d for d in data};grid=[lookup[k] for k in ('G0AR' if 'G0AR' in lookup else 'G0A','G1R' if 'G1R' in lookup else 'G1','G2R' if 'G2R' in lookup else 'G2') if k in lookup];figs=[];comparisons=[];meshes=[]
    for d in grid:
        edges=np.concatenate([np.linalg.norm(np.roll(p,-1,axis=0)-p,axis=1) for p in d['poly']])
        with h5py.File(Path(str(d['stem'])+'.cas.h5')) as h:
            z=h['meshes/1/cells/zoneTopology'];counts={int(i):int(b-a+1) for i,a,b in zip(z['id'][:],z['minId'][:],z['maxId'][:])}
        metric=d['metric'];meshes.append(dict(case=d['name'],fluid_cells=len(d['poly']),active_total_cells=sum(counts.get(i,0) for i in (10,11,12)),inactive_parent_cells=sum(n for i,n in counts.items() if i not in (10,11,12)),minimum_edge_mm=float(edges.min()),median_edge_mm=float(np.median(edges)),
            effective_h_mm=float(np.sqrt(sum(abs(np.cross(np.roll(p,-1,axis=0),p).sum())/2 for p in d['poly'])/len(d['poly']))),
            min_fluid_volume_m3=float(d['dv'].min()),max_fluid_volume_m3=float(d['dv'].max()),Tmax_K=metric['Tmax_K'],T662_nearest_K=metric['Tnear_x662_K'],
            T662_at_r3mm_K=float(np.interp(3,section(d,662)['r'],section(d,662)['T'])),first_cell_r662_mm=metric['first_radius_x662_mm'],T662_RMSE_K=metric['T662_RMSE5_K']))
    writecsv(OUT/'mesh_metrics.csv',meshes)
    for a,b in zip(grid,grid[1:]):comparisons+=compare_saved(a,b)
    writecsv(OUT/'mesh_profile_differences.csv',comparisons)
    if len(grid)>1:
        fig,axs=plt.subplots(2,2,figsize=(11.7,8),layout='constrained')
        for d,c in zip(grid,COLORS):
            for ax,x in zip(axs.ravel(),(75,84,460,662)):
                s=section(d,x);ax.plot(s['r'],s['T'],label=d['name']+f' ({len(d["poly"]):,} fluid)',color=c);ax.set(xlabel='r (mm)',ylabel='T (K)',xlim=(0,84 if x>=460 else 37.5),title=f'x = {x} mm');ax.grid(alpha=.2)
        axs[0,0].legend(fontsize=8,frameon=False);fig.suptitle('Local refinement sensitivity: same source, inlet, properties and wall closure')
        figs.append((savefig(fig,'grid_profiles'),'mesh','Grid profiles',''))
        fig,axs=plt.subplots(1,3,figsize=(12,4.5),layout='constrained');n=[m['fluid_cells'] for m in meshes]
        for ax,key,label in zip(axs,('Tmax_K','T662_at_r3mm_K','T662_RMSE_K'),('Torch maximum (K)','662 mm, r=3 mm (K)','Five-point RMSE (K)')):
            ax.plot(n,[m[key] for m in meshes],'o-');ax.set(xlabel='Fluid cells',ylabel=label);ax.grid(alpha=.2)
            for m in meshes:ax.annotate(m['case'],(m['fluid_cells'],m[key]),xytext=(3,5),textcoords='offset points',fontsize=8)
        fig.suptitle('Mesh dependence; nonuniform local refinement does not establish a formal GCI')
        figs.append((savefig(fig,'grid_metric_trends'),'mesh','Grid metrics',''))
    return figs
def checkpoint_stability(labels):
    rows=[];checkpoint_metrics=[];checks=[]
    for label in labels:
        folder=ROOT/label
        if not folder.exists():folder=ROOT.parent/'Chamber15'/label
        paths=sorted(folder.glob('step[0-9]*.cas.h5'),key=lambda p:int(p.name.split('.')[0][4:]))
        if not paths:paths=sorted(folder.glob('checkpoint[0-9]*.cas.h5'),key=lambda p:int(p.name.split('.')[0][10:]))
        c90=(folder/'resumed400.cas.h5').exists()
        if c90:paths=[folder/(s+'.cas.h5') for s in ('m18_p30000','fixed400','resumed400')]
        if not paths:continue
        selected=paths[-3:];ds=[load(Path(str(p)[:-7]),label=label) for p in selected]
        for d in ds:checkpoint_metrics.append(d['metric'])
        for a,b in zip(ds,ds[1:]):rows+=compare_saved(a,b)
        d=ds[-1];m=d['metric'];spans={k:m.get('last1000_'+k+'_span_pct',float('inf')) for k in ('Tmax_K','Umax_ms','P20_W','back_kg_s')}
        mass=abs(m['mass_gap_kg_s'])/max(abs(m['inlet_kg_s']),1e-20);energy=abs(m['heat_gap_W'])/m['target_W']
        stop=any((folder/f).exists() for f in ('ERROR.txt','stopped.cas.h5','failure.cas.h5'))
        number=re.search(r'(\d+)$',d['stem'].name)
        passed=(not stop and (c90 or (number and int(number[1])>=5000)) and max(spans.values())<.1 and mass<.001 and energy<.005)
        checks.append(dict(case=label,checkpoint=d['stem'].name,passed_numeric_screen=passed,failed_or_interrupted=stop,mass_relative_gap=mass,energy_relative_gap=energy,last1000_span_pct=spans,
            criterion_origin='Agent numerical screening: >=5000 steps, <0.1% spans/mass gap, <0.5% energy gap; not physical validation or user-prescribed acceptance limits'))
    writecsv(OUT/'checkpoint_profile_differences.csv',rows)
    if checkpoint_metrics:
        keys=list(dict.fromkeys(k for r in checkpoint_metrics for k in r));writecsv(OUT/'checkpoint_metrics.csv',[{k:r.get(k,'') for k in keys} for r in checkpoint_metrics])
    (OUT/'numeric_screen.json').write_text(json.dumps(checks,indent=2),encoding='utf8');return checks

def restart_differences(data):
    lookup={d['name']:d for d in data};rows=[];profiles=[]
    for first,second in [('G0A','G0AR'),('G1','G1R'),('G2','G2R'),('C90Full','C90FullR'),('G0AR','PRepro'),('C90FullR','EMRepro')]:
        if first not in lookup or second not in lookup:continue
        a,b=lookup[first],lookup[second]
        if len(a['xy'])!=len(b['xy']) or np.max(abs(a['xy']-b['xy']))>1e-9:continue
        source_hashes=lambda d:{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (d['stem'].parent/'main_udf.c',d['stem'].parent/'air_property_0_1atm.c')}
        delta=b['field']['T']-a['field']['T'];dv=b['dv']
        row=dict(parent=first,parent_checkpoint=a['stem'].name,restart=second,restart_checkpoint=b['stem'].name,
            identical_source_pair=source_hashes(a)==source_hashes(b),T_max_abs_K=float(abs(delta).max()),T_volume_RMS_K=float(np.sqrt((dv@(delta*delta))/dv.sum())),
            U_max_abs_ms=float(abs(b['field']['U']-a['field']['U']).max()),P_max_abs_Pa=float(abs(b['field']['P']-a['field']['P']).max()),H_max_abs_Jkg=float(abs(b['field']['H']-a['field']['H']).max()))
        section_rows=compare_saved(a,b);profiles+=section_rows
        row['T662_profile_max_abs_K']=next(r['T_max_abs'] for r in section_rows if r['x_mm']==662)
        rows.append(row)
    writecsv(OUT/'restart_field_differences.csv',rows);writecsv(OUT/'restart_profile_differences.csv',profiles)
    return rows
