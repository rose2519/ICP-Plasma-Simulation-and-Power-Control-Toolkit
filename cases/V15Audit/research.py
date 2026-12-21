"""New frozen-temperature conductivity crossover; never changes delivered fields."""
from pathlib import Path
import sys,json,re,hashlib,csv
R=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(R/'v1/experiments/V1Final'))
from post import load,writecsv,np,plt
sys.path.insert(0,str(R/'v1/experiments/Chamber15'))
from frozen_compare import auxiliary
from collect import audit
O=R/'v1/RESULTS/V15Audit';O.mkdir(parents=True,exist_ok=True)
def table(model):
 p=R/'src/udf'/model/'air_property_0_1atm.c';s=p.read_text()
 def a(name):return np.array([float(x) for x in re.search(r'\b'+name+r'\[AIR_N\]\s*=\s*\{(.*?)\}',s,re.S)[1].replace('\n','').split(',') if x.strip()])
 return {k:a('air_'+k) for k in ('T','sigma','cp','H','rho','mu','k')}
tables={k:table(v) for k,v in [('original','c90_full_inlet'),('LTE','q01_prescribed')]}
rows=[];provenance=[]
states={'C90FullR':R/'v1/experiments/Chamber15/C90FullR/resumed400','G0AR':R/'v1/experiments/V1Final/G0AR/step5000','EM01_saved3000':R/'v1/experiments/V1Final/EM01/step3000','EM02_saved5000':R/'v1/experiments/V1Final/EM02/step5000'}
for label,stem in states.items():
 d=load(stem,label);g=audit.geom(str(stem)+'.cas.h5');T=d['field']['T'];dv=g[1][-len(T):]
 provenance.append(dict(case=label,stem=str(stem),files={ext:hashlib.sha256(Path(str(stem)+ext).read_bytes()).hexdigest() for ext in ('.cas.h5','.dat.h5')}))
 for name,t in tables.items():
  sig=np.interp(T,t['T'],t['sigma']);s=np.r_[np.zeros(3761),sig];z=auxiliary(g,s,1);K=z['K']
  rows.append(dict(case=label,table=name,K_W_Apeak2=K,R_effective_ohm=2*K,I_for_27kW_A=float(np.sqrt(27000/K)),I_for_30kW_A=float(np.sqrt(30000/K)),Tmin_K=float(T.min()),Tmax_K=float(T.max()),outside_table_cells=int(((T<t['T'][0])|(T>t['T'][-1])).sum()),sigma_volume_mean_Sm=float(sig@dv/dv.sum()),linear_residual=z['residual']))
  print(rows[-1],flush=True)
writecsv(O/'frozen_crossover.csv',rows)
curve=[dict(case=a['case'],table=a['table'],I_peak_A=i,P_W=a['K_W_Apeak2']*i*i) for a in rows for i in (300,400,500,600,800,2000)]
writecsv(O/'frozen_current_sweep.csv',curve)
fig,axs=plt.subplots(1,2,figsize=(12,4),layout='constrained')
for name,c in [('original','#126782'),('LTE','#d46b35')]:
 a=[x for x in rows if x['table']==name];axs[0].plot([x['case'] for x in a],[x['K_W_Apeak2'] for x in a],'o-',label=name,color=c)
 axs[1].semilogy(tables[name]['T'],np.maximum(tables[name]['sigma'],1e-100),label=name,color=c)
axs[0].set(ylabel='K = P / I_peak^2 (W/A^2)',yscale='log');axs[0].tick_params(axis='x',rotation=20)
axs[1].set(xlim=(300,15000),ylim=(1e-8,1e5),xlabel='T (K)',ylabel='Conductivity (S/m)')
for ax in axs:ax.legend();ax.grid(alpha=.2)
fig.savefig(O/'frozen_crossover.png',dpi=180);plt.close(fig)
props=[]
for name,t in tables.items():
 for v in ('sigma','rho','mu','k','cp'):
  inside=(t['T']>=300)&(t['T']<=15000);a=t[v][inside]
  props.append(dict(table=name,property=v,min=float(a.min()),max=float(a.max()),negative_nodes=int((a<0).sum())))
writecsv(O/'property_signs.csv',props)
(O/'provenance.json').write_text(json.dumps(dict(states=provenance,scope='Frozen temperature, same RF geometry/coil/formula; conductivity table crossover only, not coupled CFD and not ignition'),indent=2),encoding='utf8')
