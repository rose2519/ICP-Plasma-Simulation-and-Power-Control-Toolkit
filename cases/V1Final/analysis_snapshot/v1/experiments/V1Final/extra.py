"""Cross-case benchmarks and physics audits for the final saved-field report."""
from post import *
def benchmarks(data):
    figs=[];table=[]
    ref=np.genfromtxt(REPO/'v1/experiments/Paper14/fujita2008_fig11_air_temperature.csv',delimiter=',',names=True,encoding='utf-8-sig')
    paper=np.loadtxt(REPO/'v1/RESULTS/Yu14Match/yu2014_fig12_computed.csv',delimiter=',',skiprows=1)
    fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    for ax in axs:
        ax.errorbar(ref['r_mm'],ref['temperature_K'],yerr=[ref['temperature_K']-ref['bar_low_K'],ref['bar_high_K']-ref['temperature_K']],fmt='ko',capsize=4,label='Fujita 2008 Fig.11 (1.8 g/s)')
        ax.plot(*paper.T,'--',color='#738795',label='Yu 2014 Fig.12 calculation (digitized)')
        for d,c in zip(data,COLORS):
            if abs(d['metric']['inlet_kg_s']-.0018)>1e-7 or abs(d['metric']['target_W']-27000)>1:continue
            s=section(d,662);ax.plot(s['r'],s['T'],label=d['name'],color=c)
        ax.set(xlabel='r (mm)',ylabel='T (K)',xlim=(0,84 if ax is axs[0] else 34));ax.grid(alpha=.2)
    axs[0].legend(fontsize=7,frameon=False);fig.suptitle('Primary benchmark: 90 kW panel / 27 kW deposited, 1.8 g/s, 10 kPa, x=662 mm')
    figs.append((savefig(fig,'benchmark_662'),'compare','Primary benchmark',''))
    for d in data:
        s=section(d,662);sample=np.interp(ref['r_mm'],s['r'],s['T'])
        for r,t,v,lo,hi in zip(ref['r_mm'],ref['temperature_K'],sample,ref['bar_low_K'],ref['bar_high_K']):
            table.append(dict(case=d['name'],x_mm=662,r_mm=r,experiment_K=t,bar_low_K=lo,bar_high_K=hi,model_K=v,bias_K=v-t,error_percent=100*(v-t)/t,within_bar=bool(lo<=v<=hi),matched_flow=abs(d['metric']['inlet_kg_s']-.0018)<1e-7))
    writecsv(OUT/'benchmark_points.csv',table)
    fig,axs=plt.subplots(1,2,figsize=(11.8,5),layout='constrained')
    for d,c in zip(data,COLORS):
        s=section(d,662);v=np.interp(ref['r_mm'],s['r'],s['T'])-ref['temperature_K']
        axs[0].plot(ref['r_mm'],v,'o-',color=c,label=d['name']);axs[1].plot(ref['r_mm'],100*v/ref['temperature_K'],'o-',color=c)
    for ax in axs:ax.axhline(0,color='#444',lw=.7);ax.grid(alpha=.2);ax.set(xlabel='r (mm)')
    axs[0].set_ylabel('Model - experiment (K)');axs[1].set_ylabel('Relative difference (%)');axs[0].legend(frameon=False,fontsize=8)
    fig.suptitle('Five measured points: signed deviations; only matched 1.8 g/s cases support quantitative validation')
    figs.append((savefig(fig,'benchmark_bias'),'compare','Signed temperature errors',''))
    # Area average and positive-flow weighted enthalpy within r=25 mm: definitions kept separate.
    enthalpy=[]
    rho_ref=np.genfromtxt(REPO/'v1/RESULTS/Chamber15/mpp_reference.csv',delimiter=',',names=True,encoding='utf-8-sig')
    for d in data:
        s=section(d,662);lo=np.minimum(s['lo'],25);hi=np.minimum(s['hi'],25);A=np.pi*np.maximum(0,hi**2-lo**2)*1e-6
        rho=s.get('DENSITY',np.interp(s['T'],rho_ref['T_K'],rho_ref['mpp_rho']));m=A*rho*np.maximum(s['U'],0)
        enthalpy.append(dict(case=d['name'],area_average_h_MJkg=float(A@s['H']/A.sum()/1e6),positive_mass_average_h_MJkg=float(m@s['H']/m.sum()/1e6),
            near_axis_h_MJkg=float(s['H'][0]/1e6),paper_computed_MJkg=13.31,paper_experimental_MJkg=13.7,paper_experimental_halfwidth=1.1,reference='Fluent sensible enthalpy relative to material reference; not spectroscopic total enthalpy equivalence'))
    writecsv(OUT/'enthalpy_25mm.csv',enthalpy)
    fig,ax=plt.subplots(figsize=(10.5,5),layout='constrained');ix=np.arange(len(enthalpy))
    ax.bar(ix-.18,[v['area_average_h_MJkg'] for v in enthalpy],.36,label='Area-weighted static h');ax.bar(ix+.18,[v['positive_mass_average_h_MJkg'] for v in enthalpy],.36,label='Positive-flow mass-weighted static h')
    ax.axhspan(12.6,14.8,color='#8aa89a',alpha=.2,label='Paper 13.7 +/- 1.1 MJ/kg (reference/definition caveat)');ax.axhline(13.31,ls='--',color='#555',label='Paper calculation 13.31 MJ/kg')
    ax.set(xticks=ix,xticklabels=[v['case'] for v in enthalpy],ylabel='h (MJ/kg)',title='x=662 mm, r<=25 mm: two averaging definitions');ax.legend(fontsize=8,frameon=False)
    figs.append((savefig(fig,'benchmark_enthalpy'),'compare','Enthalpy averages',''))
    # Wall/outlet power budget; one-sided fluxes only.
    fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    labels=[d['name'] for d in data];idx=np.arange(len(data))
    wall=np.array([d['metric']['wall_loss_W'] for d in data])/1000;out=np.array([d['metric']['outlet_net_heat_W'] for d in data])/1000
    axs[0].bar(idx,wall,label='Wall loss');axs[0].bar(idx,out,bottom=wall,label='Net outlet heat');axs[0].set(xticks=idx,xticklabels=labels,ylabel='kW');axs[0].legend(frameon=False,fontsize=8)
    axs[1].bar(idx,[1000*d['metric']['backflow_kg_s'] for d in data],label='Outlet reverse inflow');axs[1].plot(idx,[1000*d['metric']['inlet_kg_s'] for d in data],'o-',label='Prescribed fresh inlet');axs[1].set(xticks=idx,xticklabels=labels,ylabel='g/s');axs[1].legend(frameon=False,fontsize=8)
    fig.suptitle('Native energy budget and reverse flow: gross circulation is distinct from net mass balance')
    figs.append((savefig(fig,'budget_backflow'),'compare','Balances and backflow',''))
    # Coupled EM algebra checked independently from stored phasors.
    audits=[]
    for d in data:
        if d['metric']['model']!='em':continue
        u=d['field']['UDM_I'];E=u[:,12]+1j*u[:,13];J=u[:,14]+1j*u[:,15];Bx=u[:,16]+1j*u[:,17];Br=u[:,18]+1j*u[:,19]
        q=.5*np.real(J*np.conj(E));fr=.5*np.real(J*np.conj(Bx));fx=-.5*np.real(J*np.conj(Br))
        rel=lambda x,y:float(np.linalg.norm(x-y)/max(np.linalg.norm(y),1e-30))
        audits.append(dict(case=d['name'],J_sigmaE_relative_error=rel(J,u[:,0]*E),Joule_relative_error=rel(q,u[:,7]),Fr_relative_error=rel(fr,u[:,8]),Fx_relative_error=rel(fx,u[:,9]),phasor_integral_W=float(d['dv']@q),P7_W=d['metric']['P7_W'],
            warning='Phasor algebra consistency does not establish nonlinear convergence or EM discretization accuracy; damped runs deliberately lag momentum force phasors until steady'))
    (OUT/'em_algebra_audit.json').write_text(json.dumps(audits,indent=2),encoding='utf8')
    return figs
def properties():
    ref=np.genfromtxt(REPO/'v1/RESULTS/Chamber15/mpp_reference.csv',delimiter=',',names=True,encoding='utf-8-sig')
    fig,axs=plt.subplots(3,2,figsize=(11.5,10),layout='constrained')
    for ax,key,unit in zip(axs.ravel(),('mpp_H_Jkg','mpp_cp_JkgK','mpp_rho','mpp_mu','mpp_k_total','mpp_sigma'),('J/kg','J/(kg K)','kg/m3','Pa s','W/(m K)','S/m')):
        ax.plot(ref['T_K'],ref[key],color=COLORS[0]);ax.set(xlabel='T (K)',ylabel=key+' ('+unit+')');ax.grid(alpha=.2)
        if key in ('mpp_rho','mpp_sigma'):ax.set_yscale('log');ax.set_ylim(bottom=1e-12 if key=='mpp_sigma' else .001)
    fig.suptitle('LTE air at 10 kPa | Mutation++ NASA9 / Chapman-Enskog | fixed-pressure equilibrium table')
    return [(savefig(fig,'air_properties'),'physics','Air properties','')]
