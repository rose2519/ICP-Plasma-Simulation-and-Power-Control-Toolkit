"""Axial profiles, flow vectors and additional matched-paper figures."""
from post import *
def axis(d):
    ids=np.array([i for i,p in enumerate(d['poly']) if p[:,1].min()<1e-7]);ids=ids[np.argsort(d['xy'][ids,0])]
    return dict(x=d['xy'][ids,0],r=d['xy'][ids,1],**{k:v[ids] for k,v in d['field'].items()})
def flowplots(data):
    figs=[]
    fig,axs=plt.subplots(3,2,figsize=(11.7,10),layout='constrained')
    for d,c in zip(data,COLORS):
        s=axis(d)
        for ax,key,unit in zip(axs.ravel(),('T','P','U','V','H','Q'),('K','Pa','m/s','m/s','MJ/kg','GW/m3')):
            value=s['UDM_I'][:,20]/1e9 if key=='Q' else s[key]/(1e6 if key=='H' else 1)
            ax.plot(s['x'],value,color=c,label=d['name']);ax.set(xlabel='x (mm)',ylabel=key+' ('+unit+')');ax.grid(alpha=.2)
            for x in (84,249,460,662):ax.axvline(x,color='#888',lw=.5,ls=':')
    axs[0,0].legend(frameon=False,fontsize=8);fig.suptitle('Adjacent-to-axis cell samples: radius varies with local mesh (no exact-axis extrapolation)')
    figs.append((savefig(fig,'axis_profiles'),'compare','Axial profiles',''))
    # Flow vectors overlay saved velocity samples, no fictitious streamlines through walls.
    for d in data:
        fig,axs=plt.subplots(2,1,figsize=(11.5,7.2),layout='constrained');xy=d['xy'];u=d['field']['U'];v=d['field']['V'];T=d['field']['T']
        for ax,lims in zip(axs,[(0,260,0,40),(235,816,0,150)]):
            ax.add_collection(PolyCollection(d['poly'],array=T,cmap='inferno',norm=Normalize(300,14000),edgecolors='none',antialiaseds=False))
            select=(xy[:,0]>=lims[0])&(xy[:,0]<=lims[1])&(xy[:,1]<=lims[3]);ix=np.flatnonzero(select)
            # Uniform spatial bins prevent refined regions dominating the arrow count.
            bins=np.c_[np.floor((xy[ix,0]-lims[0])/((lims[1]-lims[0])/36)),np.floor(xy[ix,1]/(lims[3]/10))]
            _,pick=np.unique(bins,axis=0,return_index=True);ix=ix[pick]
            q=ax.quiver(xy[ix,0],xy[ix,1],u[ix],v[ix],color='#b6e4ec',angles='xy',scale_units='xy',scale=max(1,np.hypot(u,v).max()/18),width=.0022)
            ax.set(xlim=lims[:2],ylim=lims[2:],xlabel='x (mm)',ylabel='r (mm)')
            ax.set_title('Velocity arrows (scaled), T color 300-14000 K')
        fig.suptitle(d['name']+' | torch and expansion / chamber | saved cell velocities')
        figs.append((savefig(fig,d['name']+'_velocity_vectors'),d['name'],'Velocity vectors',''))
    return figs
def holdout_figures(data):
    figs=[];hold=[d for d in data if abs(d['metric']['inlet_kg_s']-.002)<1e-7]
    if not hold:return figs
    ref=np.genfromtxt(REPO/'v1/experiments/Paper14/yu2014_experimental_temperature.csv',delimiter=',',names=True,encoding='utf-8-sig',dtype=None)
    fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained');errors=[]
    for power,x,ax in ((90,75,axs[0]),(70,110,axs[1])):
        exp=ref[(ref['figure']=='Fig13')&(ref['panel_power_kW']==power)]
        t=exp['temperature_K'];ax.errorbar(exp['r_mm'],t,yerr=[t-exp['bar_low_K'],exp['bar_high_K']-t],fmt='ko',capsize=4,label='Experiment: '+('Te' if power==90 else 'Tvib'))
        path=OUT/'yu2014_fig13_calculated_90.csv' if power==90 else REPO/'v1/RESULTS/Yu14Match/yu2014_fig13_70_computed.csv'
        calc=np.loadtxt(path,delimiter=',',skiprows=1);ax.plot(*calc.T,'--',color='#71808a',label='Yu 2014 calculated Ttr (digitized)')
        for d,c in zip(hold,COLORS):
            if abs(d['metric']['target_W']-power*300)>1:continue
            s=section(d,x);ax.plot(s['r'],s['T'],color=c,label=d['name']+' single T')
            for r,t in zip(exp['r_mm'],exp['temperature_K']):
                value=float(np.interp(r,s['r'],s['T']));errors.append(dict(case=d['name'],figure='Fig13',panel_kW=power,flow_g_s=2,x_mm=x,r_mm=r,experimental_kind='Te' if power==90 else 'Tvib',experiment_K=float(t),single_T_K=value,difference_K=value-float(t),interpretation='Different temperature definitions; conditional LTE comparison'))
        ax.set(xlim=(0,37.5),xlabel='r (mm)',ylabel='Temperature (K)',title=f'{power} kW panel / {power*.3:g} kW deposited, 2.0 g/s, x={x} mm');ax.grid(alpha=.2);ax.legend(fontsize=7,frameon=False)
    fig.suptitle('Yu 2014 Fig.13: independent matched-flow cases; single T versus measured Te / Tvib')
    figs.append((savefig(fig,'holdout_fig13'),'holdout','Fig13 matched flow',''))
    fig,ax=plt.subplots(figsize=(11.5,5.7),layout='constrained')
    for power,c in ((90,'#4b9563'),(70,'#536ea2')):
        refcurve=np.loadtxt(OUT/f'yu2014_fig14_calculated_{power}.csv',delimiter=',',skiprows=1);ax.plot(*refcurve.T,ls='--',color=c,label=f'Yu 2014 Ttr {power} kW')
    for d,c in zip(hold,COLORS):
        s=axis(d);ax.plot(s['x'],s['T'],color=c,label=d['name']+' single T')
        if abs(d['metric']['target_W']-27000)<1:
            value=float(np.interp(460,s['x'],s['T']));errors.append(dict(case=d['name'],figure='Fig14',panel_kW=90,flow_g_s=2,x_mm=460,r_mm=0,experimental_kind='Ttr',experiment_K=6010.,single_T_K=value,difference_K=value-6010,interpretation='Near-axis sample; original figure approximately +/-500 K'))
    exp=ref[ref['figure']=='Fig14'];T=exp['temperature_K'];ax.errorbar(exp['x_mm'],T,yerr=[T-exp['bar_low_K'],exp['bar_high_K']-T],fmt='ko',capsize=5,label='90 kW measured Ttr near 460 mm')
    ax.set(xlim=(0,500),xlabel='x (mm)',ylabel='Temperature (K)',title='Yu 2014 Fig.14 | 2.0 g/s, 10 kPa | adjacent-axis cell samples');ax.grid(alpha=.2);ax.legend(fontsize=8,frameon=False,ncol=2)
    figs.append((savefig(fig,'holdout_fig14'),'holdout','Fig14 axial profiles',''));writecsv(OUT/'holdout_points.csv',errors)
    return figs
