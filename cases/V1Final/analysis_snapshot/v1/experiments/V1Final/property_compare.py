"""Compare actual callback tables, without guessing the historical gas identity."""
from post import *
def arrays(path):
    source=path.read_text(encoding='ascii');result={}
    for name in ('T','rho','H','cp','mu','k','sigma'):
        block=re.search(r'\bair_'+name+r'\[AIR_N\]\s*=\s*\{(.*?)\};',source,re.S)
        assert block,name
        result[name]=np.array([float(v) for v in block[1].split(',') if v.strip()])
    return result
def comparison():
    old=arrays(REPO/'v1/1.3/C90_18/air_property_0_1atm.c');new=arrays(ROOT/'air_property_0_1atm.c');rows=[]
    fig,axs=plt.subplots(3,2,figsize=(11.5,10),layout='constrained')
    for ax,key,unit in zip(axs.ravel(),('rho','H','cp','mu','k','sigma'),('kg/m3','J/kg','J/(kg K)','Pa s','W/(m K)','S/m')):
        for a,label,c in ((old,'C90 historical table',COLORS[1]),(new,'10 kPa LTE reference',COLORS[0])):
            take=a['T']<=16000;ax.plot(a['T'][take],a[key][take],label=label,color=c)
        ax.set(xlabel='T (K)',ylabel=key+' ('+unit+')');ax.grid(alpha=.2)
        if key in ('rho','sigma'):ax.set_yscale('log');ax.set_ylim(bottom=.001 if key=='rho' else 1e-5)
        for t in (300,3000,5000,5600,8000,10000,12000,16000):
            o=float(np.interp(t,old['T'],old[key]));n=float(np.interp(t,new['T'],new[key]));rows.append(dict(property=key,T_K=t,C90_table=o,LTE_table=n,ratio_C90_over_LTE=o/n if n else '',unit=unit))
    axs[0,0].legend(frameon=False,fontsize=8);fig.suptitle('Actual source tables: model differences are retained, historical gas identity remains unresolved')
    figures=[(savefig(fig,'property_table_comparison'),'physics','Property table comparison','')]
    writecsv(OUT/'property_table_comparison.csv',rows)
    Ts=[];errors=[]
    for i in range(len(old['T'])-1):
        if old['T'][i]>=16000:break
        t=np.linspace(old['T'][i]+.01,old['T'][i+1]-.01,11);slope=(old['H'][i+1]-old['H'][i])/(old['T'][i+1]-old['T'][i]);cp=np.interp(t,old['T'],old['cp'])
        Ts.extend(t);errors.extend(100*(slope/cp-1))
    fig,ax=plt.subplots(figsize=(11.5,4.5),layout='constrained');ax.plot(Ts,errors,lw=.6,color=COLORS[1]);ax.axhline(0,color=COLORS[0],label='LTE Hermite callback derivative (prior compiled audit: <4.1e-9 relative)')
    ax.set(xlabel='T (K)',ylabel='100 x [(dH/dT) / Cp - 1] (%)',title='Historical callback: linear H interpolation versus linearly interpolated Cp');ax.grid(alpha=.2);ax.legend(fontsize=8,frameon=False)
    figures.append((savefig(fig,'historical_cp_h_derivative'),'physics','Historical Cp-H interpolation consistency',''))
    (OUT/'property_comparison_audit.json').write_text(json.dumps(dict(historical_max_abs_dH_over_cp_error_pct=float(np.max(abs(np.array(errors)))),method='Analytic slope of each piecewise-linear H interval, sampled at 11 interior points; no gas identity inferred',historical_source_sha256=hashlib.sha256((REPO/'v1/1.3/C90_18/air_property_0_1atm.c').read_bytes()).hexdigest(),LTE_source_sha256=hashlib.sha256((ROOT/'air_property_0_1atm.c').read_bytes()).hexdigest()),indent=2),encoding='utf8')
    return figures
if __name__=='__main__':print(comparison())
