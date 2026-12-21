from research import R,O,states,load,np,plt,writecsv,tables
rows=[];cdf=[]
for name in ('G0AR','C90FullR'):
 d=load(states[name],name);m=d['metric'];q=d['field']['UDM_I'][:,20]*d['dv'];xy=d['xy'];z=d['zones'];f=d['flux']['HEAT_FLUX']
 rows.append(dict(case=name,wall_loss_W=m['wall_loss_W'],wall_fraction=m['wall_loss_W']/m['P20_W'],Tmax_to_T662=m['Tmax_K']/m['Tnear_x662_K'],backflow_to_inlet=m['backflow_kg_s']/m['inlet_kg_s'],zone18_W=float(-f[z[18]].sum()),zone19_W=float(-f[z[19]].sum()),outlet_positive_native_heat_W=float(-f[z[14]][d['flux']['FLUX'][z[14]]>0].sum()),outlet_reverse_native_heat_W=float(-f[z[14]][d['flux']['FLUX'][z[14]]<0].sum())))
 for r in (5,10,15,20,25,30,34,37.5,50,100,375):cdf.append(dict(case=name,r_mm=r,cumulative_source_fraction=float(q[xy[:,1]<=r/1000].sum()/q.sum())))
writecsv(O/'thermal_fingerprints.csv',rows);writecsv(O/'source_radial_cdf.csv',cdf)
fig,ax=plt.subplots(figsize=(8,4),layout='constrained')
for name in ('G0AR','C90FullR'):
 a=[r for r in cdf if r['case']==name];ax.plot([r['r_mm'] for r in a],[r['cumulative_source_fraction'] for r in a],'o-',label=name)
ax.set(xlim=(0,100),xlabel='Radius (mm)',ylabel='Cumulative deposited heat fraction');ax.legend();ax.grid(alpha=.2);fig.savefig(O/'radial_cdf.png',dpi=180)
# Thermodynamic consistency test on original table: integral of piecewise-linear Cp.
t=tables['original'];T=t['T'];cp=t['cp'];H=np.r_[0,np.cumsum(np.diff(T)*(cp[:-1]+cp[1:])/2)]
mid=(T[:-1]+T[1:])/2;mask=mid<=15000;old=np.diff(t['H'])/np.diff(T);cpm=(cp[:-1]+cp[1:])/2
writecsv(O/'cp_h_intervals.csv',[dict(Tmid_K=float(x),Cp_mid=float(c),old_dH_dT=float(h),relative_difference=float((h-c)/c),integrated_Cp_H_upper=float(e)) for x,c,h,e in zip(mid[mask],cpm[mask],old[mask],H[1:][mask])])
print(rows,flush=True)
