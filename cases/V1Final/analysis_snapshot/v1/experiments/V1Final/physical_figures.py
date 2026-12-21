"""Geometry and integral mechanism plots, drawn from the actual saved cells."""
from post import *
def geometry_figure(d):
    fig,axs=plt.subplots(2,1,figsize=(11.7,7.6),layout='constrained')
    for ax,lim in zip(axs,[(0,830,0,410),(0,270,0,65)]):
        ax.add_collection(PolyCollection(d['poly'],facecolors='#e7f2f5',edgecolors='none',antialiaseds=False))
        for z in (13,14,15,16,18,19):
            color='#17816b' if z in (15,16) else '#ad4f3a' if z==14 else '#35556c'
            ax.add_collection(LineCollection(d['faces'][z]*1000,colors=color,linewidths=1.6))
        if lim[1]<300:
            for z in (7,9):
                if z in d['faces']:ax.add_collection(LineCollection(d['faces'][z]*1000,colors='#da9144',linewidths=1.2))
            for x in (51,67.5,84):ax.annotate(f'{x:g}',(x,51),xytext=(x,60),ha='center',fontsize=8,arrowprops=dict(arrowstyle='-',color='#ae6b29'))
            ax.axvspan(51,84,ymin=0,ymax=37.5/65,color='#eaa354',alpha=.3,label='Prescribed source support (51-84 mm)')
            for y in np.linspace(4,34,5):ax.annotate('',xy=(18,y),xytext=(0,y),arrowprops=dict(arrowstyle='->',color='#17816b',lw=1.2))
            ax.text(3,43,'Full-left mean inlet\n1.8 g/s, 300 K',fontsize=9,color='#176752')
            ax.text(125,48,'Torch inner radius 37.5 mm',fontsize=9)
            ax.legend(frameon=False,fontsize=8,loc='lower right')
        else:
            for x in (249,460,662,816):ax.axvline(x,ls=':',color='#6b8c9c',lw=.8);ax.text(x+3,330,f'x={x}',fontsize=8,rotation=90)
            ax.text(625,385,'10 kPa pressure outlet',fontsize=10,color='#ad4f3a')
            ax.text(380,160,'Rear chamber\nmaximum fluid radius 375 mm',fontsize=11)
        ax.set(xlim=lim[:2],ylim=lim[2:],xlabel='x (mm)',ylabel='r (mm)')
    fig.suptitle('Actual 128 rear-chamber geometry | full mean inlet, coil positions and benchmark stations')
    return [(savefig(fig,'geometry_conditions'),'geometry','Geometry and operating conditions','')]
def source_integrals(data):
    fig,axs=plt.subplots(2,2,figsize=(11.8,7.6),layout='constrained');rows=[]
    edges=np.arange(0,821,5.);mid=(edges[1:]+edges[:-1])/2
    for d,c in zip(data,COLORS):
        x=d['xy'][:,0];dv=d['dv'];u=d['field']['UDM_I'];heat=np.histogram(x,bins=edges,weights=dv*u[:,20])[0];fx=np.histogram(x,bins=edges,weights=dv*u[:,9])[0]
        axs[0,0].plot(mid,heat/5,color=c,label=d['name']);axs[0,1].plot(mid,np.cumsum(heat)/1000,color=c)
        axs[1,0].plot(mid,fx/5,color=c);axs[1,1].plot(mid,np.cumsum(fx),color=c)
        for xx,h,f in zip(mid,heat,fx):rows.append(dict(case=d['name'],bin_center_x_mm=xx,bin_width_mm=5,heat_W=h,axial_force_N=f))
    for ax,title,ylabel in zip(axs.ravel(),('Axial heat deposition','Cumulative applied heat','Axial Lorentz load','Cumulative axial Lorentz force'),('W/mm','kW','N/mm','N')):
        ax.set(xlabel='x (mm)',ylabel=ylabel,title=title,xlim=(0,250 if 'Cumulative' not in title else 816));ax.grid(alpha=.2)
    axs[0,0].legend(frameon=False,fontsize=8);fig.suptitle('Five-mm axial bins | actual source integrals | prescribed force is zero by model definition')
    writecsv(OUT/'axial_source_bins.csv',rows)
    return [(savefig(fig,'axial_heat_force_integrals'),'mechanism','Axial heat and Lorentz integrals','')]

def electromagnetic_profiles(d):
    fig,axs=plt.subplots(2,3,figsize=(12,7.3),layout='constrained')
    for x,c in zip((68,75,84),COLORS):
        s=section(d,x);u=s['UDM_I'];fields=[np.hypot(u[:,12],u[:,13]),np.hypot(u[:,14],u[:,15]),np.hypot(u[:,16],u[:,17]),np.hypot(u[:,18],u[:,19]),u[:,7]/1e9]
        for ax,y,title,unit in zip(axs.ravel(),fields,('Etheta peak','Jtheta peak','Bx peak','Br peak','Raw Joule source'),('V/m','A/m2','T','T','GW/m3')):
            ax.plot(s['r'],y,color=c,label=f'x={x} mm');ax.set(xlabel='r (mm)',ylabel=unit,title=title,xlim=(0,37.5));ax.grid(alpha=.2)
        ax=axs.ravel()[-1];ax.plot(s['r'],u[:,8],color=c,label=f'{x} mm Fr');ax.plot(s['r'],u[:,9],color=c,ls='--',label=f'{x} mm Fx');ax.set(xlabel='r (mm)',ylabel='N/m3',title='Lorentz force: radial solid / axial dashed',xlim=(0,37.5));ax.grid(alpha=.2)
    axs[0,0].legend(fontsize=7,frameon=False);axs[1,2].legend(fontsize=6.5,frameon=False,ncol=2)
    fig.suptitle(d['name']+' | stored peak phasors and time-averaged force | calculated profiles, no experimental points')
    return [(savefig(fig,'electromagnetic_radial_profiles'),'em_profiles','RF radial field profiles','')]
