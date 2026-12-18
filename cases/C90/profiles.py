"""Piecewise constant line cuts through saved C90 cells. Units mm, K, m/s, W/m3."""
from fields import plt,header,teal,orange,ink,navy
import audit,sys,csv
import numpy as np
def extract(stem):
    g=audit.geom(stem+'.cas.h5')
    a,f=audit.field(stem)
    t=a['T'];q=a['UDM_I'][:,20]
    def cut(x):
        rows=[]
        for k,p in enumerate(g[2][-8461:]):
            if p[:,0].min()<=x<p[:,0].max():
                end=np.roll(p,-1,axis=0)
                v=(p[:,0]>x)!=(end[:,0]>x)
                l=p[v];d=end[v]-l
                if len(l)!=2:continue
                rr=l[:,1]+(x-l[:,0])*d[:,1]/d[:,0]
                rows.append([x,min(rr),max(rr),float(rr.mean()),t[k],a['U'][k],q[k]])
        return np.array(sorted(rows))
    s,h=cut(75),cut(460)
    with open('profiles.csv','w',newline='',encoding='ascii') as out:
        wr=csv.writer(out,lineterminator='\n')
        wr.writerow('x_mm,rmin_mm,rmax_mm,rmid_mm,T_K,Ux_ms,q20_Wm3'.split(','))
        wr.writerows(np.vstack((s,h)))
    fig=plt.figure(figsize=(13,5.5))
    fig.text(.065,.89,'径向剖面  |  管内与后腔体',fontsize=20,weight='bold')
    fig.text(.065,.805,'C90   /   1.8 g/s   /   30 kW 沉积   ·   每个点为切线穿过的单元值，连线仅供读图。英文论文工况不同，未拟合实验曲线。',color=ink,fontsize=11.5)
    for i,(p,title) in enumerate([(s,'放电管    x = 75 mm'),(h,'后腔体    x = 460 mm')]):
        ax=fig.add_axes([.078+i*.483,.19,.36,.48]);right=ax.twinx()
        x=p[:,3]
        ax.plot(x,p[:,4],color=orange,lw=2,marker='.',ms=5)
        right.plot(x,p[:,5],color=teal,lw=1.8,marker='.',ms=4)
        ax.grid(axis='y',alpha=.18)
        ax.set_title(title,loc='left',pad=10)
        ax.set(xlim=(0,p[-1,2]),xlabel='半径  r / mm',ylabel='温度 / K')
        ax.yaxis.label.set_color(orange)
        right.set_ylabel('轴向速度 / (m/s)',color=teal)
        print(title,len(p),p[0],p[-1],p[:,4].max(),p[:,5].max())
    fig.savefig('c90_sections.png')
    plt.close(fig)
if __name__=='__main__':extract(sys.argv[1])
