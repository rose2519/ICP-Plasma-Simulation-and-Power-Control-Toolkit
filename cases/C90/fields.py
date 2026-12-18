"""Render actual unstructured Fluent cells. Usage python fields.py path/to/stem"""
import sys
import numpy as np
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
import audit

navy='#102f49';teal='#007f79';orange='#ce5522'; ink='#334f66'
mpl.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':11,
 'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#aab9c2','axes.labelcolor':ink,
 'axes.titleweight':'bold','axes.titlecolor':navy,'xtick.color':ink,'ytick.color':ink,'text.color':navy,
 'figure.facecolor':'#f5f8fa','axes.facecolor':'#ffffff','savefig.dpi':155})
def header(fig,title,sub):
    fig.text(.065,.943,title,fontsize=21,weight='bold')
    fig.text(.066,.899,sub,fontsize=11.8,color=ink)
def plot(stem):
    xy,dv,polys,z=audit.geom(stem+'.cas.h5')
    a,f=audit.field(stem)
    x,r=xy[-8461:].T*1000
    q=a['UDM_I'][:,20]/1e6
    fig=plt.figure(figsize=(13,10))
    header(fig,'1.8 g/s 热态  |  放电区与后腔体','128 网格   /   10 kPa   /   1.76 MHz   /   单温空气   ·   颜色为保存的单元值，轴线位于下侧')
    def draw(rect,values,cm,norm,xlim,ylim,title,unit,coils=False):
        ax=fig.add_axes(rect)
        p=PolyCollection(polys[-8461:],array=values,cmap=cm,norm=norm,edgecolors='none',antialiased=False)
        ax.add_collection(p)
        if coils:
            ax.add_collection(PolyCollection(polys[:97],facecolors='#bb6d2d',edgecolors='#bb6d2d',linewidths=.2))
            ax.axhline(37.5,lw=1,color=navy)
            for i,xx in enumerate([51,67.5,84]):
                ax.text(xx,43,str(i+1),ha='center',fontsize=8,weight='bold')
        ax.set(xlim=xlim,ylim=ylim,ylabel='半径  r / mm',xlabel='轴向  x / mm')
        ax.set_facecolor('#e2eaf0')
        ax.set_title(title,loc='left',pad=9,fontsize=13)
        l,b,w,h=rect
        cb=fig.colorbar(p,cax=fig.add_axes([l+w+.016,b,.012,h]),extend='neither')
        cb.set_label(unit,labelpad=5)
        return ax
    draw([.075,.582,.51,.25],a['T'],'inferno',mpl.colors.Normalize(300,10500),(0,816),(0,375),
         '01   全腔体温度','K')
    ax=fig.add_axes([.725,.582,.246,.26]);ax.set_axis_off()
    j=q.argmax()
    for y,t,v in [(1,'最高温度',f"{max(a['T']):,.0f} K"),(.72,'焦耳热源峰值',f"{q[j]:.1f} MW/m³"),
           (.44,'热源峰值坐标',f"x {x[j]:.1f}   r {r[j]:.1f} mm"),(.16,'前 150 mm 沉积占比',f"{100*np.dot(q[x<150],dv[-8461:][x<150])/np.dot(q,dv[-8461:]):.2f}%")]:
        ax.text(0,y,t,fontsize=10,color=ink,va='top')
        ax.text(0,y-.091,v,fontsize=15,weight='bold',va='top',color=teal)
    ax=draw([.075,.321,.80,.155],q,'magma',mpl.colors.Normalize(0,900),(0,180),(0,57),
            '02   管内热源  ·  UDM20，铜色为三匝线圈','MW/m³',True)
    ax.scatter(x[j],r[j],s=68,facecolors='none',edgecolors='#62faf2',lw=1.4)
    ax.annotate('峰值',xy=(x[j]+1,r[j]),xytext=(102,20),color='white',arrowprops=dict(color='white',arrowstyle='->'))
    ax=draw([.075,.075,.80,.145],a['U'],'RdBu_r',TwoSlopeNorm(0,vmin=-max(5,-a['U'].min()),vmax=max(175,a['U'].max())),
            (0,280),(0,45),'03   轴向速度  ·  蓝色为负向流动，红色为正向流动','m/s')
    fig.savefig('c90_field.png')
    plt.close(fig)
if __name__=='__main__':plot(sys.argv[1])
