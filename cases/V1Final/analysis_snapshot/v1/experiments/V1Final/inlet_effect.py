"""The actual single-intervention inlet comparison against the immutable v1.3.0 field."""
from post import *
def compare_inlet(normal):
    baseline=load(REPO/'v1/1.3/C90_18/C90_18','C90_Annular_v130');data=[baseline,normal]
    rows=[]
    for d in data:
        rows.append({k:d['metric'][k] for k in ('case','Tmax_K','Tnear_x662_K','current_peak_A','qmax_W_m3','qpeak_x_mm','qpeak_r_mm','wall_loss_W','backflow_kg_s','P20_W')})
    writecsv(OUT/'only_inlet_comparison.csv',rows)
    fig,axs=plt.subplots(1,2,figsize=(11.7,5),layout='constrained')
    for d,c in zip(data,COLORS):
        for ax,x in zip(axs,(75,662)):
            s=section(d,x);ax.plot(s['r'],s['T'],label=d['name'],color=c,lw=1.8);ax.set(xlabel='r (mm)',ylabel='T (K)',xlim=(0,37.5 if x==75 else 84),title=f'x={x} mm');ax.grid(alpha=.2)
    axs[0].legend(frameon=False,fontsize=8);fig.suptitle('Only inlet changed | original properties, 30 kW, k-epsilon, original walls and RF solver retained')
    figures=[(savefig(fig,'only_inlet_temperature'),'inlet_effect','C90 inlet-only comparison','')]
    delta={k:normal['metric'][k]-baseline['metric'][k] for k in ('Tmax_K','Tnear_x662_K','current_peak_A','wall_loss_W','backflow_kg_s')}
    (OUT/'only_inlet_effect.json').write_text(json.dumps(dict(parent='v1.3.0/C90_18',child=normal['name'],differences=delta,scope='Original C90 single intervention; cannot transfer this causal attribution to Q01 with different source/properties/closure'),indent=2),encoding='utf8')
    return figures,rows,delta
