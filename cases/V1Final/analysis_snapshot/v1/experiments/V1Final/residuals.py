"""Parse actually recorded Fluent residual rows; never manufacture missing histories."""
from post import *
def residual_plots(data):
    figures=[];summaries=[]
    for d in data:
        folder=d['stem'].parent;files=list(folder.glob('fluent-*.trn'))
        if not files and (ROOT/(d['name']+'.log')).exists():files=[ROOT/(d['name']+'.log')]
        records={}
        for p in files:
            for line in p.read_text(encoding='utf8',errors='replace').splitlines():
                cols=line.split()
                if len(cols)<8 or not cols[0].isdigit():continue
                index=next((j for j,v in enumerate(cols) if re.fullmatch(r'\d+:\d+:\d+',v)),None)
                if index is None or index-1 not in (5,7):continue
                try:values=[float(v) for v in cols[1:index]]
                except ValueError:continue
                records[int(cols[0])]=values
        if len(records)<10:continue
        iterations=np.array(sorted(records));n=max(map(len,records.values()));values=np.array([records[i] if len(records[i])==n else records[i]+[np.nan]*(n-len(records[i])) for i in iterations])
        labels=['continuity','x-velocity','r-velocity','swirl','energy']+(['k','epsilon'] if n==7 else [])
        fig,ax=plt.subplots(figsize=(11.5,5.8),layout='constrained')
        for j,key in enumerate(labels):
            y=values[:,j];positive=np.where(y>0,y,np.nan)
            if np.isfinite(positive).any():ax.semilogy(iterations,positive,label=key,lw=.8)
        ax.set(xlabel='Fluent global iteration (not physical time)',ylabel='Recorded scaled residual',title=d['name']+' | actual recorded Fluent residuals');ax.grid(alpha=.2,which='both');ax.legend(frameon=False,ncol=4,fontsize=8)
        figures.append((savefig(fig,d['name']+'_residuals'),d['name'],'Scaled residual history',''))
        for j,key in enumerate(labels):summaries.append(dict(case=d['name'],equation=key,first_iteration=int(iterations[0]),last_iteration=int(iterations[-1]),records=len(iterations),last_scaled_residual=float(values[-1,j]),source=';'.join(p.name for p in files)))
        writecsv(OUT/(d['name']+'_residuals.csv'),[dict(iteration=int(i),**{k:v for k,v in zip(labels,row)}) for i,row in zip(iterations,values)])
    writecsv(OUT/'residual_summary.csv',summaries);return figures
