"""Independent frozen-conductivity RF mesh check; no Fluent field is modified."""
from post import *
sys.path.insert(0,str(ROOT.parent/'Chamber15'))
from frozen_compare import auxiliary
from collect import audit
from scipy.interpolate import RegularGridInterpolator
def run(stem=None):
    stem=Path(stem) if stem else ROOT.parent/'Chamber15/C90Full/resumed400'
    d=load(stem,'C90Full');g=audit.geom(str(stem)+'.cas.h5');sigma=np.zeros(len(g[0]));sigma[-8461:]=d['field']['UDM_I'][:,0]
    stored=d['field']['UDM_I'];refq=stored[:,7];refs=(stored[:,8],stored[:,9]);rows=[];fields=[]
    for level in (1,2):
        res=auxiliary(g,sigma,level);interp=res['interp'];x,r=interp.grid;A=interp.values
        dx=np.zeros_like(A);dr=np.zeros_like(A)
        dx[1:-1]=(A[2:]-A[:-2])/(x[2:]-x[:-2])[:,None]
        dr[:,1:-1]=(A[:,2:]-A[:,:-2])/(r[2:]-r[:-2])[None,:];dr[:,0]=A[:,1]/r[1]
        gx=RegularGridInterpolator((x,r),dx)(g[0]);gr=RegularGridInterpolator((x,r),dr)(g[0]);ac=res['cell_A']
        I=np.sqrt(30000/res['K']);J=-1j*(2*np.pi*1.76e6)*sigma*ac*I
        Bz=(gr+ac/g[0][:,1])*I;Br=-gx*I
        fr=.5*np.real(J*np.conj(Bz));fx=-.5*np.real(J*np.conj(Br));q=res['q']*I*I
        xx=g[0][-8461:]*1000;dv=g[1][-8461:];q=q[-8461:];fr=fr[-8461:];fx=fx[-8461:]
        relative=lambda a,b:float(np.sqrt(((a-b)**2)@dv/max((b*b)@dv,1e-30)))
        k=int(q.argmax());rows.append(dict(level=level,auxiliary_nodes=int(A.size),K_W_A2=res['K'],required_peak_I_A=float(I),linear_residual=res['residual'],q_integral_W=float(dv@q),
            q_difference_vs_stored_relative=relative(q,refq),Fr_difference_vs_stored_relative=relative(fr,refs[0]),Fx_difference_vs_stored_relative=relative(fx,refs[1]),
            q_peak_Wm3=float(q[k]),q_peak_x_mm=float(xx[k,0]),q_peak_r_mm=float(xx[k,1]),wall_distance_mm=float(37.5-xx[k,1]),
            Fr_min_Nm3=float(fr.min()),Fx_integral_N=float(dv@fx),interpretation='Frozen sigma on original Fluent cells; enlarged auxiliary domain fixed, RF refinement only; not a recoupled CFD solution'))
        fields.append((q,fr,fx))
    assert rows[0]['q_difference_vs_stored_relative']<1e-6,rows[0]
    assert max(rows[0]['Fr_difference_vs_stored_relative'],rows[0]['Fx_difference_vs_stored_relative'])<1e-5,rows[0]
    writecsv(OUT/'frozen_rf_refinement.csv',rows)
    fig,axs=plt.subplots(1,3,figsize=(12.3,4.5),layout='constrained');s=section(d,68);idx=s['ids']
    for (q,fr,fx),row,c in zip(fields,rows,COLORS):
        for ax,y,key in zip(axs,(q[idx]/1e9,fr[idx],fx[idx]),('qJ (GW/m3)','Fr (N/m3)','Fx (N/m3)')):ax.plot(s['r'],y,color=c,label=f'RF grid x{row["level"]}');ax.set(xlabel='r (mm)',ylabel=key,xlim=(0,37.5));ax.grid(alpha=.2)
    axs[0].axvline(34,ls='--',color='#777',lw=.8,label='Yu 2019 qJ peak radius (~34 mm)');axs[0].legend(fontsize=7,frameon=False)
    fig.suptitle('Frozen RF refinement | C90Full sigma, 30 kW, x=68 mm | no flow recoupling')
    result=[(savefig(fig,'frozen_rf_profiles'),'rf_grid','Frozen RF mesh sensitivity','')]
    (OUT/'frozen_rf_audit.json').write_text(json.dumps(dict(parent=str(stem),rows=rows,stored_field_reconstruction_passed=True,limit='RF sampling on the original CFD cells; does not establish RF-fluid nonlinear convergence or full mesh independence'),indent=2),encoding='utf8')
    return result
if __name__=='__main__':print(run())
