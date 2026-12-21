"""Frozen sigma: isolate EM truncation, centroid quadrature, P1 refinement."""
from pathlib import Path
import sys,json,csv
import numpy as np
from scipy.sparse import coo_matrix,diags,kron
from scipy.sparse.linalg import spsolve
from scipy.interpolate import RegularGridInterpolator
from collect import audit,out,write
from fem import OriginalMeshEM,OMEGA,MU
root=Path(__file__).resolve().parent;repo=root.parents[2]

def auxiliary(g,sigma,m):
    p,dv,_,_=g
    def grid(ends,counts):
        return np.concatenate([np.linspace(a,b,n*m,endpoint=False) for a,b,n in zip(ends,ends[1:],counts)]+[[ends[-1]]])*.001
    x=grid([-120,-30,0,144,240,320,480,960],[6,8,80,24,12,10,16]);r=grid([0,40,60,100,200,480],[40,10,6,6,8])
    i,j=[np.searchsorted(grid,p[:,d])-1 for d,grid in enumerate((x,r))]
    tx=(p[:,0]-x[i])/np.diff(x)[i];tr=(p[:,1]-r[j])/np.diff(r)[j]
    ids=np.array([(i+k)*len(r)+j+l for k in (0,1) for l in (0,1)])
    w=np.array([v*y for v in (1-tx,tx) for y in (1-tr,tr)])
    free=np.arange(len(x)*len(r)).reshape(len(x),len(r))[1:-1,1:-1].ravel()
    W=coo_matrix((w.ravel(),(np.tile(np.arange(len(i)),4),ids.ravel())),shape=(len(i),len(r)*len(x))).tocsr()[:,free]
    def stiffness(grid,c):
        n=len(grid)-1;d=diags([-np.ones(n),np.ones(n)],[0,1],shape=(n,n+1)).tocsc()[:,1:-1]
        return d.T@diags(c/np.diff(grid))@d
    dx=(x[2:]-x[:-2])/2;dr=(r[2:]-r[:-2])/2;R=r[1:-1]
    matrix=kron(stiffness(x,1),diags(R*dr))+kron(diags(dx),stiffness(r,(r[1:]+r[:-1])/2)+diags(dr/R))
    d=dv/(2*np.pi);shield=W.T@(sigma*d);areas=d[:97]/p[:97,1]
    rhs=MU*(W[:97].T@d[:97])*3/areas.sum();matrix=matrix+diags(1j*OMEGA*MU*shield)
    sol=spsolve(matrix.tocsc(),rhs,permc_spec='MMD_AT_PLUS_A')
    A=np.zeros(len(x)*len(r),complex);A[free]=sol
    interp=RegularGridInterpolator((x,r),A.reshape(len(x),len(r)))
    ac=interp(p);q=.5*OMEGA**2*sigma*abs(ac)**2
    residual=float(np.linalg.norm(matrix@sol-rhs)/np.linalg.norm(rhs))
    return dict(interp=interp,K=float(q@dv),q=q,cell_A=ac,residual=residual)

def main():
    stem=repo/'v1/1.3/C90_18/C90_18';g=audit.geom(str(stem)+'.cas.h5');a,_=audit.field(stem)
    sigma=np.r_[np.zeros(3761),a['UDM_I'][:,0]];dv=g[1];reference=a['UDM_I'][:,7]
    rows=[];fields={};archives={}
    for m in (1,2):
        aux=auxiliary(g,sigma,m);fields[f'aux{m}']=aux
        rows.append(dict(method=f'auxiliary refinement {m}',nodes=None,boundary='expanded rectangular zero A',K_W_A2=aux['K'],quadrature_K_W_A2=None,
            required_I_A=float(np.sqrt(30000/aux['K'])),linear_residual=aux['residual'],q_peak_r_mm=float(g[0][aux['q'].argmax(),1]*1000)))
        if m==1:
            A=(a['UDS_0']+1j*a['UDS_1'])/a['UDM_I'][0,5]
            error=np.linalg.norm(aux['cell_A'][-8461:]-A)/np.linalg.norm(A)
            assert error<1e-7,error
            print('baseline auxiliary independent reconstruction relative error',error,flush=True)
    for level in (0,1):
        em=OriginalMeshEM(g,refinement=level)
        for b in ('zero','aux1','aux2'):
            boundary=None if b=='zero' else fields[b]['interp'](em.nodes[em.boundary])
            result=em.solve(sigma,boundary)
            label=f'P1 level {level} boundary {b}'
            rows.append(dict(method=label,nodes=len(em.nodes),boundary=b,K_W_A2=result['K'],quadrature_K_W_A2=result['quadrature_K'],
                required_I_A=float(np.sqrt(30000/result['K'])),linear_residual=result['residual'],q_peak_r_mm=float(g[0][result['q'].argmax(),1]*1000)))
            archives[label.replace(' ','_')]=result['q']*30000/result['K']
            print(rows[-1],flush=True)
    write('frozen_em_comparison.csv',rows)
    np.savez(out/'frozen_em_fields.npz',xy=g[0]*1000,baseline=reference,**archives)
    print('finished frozen EM comparisons')

if __name__=='__main__':main()
