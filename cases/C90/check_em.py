"""Re-solve the frozen-temperature EM system independently with SciPy.
Reconstruct volumes and projections from Fluent HDF5, compare to stored UDS.
The finer auxiliary grid uses the same CFD quadrature points.
"""
import sys
import numpy as np
from scipy.sparse import coo_matrix, diags, kron, eye
from scipy.sparse.linalg import spsolve
import audit

def grid(ends,counts,m):
    return np.concatenate([np.linspace(a,b,n*m,endpoint=False)
        for a,b,n in zip(ends,ends[1:],counts)]+[[ends[-1]]])*.001

def solve(stem,m):
    p,dv,_,_=audit.geom(stem+'.cas.h5')
    a,f=audit.field(stem)
    u=a['UDM_I']
    x=grid([-120,-30,0,144,240,320,480,960],[6,8,80,24,12,10,16],m)
    r=grid([0,40,60,100,200,480],[40,10,6,6,8],m)
    # Bilinear projection: include zeros at Dirichlet nodes.
    i,j=[np.searchsorted(g,p[:,d])-1 for d,g in enumerate([x,r])]
    tx=(p[:,0]-x[i])/np.diff(x)[i]
    tr=(p[:,1]-r[j])/np.diff(r)[j]
    inds=np.array([(i+k)*len(r)+j+l for k in (0,1) for l in (0,1)])
    w=np.array([v*y for v in (1-tx,tx) for y in (1-tr,tr)])
    ix=np.arange(len(x)*len(r)).reshape(len(x),len(r))[1:-1,1:-1].ravel()
    W=coo_matrix((w.ravel(),(np.tile(np.arange(len(i)),4),inds.ravel())),
                 shape=(len(i),len(r)*len(x))).tocsr()[:,ix]
    # Discrete gradient with homogeneous end values.
    def stiffness(g,coefficient):
        N=len(g)-1
        d=diags([-np.ones(N),np.ones(N)],[0,1],shape=(N,N+1)).tocsc()[:,1:-1]
        return d.T@diags(coefficient/np.diff(g))@d
    dx=(x[2:]-x[:-2])/2
    dr=(r[2:]-r[:-2])/2
    R=r[1:-1]
    M=kron(stiffness(x,1),diags(R*dr))+kron(diags(dx),stiffness(r,(r[1:]+r[:-1])/2)+diags(dr/R))
    omega=2*np.pi*1.76e6
    mu=4e-7*np.pi
    d=dv/(2*np.pi)
    shield=W[-len(u):].T@(u[:,0]*d[-len(u):])
    areas=d[:97]/p[:97,1]
    load=mu*(W[:97].T@d[:97])*3/areas.sum()
    A=(M+diags(1j*omega*mu*shield)).tocsc()
    sol=spsolve(A,load,permc_spec='MMD_AT_PLUS_A')
    h=W[-len(u):]@sol
    q=.5*omega**2*u[:,0]*abs(h)**2
    K=q@dv[-len(u):]
    current=(30000/K)**.5
    archive=a['UDS_0']+1j*a['UDS_1']
    err=np.linalg.norm(h*current-archive)/np.linalg.norm(archive)
    print('refine',m,'unknowns',len(sol),'K',K,'I',current,'relative L2 vs UDS',err,
          'qpeak MW/m3',q.max()*current**2/1e6,'pos mm',p[-len(u):][q.argmax()]*1000)
    if m==1 and err>1e-7:
        raise ValueError("Stored phasor does not match a power-controlled C90 field")
if __name__=='__main__':
    for m in [1,2]:solve(sys.argv[1],m)
