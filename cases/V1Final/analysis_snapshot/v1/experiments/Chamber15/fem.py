"""Complex P1 axisymmetric A_theta solver on the original Fluent topology.

No third-party solver implementation is copied. SciPy supplies sparse LU.
The boundary can be supplied by the independently solved auxiliary domain,
so comparisons need not confuse domain truncation with discretization.
"""
from collections import Counter
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

OMEGA=2*np.pi*1.76e6
MU=4e-7*np.pi

class OriginalMeshEM:
    def __init__(self, geometry, refinement=0):
        centers,volumes,polys,_=geometry
        self.centers=centers; self.volumes=volumes
        cloud=np.round(np.concatenate(polys)*.001,12)
        self.nodes,idx=np.unique(cloud,axis=0,return_inverse=True)
        edges=Counter(); tri=[]; owners=[]; cursor=0
        for cell,p in enumerate(polys):
            ids=idx[cursor:cursor+len(p)]; cursor+=len(p)
            for a,b in zip(ids,np.roll(ids,-1)): edges[tuple(sorted((a,b)))]+=1
            for j in range(1,len(ids)-1): tri.append([ids[0],ids[j],ids[j+1]]); owners.append(cell)
        assert max(edges.values())==2
        self.tri=np.array(tri); self.cell=np.array(owners)
        for _ in range(refinement):
            mids={}; new_nodes=list(self.nodes); children=[]; child_owners=[]
            def midpoint(a,b):
                key=tuple(sorted((int(a),int(b))))
                if key not in mids:
                    mids[key]=len(new_nodes);new_nodes.append((self.nodes[a]+self.nodes[b])/2)
                return mids[key]
            for (a,b,c),owner in zip(self.tri,self.cell):
                ab=midpoint(a,b);bc=midpoint(b,c);ca=midpoint(c,a)
                children.extend(((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)));child_owners.extend([owner]*4)
            self.nodes=np.asarray(new_nodes);self.tri=np.asarray(children);self.cell=np.asarray(child_owners)
            edges=Counter()
            for triangle in self.tri:
                for a,b in zip(triangle,np.roll(triangle,-1)):edges[tuple(sorted((a,b)))]+=1
        self.boundary=np.unique([v for edge,n in edges.items() if n==1 for v in edge])
        self.free=np.setdiff1d(np.arange(len(self.nodes)),self.boundary)
        p=self.nodes[self.tri]; x=p[:,:,0]; r=p[:,:,1]
        det=(x[:,1]-x[:,0])*(r[:,2]-r[:,0])-(x[:,2]-x[:,0])*(r[:,1]-r[:,0])
        assert det.min()>0
        self.area=det/2
        self.grad=np.stack((np.roll(r,-1,axis=1)-np.roll(r,1,axis=1),np.roll(x,1,axis=1)-np.roll(x,-1,axis=1)),axis=2)/det[:,None,None]
        self.shapes=np.array([[4,1,1],[1,4,1],[1,1,4]])/6
        self.static=np.einsum('tik,tjk->tij',self.grad,self.grad)*(self.area*r.mean(axis=1))[:,None,None]
        self.mass=np.zeros_like(self.static); self.rhs=np.zeros(len(self.nodes))
        source=MU*3/self.area[self.cell<97].sum()
        for shape in self.shapes:
            radius=r@shape; w=self.area/3
            self.static+=(w/radius)[:,None,None]*np.outer(shape,shape)
            self.mass+=(w*radius)[:,None,None]*np.outer(shape,shape)
            for j in range(3):
                np.add.at(self.rhs,self.tri[:,j],w*radius*shape[j]*source*(self.cell<97))
        self.ii=np.repeat(self.tri,3,axis=1).ravel(); self.jj=np.tile(self.tri,(1,3)).ravel()
        self.cell_area=np.bincount(self.cell,weights=self.area,minlength=len(centers))
        # Cell centroid lies in one of its triangles. Use barycentric values there.
        delta=centers[self.cell]-p[:,0]
        b=np.einsum('tjk,tk->tj',self.grad,delta); b[:,0]+=1
        inside=np.all(b>=-1e-8,axis=1)
        self.eval_tri=np.full(len(centers),-1,dtype=int)
        for i in np.flatnonzero(inside): self.eval_tri[self.cell[i]]=i
        assert self.eval_tri.min()>=0
        self.eval_bary=b[self.eval_tri]

    def solve(self,sigma,boundary=None):
        sigma=np.asarray(sigma).copy(); assert len(sigma)==len(self.centers)
        sigma[:3761]=0
        assert np.isfinite(sigma).all() and sigma.min()>=0 and sigma.max()<1e6
        mat=self.static+1j*MU*OMEGA*sigma[self.cell,None,None]*self.mass
        matrix=coo_matrix((mat.ravel(),(self.ii,self.jj)),shape=(len(self.nodes),)*2).tocsr()
        A=np.zeros(len(self.nodes),complex)
        if boundary is not None: A[self.boundary]=boundary
        rhs=self.rhs[self.free]-matrix[self.free][:,self.boundary]@A[self.boundary]
        A[self.free]=spsolve(matrix[self.free][:,self.free],rhs)
        residual=np.linalg.norm((matrix@A-self.rhs)[self.free])/np.linalg.norm(self.rhs[self.free])
        assert residual<1e-9
        ac=np.sum(A[self.tri[self.eval_tri]]*self.eval_bary,axis=1)
        gt=np.einsum('tj,tjk->tk',A[self.tri],self.grad)
        gc=np.empty((len(sigma),2),complex)
        for j in range(2):
            gc[:,j]=(np.bincount(self.cell,weights=gt[:,j].real*self.area,minlength=len(sigma))+
                       1j*np.bincount(self.cell,weights=gt[:,j].imag*self.area,minlength=len(sigma)))/self.cell_area
        q=.5*OMEGA**2*sigma*np.abs(ac)**2
        quad=0.
        for shape in self.shapes:
            quad+=np.sum(np.pi*OMEGA**2/3*sigma[self.cell]*abs(A[self.tri]@shape)**2*(self.nodes[self.tri][:,:,1]@shape)*self.area)
        return dict(potential=A,cell_A=ac,gradient=gc,q=q,K=float(q@self.volumes),quadrature_K=float(quad),residual=float(residual))
