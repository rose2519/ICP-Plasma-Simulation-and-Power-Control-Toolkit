"""Independent C90 single-rank Fluent HDF5 audit. python audit.py /path/stem"""
import sys
from pathlib import Path
import numpy as np
import h5py

def geom(case):
    with h5py.File(case) as h:
        mesh=h['meshes/1']
        xyz=next(iter(mesh['nodes/coords'].values()))[:]
        fn=mesh['faces/nodes/1/nodes'][:].reshape(-1,2).astype(int)-1
        z=mesh['faces/zoneTopology']
        faces={int(i):slice(int(a),int(b)+1) for i,a,b in zip(z['id'],z['minId'],z['maxId'])}
        ids=[set() for _ in range(12222)]
        for name in ['c0','c1']:
            for ds in mesh['faces/'+name].values():
                start=int(ds.attrs['minId'][0])-1
                for c,pair in zip(ds[:].astype(int),fn[start:]):
                    if c:ids[c-1].update(pair)
    polys=[]
    centers=[]
    dv=[]
    for nodes in ids:
        p=xyz[list(nodes)]
        assert len(p) in (3,4)
        d=p-p.mean(axis=0)
        p=p[np.arctan2(d[:,1],d[:,0]).argsort()]
        b=np.roll(p,-1,axis=0)
        w=p[:,0]*b[:,1]-b[:,0]*p[:,1]
        c=((p+b)*w[:,None]).sum(axis=0)/(3*w.sum())
        centers.append(c)
        dv.append(np.pi*w.sum()*c[1])
        polys.append(p*1000)
    return np.array(centers),np.array(dv),polys,faces

def field(stem):
    with h5py.File(str(stem)+'.dat.h5') as h:
        data=h['results/1/phase-1']
        cells={k:data['cells/SV_'+k+'/1'][:][-8461:] for k in ['UDM_I','UDS_0','UDS_1','T','U','V','P']}
        f={}
        for k in ['FLUX','HEAT_FLUX']:
            v=np.zeros(24912)
            for ds in data['faces/SV_'+k].values():
                v[int(ds.attrs['minId'][0]):int(ds.attrs['maxId'][0])+1]=ds[:]*2*np.pi
            f[k]=v
    return cells,f

def report(stem,g):
    xy,dv,_,zones=g
    dv=dv[-8461:]
    x,r=xy[-8461:].T*1000
    a,f=field(stem)
    u=a['UDM_I']
    q=.5*(2*np.pi*1.76e6)**2*u[:,0]*(a['UDS_0']**2+a['UDS_1']**2)
    p7,p20=dv@u[:,7],dv@u[:,20]
    flux=f['FLUX'][zones[14]]
    inlet=-sum(f['FLUX'][zones[15]])
    back=-sum(flux[flux<0])
    losses={z:float(-sum(f['HEAT_FLUX'][zones[z]])) for z in (14,15,16,18,19)}
    print(stem,'volume',dv.sum(),'W recomputed,7,20',dv@q,p7,p20,'Tmax',a['T'].max(),'I',u[0,5])
    print('net imbalance %',100*(inlet-flux.sum())/inlet,'in,out,back g/s',inlet*1000,flux.sum()*1000,back*1000)
    print('boundary W',losses,'gap',p20-sum(losses.values()))
    for k,m in [('q',u[:,20]),('T',a['T']),('u',a['U'])]:
        j=np.argmax(m)
        print(k,m[j],x[j],r[j])
    print('q centroid mm',np.dot(u[:,20]*dv,x)/p20,np.dot(u[:,20]*dv,r)/p20)
    assert np.all(np.isfinite(u)) and abs(p7-dv@q)<0.01 and abs(p20-30000)<3

if __name__=='__main__':
    for s in sys.argv[1:]:
        report(s,geom(s+'.cas.h5'))
