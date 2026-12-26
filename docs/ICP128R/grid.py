"""Conformal 128-R, mm to SI. Clockwise cells; axisymmetric about x."""
from pathlib import Path
import numpy as np,sys,json,hashlib
from collections import defaultdict
from scipy.spatial import Delaunay,cKDTree
def generate(out,k=1):
 out=Path(out);out.mkdir(exist_ok=True,parents=True)
 def N(n):return max(2,round(n*k))
 def sp(a,b,n,q=1):return span(a,b,N(n),q)
 def span(a,b,n,q=1):
  w=q**(np.arange(n)/k)
  return a+(b-a)*np.r_[0,w.cumsum()/w.sum()]
 def join(*v):
  for u,w in zip(v,v[1:]):assert abs(u[-1]-w[0])<1e-6,(u,w)
  return np.r_[tuple([z[:-1] for z in v[:-1]]+[v[-1]])]
 points={};cells={i:[] for i in (10,11,12)}
 def node(p):return points.setdefault(tuple(np.round(p,8)),len(points))
 def panel(a,z):
  g=np.array([[node(p) for p in col] for col in a])
  c=np.stack([g[:-1,:-1],g[:-1,1:],g[1:,1:],g[1:,:-1]],axis=-1).reshape(-1,4)
  cells[z].extend(map(tuple,c))
 def rect(xs,ys,z):panel(np.stack(np.meshgrid(xs,ys,indexing='ij'),axis=-1),z)
 def ring(o,ex,ey,R,s,b,n,v1,v2,zi,zo):
  # quadrant, square core to an analytic circle, then circle to square
  t=np.linspace(0,1,n+1)[:,None]
  A=np.array([ex,ey])
  def loc(q):return np.asarray(o)+q@A
  u=np.linspace(0,s,n+1)
  panel(loc(np.stack(np.meshgrid(u,u,indexing='ij'),axis=-1)),zi)
  for j in (0,1):
   m=np.c_[np.ones_like(t),t];f=np.c_[np.cos(t*np.pi/4),np.sin(t*np.pi/4)]*R
   if j:m=m[::-1,::-1];f=f[::-1,::-1]
   for p,q,h,z in [(s*m,f,v1,zi),(f,b*m,v2,zo)]:
    panel(loc(p[None,:,:]+(q-p)[None,:,:]*h[:,None,None]),z)
 # coil O grids
 xc=[51,67.5,84];nc=N(7)
 for x in xc:
  for ex,ey in [((1,0),(0,1)),((0,1),(-1,0)),((-1,0),(0,-1)),((0,-1),(1,0))]:
   ring((x,51),ex,ey,4,2.18,8.25,nc,sp(0,1,3),sp(0,1,5,1.2),10,11)
 # Straight duct and inlet extension
 left=sp(-120,0,19,.91)
 coil=np.linspace(42.75,92.25,6*nc+1)
 pre=sp(0,42.75,22,.951)
 post=join(sp(92.25,151,26,1.046),sp(151,215,16),sp(215,250,14,.948))
 up=join(pre,coil,post)
 r0=sp(0,15,10)
 r1=join(sp(15,35.1,14,.938),sp(35.1,37.5,5,.94))
 r2=join(sp(37.5,42.75,7,1.16),np.linspace(42.75,59.25,2*nc+1),sp(59.25,60,1))
 # avoid sublayers in the 0.75 mm gap
 r2=np.r_[r2[:-(N(1))],60.]
 n1=N(13);r3=span(60,77.5,n1)
 rect(up,join(r0,r1),12);rect(left,join(r0,r1),11)
 topx=join(left,up)
 rect(topx,r2[:N(7)+1],11)
 rect(join(left,pre),np.linspace(42.75,59.25,2*nc+1),11)
 rect(post,np.linspace(42.75,59.25,2*nc+1),11)
 rect(topx,join(np.array([59.25,60.]),r3),11)
 # internal fillet center (250,77.5), R40
 t1=(r1[::-1]*(-1)+37.5)/22.5;t0=(60-r2[::-1])/22.5
 ring((250,77.5),(0,-1),(1,0),40,17.5,62.5,n1,t0,t1,11,12)
 x0=span(250,312.5,n1); x1=span(250,267.5,n1)
 rect(x0,r0,12)
 right=join(sp(465,610,15),sp(610,662,8,.93),sp(662,710,7,1.08),sp(710,816,10,1.05))
 xb=sp(312.5,465,21,1.045)
 rect(join(xb,right),join(r0,span(15,77.5,n1)),12)
 # vessel shoulder center (465,200), R175
 n2=N(18);b1=span(0,1,len(xb)-2+len(t1)-n2,.956);b2=sp(0,1,6,1.065)
 ring((465,200),(0,1),(-1,0),175,95,205,n2,b1,b2,12,11)
 xlo=join(290+t1*22.5,xb)
 y4=sp(77.5,200,26,1.099)
 xhi=join(370-b1[::-1]*80,span(370,465,n2))
 assert len(xlo)==len(xhi),(len(xlo),len(xhi))
 a=(y4-77.5)/122.5; a=a*a*(3-2*a)
 panel(np.stack([(1-a)*xlo[:,None]+a*xhi[:,None],np.broadcast_to(y4,(len(xlo),len(y4)))],axis=2),12)
 rect(right,join(y4,span(200,295,n2),295+80*b1),12)
 rect(right,375+30*b2,11)
 # Fill remote nonconducting region above front using graded triangular cells
 aqua=join(topx,x1,267.5+t0*22.5)
 end=join(y4[:],span(200,405,n2))
 bd=[(x,77.5) for x in aqua]+[(290,y) for y in y4[1:]]+[(290-t*30,200) for t in b2[1:]]+[(260,y) for y in span(200,405,n2)[1:]]+[(x,405) for x in sp(260,-120,27)[1:]]+[(-120,y) for y in sp(405,77.5,24)[1:-1]]
 # denser left edge at bottom
 bd=bd[:-(N(24)-1)]+[(-120,y) for y in sp(77.5,405,32,1.058)[-2:0:-1]]
 bd=np.round(bd,8)
 from matplotlib.path import Path as Polygon
 mask=Polygon(bd)
 ds=np.minimum(np.linalg.norm(bd-np.roll(bd,1,0),axis=1),np.linalg.norm(bd-np.roll(bd,-1,0),axis=1))
 B=cKDTree(bd);P=bd.copy()
 for step in range(18):
  tri=Delaunay(P);simp=tri.simplices
  v=P[simp];mid=v.mean(axis=1)
  inv=mask.contains_points(mid)
  v=v[inv];simp=simp[inv]
  M=v[:,1:]-v[:,0:1]
  h=(M**2).sum(2)/2
  det=M[:,0,0]*M[:,1,1]-M[:,1,0]*M[:,0,1]
  q=v[:,0]+np.c_[h[:,0]*M[:,1,1]-h[:,1]*M[:,0,1],h[:,1]*M[:,0,0]-h[:,0]*M[:,1,0]]/det[:,None]
  dist,idx=B.query(q);d=cKDTree(P).query(q)[0]
  target=np.minimum(15/k,ds[idx]+.21*dist)
  sel=(d>target*.77)&mask.contains_points(q)&(dist>.53*ds[idx])
  for i0 in range(0,len(bd),60):
   line=((bd+np.roll(bd,-1,0))*.5)[i0:i0+60]; half=(np.linalg.norm(bd-np.roll(bd,-1,0),axis=1)/2)[i0:i0+60]
   ids=np.where(sel)[0]
   sel[ids[np.any(((q[ids,None]-line[None])**2).sum(axis=2)<(.96*half)**2,1)]]=False
  cand=q[sel]
  if not len(cand):break
  keep=np.ones(len(cand),bool);tree=cKDTree(cand)
  for j,neigh in enumerate(tree.query_ball_point(cand,target[sel]*.69)):
   if keep[j]:
    keep[neigh]=False;keep[j]=True
  if step<17:P=np.vstack((P,cand[keep]))
 g=np.array([node(p) for p in P]);cells[11].extend(map(tuple,g[simp[:,::-1]]))
 xy=np.array(list(points));edges={};ranges={};cz=[0]
 for z,cs in cells.items():
  ranges[z]=(len(cz),len(cz)+len(cs)-1)
  for c in cs:
   i=len(cz);cz.append(z)
   for u,v in zip(c,c[1:]+c[:1]):
    assert (u,v) not in edges,(u,v,xy[[u,v]])
    if (v,u) in edges:edges[v,u][1]=i
    else:edges[u,v]=[i,0]
 zones={3:('interior',2,'interior-zone_coil'),4:('interior',2,'interior-zone_air'),5:('interior',2,'interior-zone_plasma'),6:('wall',3,'wall_interface'),2:('interior',2,'interior-zone_air-zone_coil'),13:('axis',37,'axis'),14:('pressure-outlet',5,'outlet'),15:('mass-flow-inlet',20,'inlet'),16:('mass-flow-inlet',20,'wall_0'),17:('wall',3,'wall_farfield'),20:('wall',3,'inlet-back'),21:('axis',37,'axis-air')}
 by=defaultdict(list)
 for (a,b),(c,d) in edges.items():
  x,r=(xy[a]+xy[b])*.5
  if d:
   if cz[c]==cz[d]:z=cz[c]-7
   elif 10 in (cz[c],cz[d]):z=2
   elif x==0 and r<37.5:
    if cz[c]!=11:c,d,a,b=d,c,b,a
    by[20].append((b+1,a+1,c,0))
    c,d,a,b=d,0,b,a
    z=15 if r>35.1 else 16
   else:
    z=6
    if cz[c]!=11:c,d,a,b=d,c,b,a
  elif r==0:z=13 if x>0 else 21
  elif x==816 and r<375:z=14
  else:
   assert x==-120 or x==816 or r==405,(x,r,xy[[a,b]])
   z=17
  by[z].append((b+1,a+1,c,d))
 Q=np.array([c for v in cells.values() for c in v if len(c)==4]);T=np.array([c for v in cells.values() for c in v if len(c)==3])
 def stats(c):
  v=xy[c];e=np.roll(v,-1,1)-v;length=np.linalg.norm(e,axis=2)
  a=e/length[:,:,None];b=np.roll(a,-1,1)
  sine=a[:,:,1]*b[:,:,0]-a[:,:,0]*b[:,:,1]
  assert sine.min()>0,(sine.min(),v[sine.min(1).argmin()])
  return dict(n=len(c),min_sin=float(sine.min()),max_AR=float((length.max(1)/length.min(1)).max()),min_edge=float(length.min()),worst=v[sine.min(1).argmin()].tolist())
 data=dict(quad=stats(Q),tri=stats(T),cells={z:len(cs) for z,cs in cells.items()},nodes=len(xy),faces={z:len(by[z]) for z in zones})
 print(data,flush=True)
 np.savez_compressed(out/'mesh.npz',xy=xy,quad=Q,tri=T,**{zones[z][2]:np.array(by[z])[:,:2]-1 for z in zones})
 with (out/'ICP.msh').open('w',encoding='ascii',newline='\n') as f:
  def put(s):print(s,file=f)
  put(f'(0 "128-R SI axisymmetric")\n(2 2)\n(10 (0 1 {len(xy):x} 0 2))\n(12 (0 1 {len(cz)-1:x} 0))\n(13 (0 1 {sum(map(len,by.values())):x} 0))')
  put(f'(10 (8 1 {len(xy):x} 1 2)(')
  np.savetxt(f,xy/1000,fmt='%.13g')
  put('))')
  for z,(u,v) in ranges.items():
   if z!=11:put(f'(12 ({z:x} {u:x} {v:x} 1 3))')
   else:
    put(f'(12 ({z:x} {u:x} {v:x} 1 0)(')
    for i in range(0,len(cells[z]),40):put(' '.join('3' if len(c)==4 else '1' for c in cells[z][i:i+40]))
    put('))')
  i=1
  for z,(kind,t,name) in zones.items():
   faces=by[z];assert faces
   put(f'(13 ({z:x} {i:x} {i+len(faces)-1:x} {t:x} 2)(')
   for h in faces:put('%x %x %x %x'%h)
   put('))');i+=len(faces)
  put('(45 (10 solid zone_coil)())\n(45 (11 solid zone_air)())\n(45 (12 fluid zone_plasma)())')
  for z,(kind,t,name) in zones.items():put(f'(45 ({z} {kind} {name})())')
 data['sha256']=hashlib.sha256((out/'ICP.msh').read_bytes()).hexdigest()
 (out/'grid.json').write_text(json.dumps(data,indent=2))
if __name__=='__main__':
 for label,k in zip('MCF',[1,.72,1.38]):
  if label in sys.argv[1:]:generate(Path(__file__).parent/label,k)
